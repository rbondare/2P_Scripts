"""Annotated mouse videos of the CURRENT whisking / jaw / face-state definitions (pipeline summary, 2026-12-01).

    dlc-tf python (ffmpeg on PATH):   python make_media.py [clip names ...]        (no names = all)

Every overlay is read from the stored results, nothing is recomputed for the label:
  * state banner / traces = the session's whisker csv (whisk_index, whisk_on, artifact, me_<box>) = what Behav.WhiskIndex / WhiskOn /
    WhiskArtifact / JawME / FacePadME of the aggregated files hold (verified equal to face_motion.py --reclassify, see PIPELINE.md)
  * face still / moving = quiet_cut.moving_frames on the csv pad motion with the recording's cut-off (survey.csv)
  * licks = the lick sensor times of xs_v2/<session>_task.mat, put on video frames with the camera times of the xs export
The decoded video is checked against the csv: the motion energy of the front_top box computed from the clip's own frames must follow
me_front_top of the csv (the best of +-3 frames of offset is used and printed; 0 expected).
Half speed (the clips are 50 frames/s, played at 25), 15 s of recording = 30 s of video.
Output: plots/pipeline_summary/media/<name>.mp4 (+ <name>_stills.png), media/clips.json (what was chosen and the sync checks).
"""
import json
import os
import subprocess
import sys

import cv2
import matplotlib
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

import ps_common as pc  # noqa: E402
import face_motion as fm  # noqa: E402
import quiet_cut as qc  # noqa: E402

FPS = 50
PLAY_FPS = 25
DUR_S = 15
W, TOP_H, TR_H = 1120, 520, 230
WIN = (-330, -140, 360, 340)             # camera crop around the nose anchor (dx0, dy0, dx1, dy1): 690 x 480
CROP_W, CROP_H = WIN[2] - WIN[0], WIN[3] - WIN[1]
GAIN = 25                                # brightening of the 'change' pictures
COL = dict(front_top=(0, 255, 0), fan_down=(255, 0, 255), pad=(0, 140, 255), ctrl=(255, 255, 0), fan_front=(150, 150, 150))
NAME = dict(front_top='whisker box (whisking index)', fan_down='jaw / lick box (JawME)', pad='pad box (face motion)', ctrl='background', fan_front='(artifact check only)')
_keys = {}


def key_mask(video, n):
    if video not in _keys:
        _keys[video] = fm.keyframes(video)
    k = _keys[video][:n]
    bad = k.copy()
    bad[1:] |= k[:-1]
    return np.r_[bad, np.zeros(max(n - len(bad), 0), bool)]


def decode(video, first, n):
    """gray frames first .. first+n-1 (full size), one at a time; the seek is checked by the caller"""
    cap = cv2.VideoCapture(video)
    w, h = int(cap.get(3)), int(cap.get(4))
    cap.release()
    p = subprocess.Popen([pc.ffmpeg(), '-v', 'error', '-ss', '%.4f' % ((first - 0.5) / FPS), '-i', video, '-frames:v', str(n), '-vf', 'format=gray',
                          '-f', 'rawvideo', 'pipe:1'], stdout=subprocess.PIPE, bufsize=w * h * 8)
    for _ in range(n):
        raw = p.stdout.read(w * h)
        if len(raw) != w * h:
            break
        yield np.frombuffer(raw, np.uint8).reshape(h, w)
    p.stdout.close()
    p.wait()


def box_me(blur, prev, ax, ay, box):
    x0, y0, x1, y1 = ax + box[0], ay + box[1], ax + box[2], ay + box[3]
    return float(np.abs(blur[y0:y1, x0:x1] - prev[y0:y1, x0:x1]).mean())


def runs(m):
    return fm.runs(np.asarray(m, bool))


# ---------------------------------------------------------------- window choices (automatic, from the csv)
def pick_whisk(T, dur=DUR_S, art_ok=False):
    on = np.nan_to_num(T['whisk_on'].values.astype(float)) > 0
    art = T['artifact'].values.astype(bool)
    n = int(dur * FPS)
    best, bs = None, -1
    for s in range(int(40 * FPS), len(on) - n - 1, FPS):
        w, a = on[s:s + n], art[s:s + n]
        if a.any() and not art_ok:
            continue
        on_runs = [b - x for x, b in runs(w) if b - x >= 1.5 * FPS]
        off_runs = [b - x for x, b in runs(~w) if b - x >= 1.5 * FPS]
        if len(on_runs) < 2 or len(off_runs) < 2:
            continue
        sc = min(len(on_runs), 3) + min(len(off_runs), 3) - 4 * abs(w.mean() - 0.5)
        if sc > bs:
            best, bs = s, sc
    return best / FPS if best is not None else None


def pick_artifact(T, dur=DUR_S):
    art = T['artifact'].values.astype(bool)
    for a, b in runs(art):
        if b - a >= 1.5 * FPS and a > 6 * FPS:
            return max((a - 5 * FPS) / FPS, 0.0), (a / FPS, b / FPS)
    return None, None


def pick_state(pad, cut_new, cut_old, dur=DUR_S):
    n = int(dur * FPS)
    tc = np.arange(len(pad)) / FPS
    mv_new, _ = qc.moving_frames(tc, pad, cut_new)
    mv_old, _ = qc.moving_frames(tc, pad, cut_old)
    best, bs = None, -1
    for s in range(int(40 * FPS), len(pad) - n - 1, FPS):
        q = ~mv_new[s:s + n]
        if q.sum() < 3 * FPS or (~q).sum() < 3 * FPS:
            continue
        sc = (mv_new[s:s + n] != mv_old[s:s + n]).sum() + 20 * np.count_nonzero(np.diff(q.astype(int)))
        if sc > bs:
            best, bs = s, sc
    return best / FPS if best is not None else None


def pick_lick(T, lick_frames, dur=DUR_S):
    """window with >= 3 lick bouts that has the clearest jaw-box vs whisker-box contrast (disclosed on the page; the average over ALL licks is in the figure)"""
    n = int(dur * FPS)
    jaw = gaussian_filter1d(T['me_fan_down'].values.astype(float), 3)
    jaw = jaw / np.nanmedian(jaw)
    idx = T['whisk_index'].values.astype(float)
    lick = np.zeros(len(T), bool)
    lick[np.clip(lick_frames, 0, len(T) - 1)] = True
    lick_s = gaussian_filter1d(lick.astype(float), 0.5 * FPS) > 0.02
    best, bs = None, -1e9
    for s in range(int(60 * FPS), len(T) - n - 1, FPS):
        l = lick_s[s:s + n]
        if len([1 for a, b in runs(l) if b - a >= 1.0 * FPS]) < 3 or l.mean() > 0.6 or T['artifact'].values[s:s + n].any():
            continue
        sc = jaw[s:s + n][l].mean() - idx[s:s + n][l].mean() - 3 * np.nan_to_num(T['whisk_on'].values[s:s + n].astype(float)).mean()
        if sc > bs:
            best, bs = s, sc
    return best / FPS if best is not None else None


# ---------------------------------------------------------------- trace panel
def trace_panel(mode, T, first, n, cut=None, cut_old=None, licks=None, levels=None, p5=None):
    """static picture under the video; returns (image, pixel column of frame i, (top, bottom) pixel rows of the plotting area)"""
    t = np.arange(n) / FPS
    sl = slice(first, first + n)
    fig = plt.figure(figsize=((W + 0.5) / 100, (TR_H + 0.5) / 100), dpi=100)
    if mode == 'state':
        ax = fig.add_axes([0.07, 0.17, 0.915, 0.62])
        pad = T['me_pad'].values.astype(float)
        tc = np.arange(len(pad)) / FPS
        mv, sm = qc.moving_frames(tc, pad, cut)
        ax.fill_between(t, 0, 1, where=~mv[sl], color='#D1D5DB', lw=0, transform=ax.get_xaxis_transform(), label='quiet (face still)')
        ax.plot(t, pad[sl], color='#9CA3AF', lw=0.6, label='every frame')
        ax.plot(t, sm[sl], color='black', lw=1.8, label='smoothed 60 ms')
        ax.axhline(cut, color='#B91C1C', lw=1.4, ls='--', label='cut-off %.2f' % cut)
        if cut_old is not None and cut_old > cut + 0.01:
            ax.axhline(cut_old, color='#D97706', lw=1.4, ls=':', label='fixed 1.65 (before 11-30)')
        ax.set_yscale('log')
        lo, hi = np.percentile(pad[sl], [0.5, 99.5])
        ax.set_ylim(min(lo * 0.8, cut * 0.5), max(hi * 1.2, (cut_old or cut) * 1.6))
        ticks = [v for v in (0.25, 0.5, 1, 2, 4, 8, 16) if ax.get_ylim()[0] <= v <= ax.get_ylim()[1]]
        ax.set_yticks(ticks)
        ax.set_yticklabels(['%g' % v for v in ticks])
        ax.minorticks_off()
        ax.set_ylabel('pad motion (gray levels)')
        ax.legend(loc='lower left', bbox_to_anchor=(0, 1.0), ncol=6, frameon=False, fontsize=8, borderaxespad=0.1)
        axes = [ax]
    else:
        ax = fig.add_axes([0.07, 0.40, 0.915, 0.50])
        idx = T['whisk_index'].values.astype(float)
        on = np.nan_to_num(T['whisk_on'].values.astype(float)) > 0
        art = T['artifact'].values.astype(bool)
        for a, b in runs(on[sl]):
            ax.axvspan(a / FPS, b / FPS, color='tab:green', alpha=0.18, lw=0)
        for a, b in runs(art[sl]):
            ax.axvspan(a / FPS, b / FPS, color='tab:red', alpha=0.25, lw=0)
        ax.plot(t, idx[sl], color='tab:blue', lw=1.3, label='whisking index')
        for lev in levels:
            ax.axhline(lev, color='tab:orange', ls='--', lw=1)
        ax.axhline(1, color='gray', ls=':', lw=1)
        ax.set_ylim(0, max(np.percentile(idx[sl], 99.5) * 1.15, levels[1] * 1.4))
        ax.set_ylabel('whisking index\n(1 = rest)', fontsize=8)
        ax.tick_params(labelbottom=False, labelsize=8)
        ax2 = fig.add_axes([0.07, 0.17, 0.915, 0.20])
        for k, c, lab in (('me_fan_down', 'm', 'jaw / lick box'), ('me_pad', 'darkorange', 'pad box')):
            v = gaussian_filter1d(T[k].values.astype(float), 3)
            ax2.plot(t, v[sl] / p5[k], color=c, lw=0.9, label=lab + ' (x its 5th pct)')
        ax2.set_yscale('log')
        if licks is not None:
            lk = licks[(licks >= first) & (licks < first + n)] - first
            ax2.plot(lk / FPS, np.full(len(lk), 1.0), '|', color='k', ms=7, mew=1.0, label='lick (sensor)')
        ax2.minorticks_off()
        lo2, hi2 = ax2.get_ylim()
        tk = [v for v in (0.5, 1, 2, 5, 10, 20, 50) if lo2 <= v <= hi2] or [1]
        ax2.set_ylim(lo2, hi2)
        ax2.set_yticks(tk)
        ax2.set_yticklabels(['%g' % v for v in tk])
        ax2.set_ylim(lo2, hi2)
        ax2.set_ylabel('motion', fontsize=8)
        ax2.legend(loc='upper right', ncol=3, fontsize=7, frameon=False, borderaxespad=0.1)
        ax2.tick_params(labelsize=8)
        axes = [ax, ax2]
    for a in axes:
        a.set_xlim(0, n / FPS)
    axes[-1].set_xlabel('time in this clip (s)', fontsize=8)
    fig.canvas.draw()
    img = cv2.cvtColor(np.asarray(fig.canvas.buffer_rgba()), cv2.COLOR_RGBA2BGR)
    top = max(a.get_window_extent().y1 for a in axes)
    bot = min(a.get_window_extent().y0 for a in axes)
    x0, x1 = axes[0].get_window_extent().x0, axes[0].get_window_extent().x1
    plt.close(fig)
    return img, (lambda i: int(round(x0 + (i / max(n - 1, 1)) * (x1 - x0)))), (int(TR_H - top), int(TR_H - bot))


def put(img, s, xy, scale=0.6, color=(255, 255, 255), thick=1):
    cv2.putText(img, s, xy, cv2.FONT_HERSHEY_SIMPLEX, scale, color, thick, cv2.LINE_AA)


# ---------------------------------------------------------------- one clip
def render(name, session, t0, title, mode='whisk', lick_t=None, marks=None, note=None):
    """mode 'whisk' (whisking on/off + jaw/pad traces) | 'state' (face still / moving)"""
    T, info, wpath = pc.load_whisker(session)
    video = pc.video_path(session)
    codec = fm.video_codec(video)
    levels = fm.on_off_for(codec)
    n = DUR_S * FPS
    first = int(round(t0 * FPS))
    pre, post = 3, 3
    f0 = first - pre
    ax_all, ay_all = T['anchor_x'].values.astype(int), T['anchor_y'].values.astype(int)
    key = key_mask(video, len(T))
    # ---- decode and check the sync against the csv
    frames = list(decode(video, f0, n + pre + post))
    m = len(frames)
    blur = [cv2.GaussianBlur(g, (0, 0), fm.BLUR_SIGMA_PX).astype(np.float32) for g in frames]
    me = np.full(m, np.nan)
    for j in range(1, m):
        a = min(f0 + j, len(T) - 1)
        me[j] = box_me(blur[j], blur[j - 1], ax_all[a], ay_all[a], fm.BOXES['front_top'])
    ref = T['me_front_top'].values.astype(float)
    best = None
    for d in range(-3, 4):
        idx = np.arange(1, m - 4) + f0
        okk = ~key[np.clip(idx + d, 0, len(T) - 1)] & ~key[np.clip(idx, 0, len(T) - 1)]
        x, y = me[1:m - 4][okk], ref[np.clip(idx + d, 0, len(T) - 1)][okk]
        r = np.corrcoef(x, y)[0, 1]
        ratio = float(np.median(x / y))
        if best is None or r > best[1]:
            best = (d, r, ratio)
    off, r, ratio = best
    print('%s %s: decoded %d frames, sync offset %+d frames, corr(ME front_top, csv) %.4f, median ratio %.3f' % (name, session, m, off, r, ratio), flush=True)
    if off != 0 or r < 0.97:
        raise RuntimeError('%s: the decoded frames do not line up with the csv (offset %d, r %.3f)' % (name, off, r))
    # ---- recording-level numbers for the overlay
    p5 = {k: float(np.nanpercentile(gaussian_filter1d(T[k].values.astype(float), 3), 5)) for k in ('me_fan_down', 'me_pad')}
    cut = cut_old = None
    pad = T['me_pad'].values.astype(float)
    if mode == 'state':
        cut = float(np.exp(qc.cut_ln(session)))
        cut_old = float(np.exp(qc.OLD_CUT_LN))
        tc = np.arange(len(pad)) / FPS
        moving, smooth = qc.moving_frames(tc, pad, cut)
        moving_old, _ = qc.moving_frames(tc, pad, cut_old)
    lick_frames = None
    if lick_t is not None:
        lick_frames = np.asarray(lick_t, int)
    plot, col, (py0, py1) = trace_panel(mode, T, first, n, cut=cut, cut_old=cut_old, licks=lick_frames, levels=levels, p5=p5)
    short = session.replace('Animal', '')
    out = os.path.join(pc.MEDIA, name + '.mp4')
    enc = subprocess.Popen([pc.ffmpeg(), '-v', 'error', '-y', '-f', 'rawvideo', '-pix_fmt', 'bgr24', '-s', '%dx%d' % (W, TOP_H + TR_H), '-r', str(PLAY_FPS), '-i', 'pipe:0',
                            '-c:v', 'libx264', '-preset', 'medium', '-crf', '27', '-pix_fmt', 'yuv420p', '-movflags', '+faststart', out], stdin=subprocess.PIPE)
    idx_all = T['whisk_index'].values.astype(float)
    on_all = T['whisk_on'].values.astype(float)
    art_all = T['artifact'].values.astype(bool)
    chg = {k: None for k in ('front_top', 'fan_down', 'pad')}
    want = {}
    frame_h, frame_w = frames[0].shape
    for i in range(n):
        j = i + pre
        fr = first + i
        ax_, ay_ = int(ax_all[fr]), int(ay_all[fr])
        x0 = int(np.clip(ax_ + WIN[0], 0, frame_w - CROP_W))
        y0 = int(np.clip(ay_ + WIN[1], 0, frame_h - CROP_H))
        view = cv2.cvtColor(frames[j][y0:y0 + CROP_H, x0:x0 + CROP_W], cv2.COLOR_GRAY2BGR)
        shown = ('front_top', 'fan_down', 'pad', 'ctrl') if mode == 'whisk' else ('pad',)
        for k in shown:
            bx0, by0, bx1, by1 = fm.BOXES[k]
            th = 2 if (k == 'front_top' and mode == 'whisk') or (k == 'pad' and mode == 'state') else 1
            cv2.rectangle(view, (ax_ + bx0 - x0, ay_ + by0 - y0), (ax_ + bx1 - x0, ay_ + by1 - y0), COL[k], th)
            put(view, {'front_top': 'whisking', 'fan_down': 'jaw / lick', 'pad': 'pad', 'ctrl': 'background'}[k], (ax_ + bx0 - x0 + 4, ay_ + by0 - y0 + 16), 0.5, COL[k], 1)
        cv2.circle(view, (ax_ - x0, ay_ - y0), 5, (0, 0, 255), -1)
        # change pictures (hold the last one on keyframes: whole-picture codec change)
        if not (key[fr] or (fr > 0 and key[fr - 1])):
            for k in chg:
                bx0, by0, bx1, by1 = fm.BOXES[k]
                chg[k] = np.clip(np.abs(blur[j][ay_ + by0:ay_ + by1, ax_ + bx0:ax_ + bx1] - blur[j - 1][ay_ + by0:ay_ + by1, ax_ + bx0:ax_ + bx1]) * GAIN, 0, 255).astype(np.uint8)
        canvas = np.zeros((TOP_H + TR_H, W, 3), np.uint8)
        canvas[10:10 + CROP_H, 10:10 + CROP_W] = view
        put(canvas, 'camera (cropped around the nose anchor, red dot); boxes move with the nose', (12, TOP_H - 12), 0.5, (200, 200, 200))
        X = CROP_W + 30
        put(canvas, title, (X, 26), 0.5, (255, 255, 255), 1)
        put(canvas, '%s  %s  half speed' % (short, 'MPEG-4' if codec == 'mpeg4' else 'H.264'), (X, 50), 0.5, (200, 200, 200))
        put(canvas, 't = %4.1f s  (recording %d:%04.1f)' % (i / FPS, int((fr / FPS) // 60), (fr / FPS) % 60), (X, 72), 0.5, (200, 200, 200))
        if mode == 'whisk':
            a_, v_ = bool(art_all[fr]), idx_all[fr]
            if a_:
                label, c = 'ARTIFACT', (60, 60, 255)
            elif np.nan_to_num(on_all[fr]) > 0:
                label, c = 'WHISKING', (80, 220, 80)
            else:
                label, c = 'REST', (200, 200, 200)
            put(canvas, label, (X, 135), 1.7, c, 3)
            put(canvas, 'index %.2f   amplitude %s' % (v_, 'n/a' if a_ else '%.2f' % max(v_ - 1, 0)), (X, 168), 0.58)
            put(canvas, 'on above %.2f, off below %.2f (rest = 1)' % (levels[1], levels[0]), (X, 192), 0.45, (0, 150, 230))
            put(canvas, 'change in the whisker box (x%d)' % GAIN, (X, 225), 0.45)
            canvas[236:236 + 110, X:X + 320] = cv2.cvtColor(chg['front_top'] if chg['front_top'] is not None else np.zeros((110, 320), np.uint8), cv2.COLOR_GRAY2BGR)
            put(canvas, 'same for the jaw / lick box', (X, 372), 0.48)
            jaw = chg['fan_down'] if chg['fan_down'] is not None else np.zeros((220, 240), np.uint8)
            canvas[384:384 + 110, X:X + 120] = cv2.cvtColor(cv2.resize(jaw, (120, 110), interpolation=cv2.INTER_AREA), cv2.COLOR_GRAY2BGR)
            put(canvas, 'jaw box motion %.1f' % T['me_fan_down'].values[fr], (X + 130, 420), 0.5, COL['fan_down'])
            put(canvas, 'whisker box motion %.2f' % T['me_front_top'].values[fr], (X + 130, 446), 0.5, COL['front_top'])
            put(canvas, 'pad box motion %.2f' % T['me_pad'].values[fr], (X + 130, 472), 0.5, COL['pad'])
            if lick_frames is not None and np.any((lick_frames >= fr - 1) & (lick_frames <= fr + 2)):
                cv2.circle(canvas, (W - 40, 40), 14, (0, 255, 255), -1)
                put(canvas, 'lick', (W - 85, 80), 0.55, (0, 255, 255), 1)
        else:
            mv, mvo = bool(moving[fr]), bool(moving_old[fr])
            put(canvas, 'MOVING' if mv else 'QUIET', (X, 135), 1.7, (80, 220, 80) if mv else (200, 200, 200), 3)
            put(canvas, 'pad motion %.2f   cut-off %.2f' % (smooth[fr], cut), (X, 168), 0.55)
            if cut_old > cut + 0.01:
                put(canvas, 'same rule, cut-off 1.65: %s' % ('moving' if mvo else 'quiet'), (X, 192), 0.5, (0, 150, 230), 1)
            put(canvas, 'change in the pad box (x%d)' % GAIN, (X, 225), 0.45)
            tile = chg['pad'] if chg['pad'] is not None else np.zeros((160, 200), np.uint8)
            canvas[236:236 + 240, X:X + 300] = cv2.cvtColor(cv2.resize(tile, (300, 240), interpolation=cv2.INTER_AREA), cv2.COLOR_GRAY2BGR)
        panel = plot.copy()
        cv2.line(panel, (col(i), py0), (col(i), py1), (0, 0, 220), 2)
        canvas[TOP_H:] = panel
        enc.stdin.write(canvas.tobytes())
        if marks and i in marks:
            want[i] = canvas.copy()
    enc.stdin.close()
    if enc.wait():
        raise RuntimeError('ffmpeg failed for ' + out)
    sz = os.path.getsize(out) / 1e6
    print('  wrote %s (%.1f MB)' % (out, sz), flush=True)
    return dict(name=name, session=session, t0_s=t0, dur_s=DUR_S, codec=codec, mode=mode, title=title, note=note, size_mb=round(sz, 2), sync_offset_frames=off, sync_corr=round(float(r), 4),
                on_levels=list(levels), cut=cut, stills=want)


def lick_frames_of(session):
    """sensor licks of a task session on video-frame indices: lick_t (2P clock, xs_v2 task file) -> camera time of the xs export"""
    import scipy.io as sio
    task = next(os.path.join(d, session + '_task.mat') for d in (os.path.join(pc.CACHE, 'xs_v2'), os.path.join(pc.CACHE, 'xs_lick'), os.path.join(pc.CACHE, 'xs_rb24_task'))
                if os.path.exists(os.path.join(d, session + '_task.mat')))
    lt = np.asarray(sio.loadmat(task, variable_names=['lick_t'], squeeze_me=True)['lick_t'], float).ravel()
    xs = next(os.path.join(d, session + '_xs.mat') for d in pc.XS_DIRS if os.path.exists(os.path.join(d, session + '_xs.mat')))
    tcam = np.asarray(sio.loadmat(xs, variable_names=['tcam'], squeeze_me=True)['tcam'], float).ravel()
    return np.searchsorted(tcam, lt), lt, tcam


def main():
    os.makedirs(pc.MEDIA, exist_ok=True)
    want = sys.argv[1:]
    done = {}
    jpath = os.path.join(pc.MEDIA, 'clips.json')
    if os.path.exists(jpath):
        done = {c['name']: c for c in json.load(open(jpath))['clips']}
    specs = []
    # --- whisking on / off
    for name, s, title in (('v1_whisking_mpeg4_RB24_1456', 'AnimalRB24_261027_1456', 'whisking on/off (MPEG-4, no spout)'),
                           ('v1b_whisking_mpeg4_RB22_1138', 'AnimalRB22_261027_1138', 'whisking on/off (MPEG-4, RB22)'),
                           ('v2_whisking_h264_RB24_1549', 'AnimalRB24_261105_1549', 'whisking on/off (H.264, no spout)')):
        specs.append(dict(name=name, session=s, title=title, pick='whisk'))
    specs.append(dict(name='v2b_gentle_whisking_missed_h264_RB24_1317', session='AnimalRB24_261106_1317', title='gentle whisking the index misses (H.264)', t0=233.0,
                      note='blind clip 02 of set 1 (240.4-245.4 s): you called it whisking, the code says rest (index 1.0-1.5, below the 1.45 on-level)'))
    specs.append(dict(name='v3_jaw_and_licking_RB24_1423', session='AnimalRB24_261105_1423', title='jaw / licking vs whisker box (H.264, spout)', pick='lick', lick=True,
                      note='window chosen for the clearest jaw-vs-whisker-box contrast during lick bouts; the average over all licks is in the figure'))
    specs.append(dict(name='v4_artifact_grooming_RB24_1549', session='AnimalRB24_261105_1549', title='artifact: paw at the face (grooming)', pick='artifact',
                      note='frames flagged as artifact are empty in WhiskAmp / WhiskOn'))
    specs.append(dict(name='v5_face_still_moving_RB24_1538', session='AnimalRB24_261023_1538', title='face still/moving (dim video, lowered cut)', pick='state', mode='state'))
    specs.append(dict(name='v5b_face_still_moving_RB24_1549', session='AnimalRB24_261105_1549', title='face still/moving (cut-off 1.65)', pick='state', mode='state'))
    # --- known problems, RB23 (blind clips 12 and 13 of the MPEG-4 set: you called them still, the code says whisking)
    import csv as _csv
    key = {r['clip']: r for r in _csv.DictReader(open(r'C:\Users\rbondarenko\DLC\whisking_check\clips\answer_key.csv'))}
    for c, nm in (('clip_13', 'v8a_known_problem_RB23_2004'), ('clip_12', 'v8b_known_problem_RB23_1642')):
        r = key[c]
        specs.append(dict(name=nm, session=r['session'], title='index says whisking; you saw still (RB23)', t0=max(float(r['start_s']) - 5, 0),
                          note='blind clip %s of the MPEG-4 set (%.1f-%.1f s): you called it still; the index says whisking' % (c[-2:], float(r['start_s']), float(r['start_s']) + 5)))
    results = dict(done)
    for sp in specs:
        if want and sp['name'] not in want:
            continue
        s = sp['session']
        T, info, _ = pc.load_whisker(s)
        t0, note = sp.get('t0'), sp.get('note')
        lick_t = None
        if sp.get('lick'):
            lf, _, _ = lick_frames_of(s)
            lick_t = lf
        if t0 is None:
            if sp['pick'] == 'whisk':
                t0 = pick_whisk(T)
            elif sp['pick'] == 'artifact':
                t0, run = pick_artifact(T)
                note = (note or '') + ' (artifact flagged %.1f-%.1f s of the recording)' % run
            elif sp['pick'] == 'state':
                cut = float(np.exp(qc.cut_ln(s)))
                t0 = pick_state(T['me_pad'].values.astype(float), cut, float(np.exp(qc.OLD_CUT_LN)))
            elif sp['pick'] == 'lick':
                t0 = pick_lick(T, lick_t)
        if t0 is None:
            print('NO WINDOW for', sp['name'])
            continue
        res = render(sp['name'], s, float(t0), sp['title'], sp.get('mode', 'whisk'), lick_t=lick_t, marks={int(DUR_S * FPS * f) for f in (0.15, 0.5, 0.85)}, note=note)
        stills = res.pop('stills')
        if stills:
            tiles = [cv2.resize(v, (W // 2, (TOP_H + TR_H) // 2), interpolation=cv2.INTER_AREA) for _, v in sorted(stills.items())]
            cv2.imwrite(os.path.join(pc.MEDIA, sp['name'] + '_stills.png'), np.vstack([np.hstack(tiles[:2]), np.hstack([tiles[2], np.zeros_like(tiles[2])])]))
        results[sp['name']] = res
        json.dump(dict(clips=list(results.values())), open(jpath, 'w'), indent=1, default=str)


if __name__ == '__main__':
    main()
