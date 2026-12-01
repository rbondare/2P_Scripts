"""30 short clips to check by eye that STILL / MOVING is labelled correctly and that the trace follows the size of the movement (2026-12-01).
    suite2p_venv python:  python check_videos.py            all 30, half speed, + index.html            (read-only on the data, no axon data is shown)
    python check_videos.py 6 14                             only these again
    python check_videos.py plan                             only list the windows

The labels and the black trace are those of quiet_cut.moving_frames (60 ms smoothing, pauses / bouts under 0.3 s joined / dropped; cut-off quiet_cut.cut_ln),
per camera frame.  The state pages use the same labels in 0.2 s steps (state_trends.face_state).  The grey trace is the stored value of every camera frame.
Windows (15 s, shown at half speed, seed fixed): taken from the first set, videos/check30/clips.csv, so that the same 15 s can be compared (that set was
labelled with the 1 s smoothing used until 12-01).  Without that file they are chosen as then:
    clips 01-20  recordings with >= 5 % still time; random among the windows that hold >= 3 s still and >= 3 s moving
    clips 21-30  recordings with < 5 % still time; the stillest 15 s of the recording (hardest test of "almost never still")
"Dim picture" = whisker-pad brightness < 85 gray levels (quiet_check/survey.csv).  All 3 dim recordings of each group are included.
Independent check per clip: pad motion is computed again from the shown video frames and compared with the stored trace (correlation, size ratio, frame shift).
Output: plots/state_trends/quiet_check/videos/check30_fine/  (*.mp4, index.html, overview.png, clips.csv)
"""
import csv
import os
import pickle
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor

import cv2
import matplotlib
import numpy as np
import scipy.io as sio

matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
AX = os.path.dirname(os.path.dirname(HERE))
for p in (HERE, os.path.dirname(HERE), os.path.join(AX, 'rb24_recordings'), os.path.join(AX, 'cross_session')):
    sys.path.append(p)
import quiet_cut as qc
import video_survey as vs

OUT = os.path.join(vs.OUT, 'videos', 'check30_fine')
FIRST_SET = os.path.join(vs.OUT, 'videos', 'check30', 'clips.csv')
PLAY_FPS = 25                          # half speed
SEED = 20261201
FPS, N = 50, 15 * 50
DIM_BELOW = 85.0
FACE = (-300, -300, 420, 240)          # camera crop around the nose anchor: x0, y0, x1, y1
GAIN = 25                              # brightening of the change picture, the same in every clip
YMAX = 7.0                             # gray levels, the same linear axis in every clip
W, H_TOP, H_TRACE = 1280, 600, 380
FFPROBE = vs.FFMPEG.replace('ffmpeg.exe', 'ffprobe.exe')
STILL_C, MOVE_C = '#BFDBFE', '#FED7AA'                       # shading in the trace
STILL_BGR, MOVE_BGR = (250, 190, 140), (60, 150, 245)        # big label


# ------------------------------------------------------------------------------------------------------------------ choosing the windows
def load(name):
    """the labels, carried to every stored camera sample of one recording"""
    import rb24_common as rc
    import state_trends as st
    R = pickle.load(open(os.path.join(st.CACHE, name + '.pkl'), 'rb'))
    xs = next(os.path.join(d, name + '_xs.mat') for d in rc.XS_DIRS if os.path.exists(os.path.join(d, name + '_xs.mat')))
    X = sio.loadmat(xs, squeeze_me=True)
    tc, stored = np.asarray(X['tcam'], float), np.asarray(X['FacePadME'], float)
    wcsv, video = vs.find(name)
    pad, _, anchor, _ = vs.read_trace(wcsv)
    pad = pad.astype(float)
    # row of the video that belongs to stored sample i is i + off (0 or 1): it must reproduce the stored values exactly
    match = {}
    for off in (0, 1):
        n = min(stored.size, pad.size - off)
        match[off] = np.mean(np.abs(stored[:n] - pad[off:off + n]) < 1e-4)
    off = max(match, key=match.get)
    assert match[off] > 0.999, '%s: stored face trace does not match the video csv (%.3f)' % (name, match[off])
    t = np.asarray(R['t'], float) + float(R['t_abs0'])          # centres of the 0.2 s steps on the camera clock
    fc = np.asarray(R['beh']['face'], float)
    cut_ln = qc.cut_ln(name)
    cut = float(np.exp(cut_ln))
    edges = np.concatenate([t - st.DT / 2, [t[-1] + st.DT / 2]])
    q, a = st.face_state(name, edges, cut_ln, fc)               # the labels of the state pages
    moving, smooth = qc.moving_frames(tc, stored, cut)          # the same rule, per camera frame
    fs = st.nsm(fc, 1.0)                                        # until 12-01: 1 s Gaussian on the log values
    b = np.floor((tc - edges[0]) / st.DT).astype(int)
    inside = (b >= 0) & (b < t.size)
    b = np.clip(b, 0, t.size - 1)
    n = min(stored.size, pad.size - off)
    return dict(name=name, video=video, off=off, n=n, tc=tc[:n], stored=stored[:n], anchor=anchor[off:off + n], cut=cut,
                still=~moving[:n], smooth=smooth[:n], page_still=q[b][:n], ok=(inside & (q | a)[b])[:n], still_share=float(q.sum() / (q | a).sum()),
                old_still=(np.isfinite(fs) & (fs < cut_ln))[b][:n], old_smooth=np.exp(fs[b])[:n])


def window_stats(d):
    """valid window starts (every 0.5 s), still samples and mean smoothed motion in each"""
    gap = np.concatenate([[False], np.diff(d['tc']) > 0.25])        # camera pause inside a window
    bad = np.concatenate([[0], np.cumsum(~d['ok'] | gap)])
    cs = np.concatenate([[0], np.cumsum(d['still'])])
    cm = np.concatenate([[0], np.cumsum(np.where(d['ok'], d['smooth'], 0.0))])
    s = np.arange(2 * FPS, d['n'] - N - 2 * FPS, 25)
    s = s[bad[s + N] == bad[s]]
    return s, cs[s + N] - cs[s], (cm[s + N] - cm[s]) / N


def make_clip(num, kind, d, first, survey):
    short = d['name'].replace('Animal', '')
    a, date, time = short.split('_')
    bright = float(survey[d['name']]['pad_bright'])
    sl = slice(first, first + N)
    return dict(num=num, kind=kind, name=d['name'], short=short, animal=a, title='%s  %s-%s  %s' % (a, date[2:4], date[4:6], time), dim=bright < DIM_BELOW,
                bright=bright, contrast=float(survey[d['name']]['pad_edge']), file='%02d_%s_%s.mp4' % (num, short, 'dim' if bright < DIM_BELOW else 'bright'),
                video=d['video'], first=first, off=d['off'], cut=d['cut'], still_share=d['still_share'], stored=d['stored'][sl].copy(),
                smooth=d['smooth'][sl].copy(), still=d['still'][sl].copy(), anchor=d['anchor'][sl].copy())


def plan():
    survey = {r['session']: r for r in vs.read_csv()}
    if os.path.exists(FIRST_SET):                               # the same 15 s as the first set
        clips, data = [], {}
        for r in csv.DictReader(open(FIRST_SET)):
            name = 'Animal' + r['recording']
            if name not in data:
                data[name] = load(name)
            first = int(round(float(r['starts_at_video_s']) * FPS)) - data[name]['off']
            clips.append(make_clip(int(r['clip']), 'stillest' if r['window'].startswith('stillest') else 'switch', data[name], first, survey))
        return clips
    rng = np.random.default_rng(SEED)
    names = sorted(n for n, r in survey.items() if r['usable'] == '1')
    data = {n: load(n) for n in names}
    dim = {n: float(survey[n]['pad_bright']) < DIM_BELOW for n in names}
    some = [n for n in names if data[n]['still_share'] >= 0.05]
    never = [n for n in names if data[n]['still_share'] < 0.05]
    # 20 clips: every recording with still time once, the dim ones a second time, the rest random bright ones
    pick_a = some + [n for n in some if dim[n]]
    pick_a += list(rng.choice([n for n in some if not dim[n]], 20 - len(pick_a), replace=False))
    # 10 clips: every dim recording that is almost never still, filled up with random bright ones
    pick_b = [n for n in never if dim[n]]
    pick_b += list(rng.choice([n for n in never if not dim[n]], 10 - len(pick_b), replace=False))
    clips, used = [], {}
    for kind, picks in (('switch', sorted(map(str, pick_a))), ('stillest', sorted(map(str, pick_b)))):
        for name in picks:
            d = data[name]
            s, n_still, mean = window_stats(d)
            free = np.ones(s.size, bool)
            for u in used.get(name, []):
                free &= np.abs(s - u) >= N + 5 * FPS
            if kind == 'switch':
                free &= (n_still >= 3 * FPS) & (n_still <= N - 3 * FPS)
                assert free.any(), name + ': no window with 3 s of each'
                first = int(rng.choice(s[free]))
            else:
                first = int(s[free][np.argmin(mean[free])])
            used.setdefault(name, []).append(first)
            clips.append(make_clip(len(clips) + 1, kind, d, first, survey))
    return clips


# ------------------------------------------------------------------------------------------------------------------ drawing one clip
runs = qc.runs


def shade(ax, c, label_size):
    for a, b, q in runs(c['still']):
        ax.axvspan(a / FPS, b / FPS, color=STILL_C if q else MOVE_C, lw=0, alpha=0.75)
        if (b - a) >= 0.7 * FPS and label_size:
            ax.text((a + b) / 2 / FPS, YMAX * 0.965, 'STILL' if q else 'moving', ha='center', va='top', fontsize=label_size, fontweight='bold',
                    color='#1E3A8A' if q else '#9A3412')


def trace_image(c):
    t = np.arange(N) / FPS
    fig = plt.figure(figsize=(W / 100, H_TRACE / 100), dpi=100)
    ax = fig.add_axes([0.062, 0.12, 0.925, 0.77])
    shade(ax, c, 11)
    ax.plot(t, c['stored'], color='#6B7280', lw=0.7, label='every frame')
    ax.plot(t, c['smooth'], color='black', lw=2.4, label='smoothed 60 ms (decides the label)')
    ax.axhline(c['cut'], color='#B91C1C', lw=1.6, ls='--', label='still below %.2f' % c['cut'])
    over = c['stored'] > YMAX
    ax.plot(t[over], np.full(over.sum(), YMAX * 0.99), '^', color='black', ms=5, clip_on=False)
    ax.set_xlim(0, N / FPS)
    ax.set_ylim(0, YMAX)
    ax.set_yticks(range(int(YMAX) + 1))
    ax.set_xlabel('time in this clip (s)')
    ax.set_ylabel('face motion (gray levels)\nsame scale in all clips')
    ax.legend(loc='lower left', bbox_to_anchor=(0, 1.0), ncol=3, frameon=False, fontsize=10, borderaxespad=0.2)
    fig.canvas.draw()
    img = cv2.cvtColor(np.asarray(fig.canvas.buffer_rgba()), cv2.COLOR_RGBA2BGR)
    box = ax.get_window_extent()
    col = lambda k: int(round(box.x0 + (k / (N - 1)) * (box.x1 - box.x0)))
    rows = (int(H_TRACE - box.y1), int(H_TRACE - box.y0))
    plt.close(fig)
    return img, col, rows


def text(img, s, xy, scale=0.6, color=(255, 255, 255), thick=1):
    cv2.putText(img, s, xy, cv2.FONT_HERSHEY_SIMPLEX, scale, (0, 0, 0), thick + 3, cv2.LINE_AA)
    cv2.putText(img, s, xy, cv2.FONT_HERSHEY_SIMPLEX, scale, color, thick, cv2.LINE_AA)


def frames(video, first, n):
    """whole gray frames first .. first + n - 1 (-ss counts from the start of the stream)"""
    w, h = vs.size_of(video)
    p = subprocess.Popen([vs.FFMPEG, '-v', 'error', '-ss', '%.4f' % ((first - 0.5) / FPS), '-i', video, '-frames:v', str(n), '-vf', 'format=gray',
                          '-f', 'rawvideo', 'pipe:1'], stdout=subprocess.PIPE)
    for _ in range(n):
        raw = p.stdout.read(w * h)
        if len(raw) != w * h:
            break
        yield np.frombuffer(raw, np.uint8).reshape(h, w)
    p.stdout.close()
    p.wait()


def key_frames(video, first, n):
    """frame numbers of the compression key frames around the window"""
    t0 = float(subprocess.run([FFPROBE, '-v', 'error', '-select_streams', 'v:0', '-show_entries', 'stream=start_time', '-of', 'csv=p=0', video],
                              capture_output=True, text=True, check=True).stdout.strip().rstrip(','))
    out = subprocess.run([FFPROBE, '-v', 'error', '-select_streams', 'v:0', '-read_intervals', '%.2f%%+%.1f' % (max(first / FPS - 2, 0), n / FPS + 5),
                          '-show_entries', 'packet=pts_time,flags', '-of', 'csv=p=0', video], capture_output=True, text=True, check=True).stdout.split()
    return {int(round((float(l.split(',')[0]) - t0) * FPS)) for l in out if 'K' in l.split(',')[1]}


def render(c):
    cv2.setNumThreads(1)
    plot, col, (py0, py1) = trace_image(c)
    first = c['first'] + c['off']                             # video frame of the first shown sample
    keys = key_frames(c['video'], first - 1, N + 1)
    intra = len(keys) > 0.5 * N                              # every frame a key frame: nothing to skip
    codec_frame = np.array([not intra and ((first + k) in keys or (first + k - 1) in keys) for k in range(N)])
    a, b = c['anchor'], vs.BOX['pad']
    fw, fh = vs.size_of(c['video'])
    # one fixed window that holds the measured box in every frame, with room for the blur
    mx0, my0 = max(a[:, 0].min() + b[0] - 12, 0), max(a[:, 1].min() + b[1] - 12, 0)
    mx1, my1 = min(a[:, 0].max() + b[2] + 12, fw), min(a[:, 1].max() + b[3] + 12, fh)
    ax_, ay_ = np.median(a, 0).astype(int)
    cx0, cy0 = max(ax_ + FACE[0], 0), max(ay_ + FACE[1], 0)
    cx1, cy1 = min(ax_ + FACE[2], fw), min(ay_ + FACE[3], fh)
    scale = min(800 / (cx1 - cx0), H_TOP / (cy1 - cy0))
    enc = subprocess.Popen([vs.FFMPEG, '-v', 'error', '-y', '-f', 'rawvideo', '-pix_fmt', 'bgr24', '-s', '%dx%d' % (W, H_TOP + H_TRACE), '-r', str(PLAY_FPS), '-i', 'pipe:0',
                            '-c:v', 'libx264', '-preset', 'veryfast', '-crf', '23', '-pix_fmt', 'yuv420p', '-movflags', '+faststart', os.path.join(OUT, c['file'])],
                           stdin=subprocess.PIPE)
    again = np.full(N, np.nan)
    prev, change, n_done = None, np.zeros((b[3] - b[1], b[2] - b[0]), np.uint8), 0
    for j, g in enumerate(frames(c['video'], first - 1, N + 1)):
        blur = cv2.GaussianBlur(g[my0:my1, mx0:mx1], (0, 0), 1.0).astype(np.float32)
        if j == 0:
            prev = blur
            continue
        k = j - 1
        x, y = a[k]
        r0, r1, c0, c1 = y + b[1] - my0, y + b[3] - my0, x + b[0] - mx0, x + b[2] - mx0
        diff = np.abs(blur[r0:r1, c0:c1] - prev[r0:r1, c0:c1])
        prev = blur
        again[k] = diff.mean()
        if not codec_frame[k]:                                # key frames change the whole picture without movement: keep the last change picture
            change = np.clip(diff * GAIN, 0, 255).astype(np.uint8)
        canvas = np.zeros((H_TOP + H_TRACE, W, 3), np.uint8)
        view = cv2.cvtColor(g[cy0:cy1, cx0:cx1], cv2.COLOR_GRAY2BGR)
        cv2.rectangle(view, (x + b[0] - cx0, y + b[1] - cy0), (x + b[2] - cx0, y + b[3] - cy0), (0, 220, 255), 2)
        view = cv2.resize(view, (int((cx1 - cx0) * scale), int((cy1 - cy0) * scale)), interpolation=cv2.INTER_AREA)
        canvas[:view.shape[0], :view.shape[1]] = view
        text(canvas, 'clip %02d   %s' % (c['num'], c['title']), (12, 30), 0.8, (255, 255, 255), 2)
        text(canvas, '%s picture' % ('DIM' if c['dim'] else 'bright'), (12, 58), 0.65, (255, 255, 255), 1)
        text(canvas, 'yellow = measured box', (12, 84), 0.55, (0, 220, 255))
        px = 830
        text(canvas, 'what is measured: pixel change in the box', (px, 32), 0.6)
        text(canvas, 'since the last frame (x%d, same in all clips)' % GAIN, (px, 56), 0.6)
        canvas[72:72 + 220, px:px + 440] = cv2.cvtColor(cv2.resize(change, (440, 220), interpolation=cv2.INTER_AREA), cv2.COLOR_GRAY2BGR)
        q = bool(c['still'][k])
        colour = STILL_BGR if q else MOVE_BGR
        cv2.rectangle(canvas, (px, 320), (px + 440, 420), colour, -1)
        word = 'STILL' if q else 'MOVING'
        tw = cv2.getTextSize(word, cv2.FONT_HERSHEY_SIMPLEX, 2.2, 5)[0][0]
        cv2.putText(canvas, word, (px + (440 - tw) // 2, 395), cv2.FONT_HERSHEY_SIMPLEX, 2.2, (0, 0, 0), 5, cv2.LINE_AA)
        text(canvas, 'smoothed 60 ms:  %.2f' % c['smooth'][k], (px, 460), 0.75, (255, 255, 255), 2)
        text(canvas, 'still below:   %.2f' % c['cut'], (px, 492), 0.75, (255, 255, 255), 1)
        text(canvas, 'this frame:    %.2f' % c['stored'][k], (px, 524), 0.75, (190, 190, 190), 1)
        text(canvas, 'time %5.2f s   (HALF SPEED)' % (k / FPS), (px, 575), 0.6)
        panel = plot.copy()
        cv2.line(panel, (col(k), py0), (col(k), py1), (150, 20, 20), 2)
        canvas[H_TOP:] = panel
        enc.stdin.write(canvas.tobytes())
        n_done += 1
    enc.stdin.close()
    if enc.wait() or n_done != N:
        raise RuntimeError('%s: %d of %d frames written' % (c['file'], n_done, N))
    # computed again from the shown frames against the stored trace (key frames and the one after are interpolated in the stored trace: left out)
    use = ~codec_frame
    r_at = {}
    for lag in range(-5, 6):
        k = np.arange(max(0, -lag), min(N, N - lag))
        k = k[use[k]]
        r_at[lag] = float(np.corrcoef(again[k], c['stored'][k + lag])[0, 1])
    res = dict(r=r_at[0], ratio=float(np.median(again[use] / c['stored'][use])), lag=max(r_at, key=r_at.get))
    print('%s  still %4.1f of 15 s | recomputed vs stored: r %.3f, size ratio %.3f, best shift %+d frames' % (
        c['file'], c['still'].sum() / FPS, res['r'], res['ratio'], res['lag']), flush=True)
    return res


# ------------------------------------------------------------------------------------------------------------------ index
def overview(clips):
    fig, axes = plt.subplots(10, 3, figsize=(15, 19), sharex=True, sharey=True)
    for c, ax in zip(clips, axes.ravel()):
        shade(ax, c, 0)
        t = np.arange(N) / FPS
        ax.plot(t, c['stored'], color='#6B7280', lw=0.4)
        ax.plot(t, c['smooth'], color='black', lw=1.4)
        ax.axhline(c['cut'], color='#B91C1C', lw=1.0, ls='--')
        ax.set_title('%02d   %s   %s picture%s' % (c['num'], c['title'], 'DIM' if c['dim'] else 'bright', '' if c['kind'] == 'switch' else '   (stillest 15 s)'), fontsize=9, loc='left')
        ax.set_xlim(0, N / FPS)
        ax.set_ylim(0, YMAX)
    for ax in axes[-1]:
        ax.set_xlabel('time in clip (s)')
    for ax in axes[:, 0]:
        ax.set_ylabel('gray levels')
    fig.suptitle('All 30 clips on one scale.   Blue = labelled still, orange = labelled moving.   Grey = every frame, black = smoothed 60 ms (decides), red dashed = cut-off', fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.98))
    fig.savefig(os.path.join(OUT, 'overview.png'), dpi=90)
    plt.close(fig)


def index(clips, res):
    rows = []
    for c, r in zip(clips, res):
        rows.append(dict(clip=c['num'], file=c['file'], recording=c['short'], picture='dim' if c['dim'] else 'bright', pad_brightness=c['bright'], pad_contrast=c['contrast'],
                         window='random, both states' if c['kind'] == 'switch' else 'stillest 15 s', starts_at_video_s=round((c['first'] + c['off']) / FPS, 2),
                         cut_gray_levels=round(c['cut'], 2), still_share_whole_recording=round(c['still_share'], 3), still_s_in_clip=round(c['still'].sum() / FPS, 1),
                         recomputed_r=round(r['r'], 4), recomputed_size_ratio=round(r['ratio'], 4), best_shift_frames=r['lag']))
    with open(os.path.join(OUT, 'clips.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    h = ['<!doctype html><meta charset="utf-8"><title>Still / moving check</title>',
         '<style>body{font-family:Arial,sans-serif;margin:20px;max-width:1500px}div.g{display:grid;grid-template-columns:repeat(auto-fill,minmax(620px,1fr));gap:18px}'
         'video{width:100%;background:#000}p.c{margin:4px 0 0;font-size:14px}h2{margin-top:30px}</style>',
         '<h1>Is still / moving labelled correctly?  30 clips of 15 s, half speed</h1>',
         '<p>Labels: face motion smoothed over 60 ms, pauses and bouts under 0.3 s ignored. Same 15 s windows as <a href="../check30/index.html">the first set</a> (1 s smoothing).</p>',
         '<p>Watch the face and the change picture, then compare with the label and the trace. Same trace scale (0 to %g gray levels) and same brightening in all clips. '
         '<a href="overview.png">All 30 traces on one page</a>.</p>' % YMAX]
    for kind, head in (('switch', 'Clips 1-20: recordings with still time (random windows that hold both)'),
                       ('stillest', 'Clips 21-30: recordings that read almost never still (their stillest 15 s)')):
        h.append('<h2>%s</h2><div class="g">' % head)
        for c in clips:
            if c['kind'] != kind:
                continue
            h.append('<div><video controls preload="metadata" src="%s#t=0.1"></video><p class="c"><b>%02d &nbsp; %s</b> &nbsp; %s picture &nbsp; still below %.2f &nbsp; '
                     'still %.0f %% of the whole recording &nbsp; %.1f of 15 s here</p></div>' % (
                         c['file'], c['num'], c['title'], 'DIM' if c['dim'] else 'bright', c['cut'], 100 * c['still_share'], c['still'].sum() / FPS))
        h.append('</div>')
    open(os.path.join(OUT, 'index.html'), 'w', encoding='utf-8').write('\n'.join(h))


def main():
    numbers = [int(a) for a in sys.argv[1:] if a.isdigit()]
    clips = plan()
    for c in clips:
        print('%02d %-9s %-18s %-6s starts %7.1f s, still %4.1f of 15 s (whole recording %4.1f %%)' % (
            c['num'], c['kind'], c['short'], 'dim' if c['dim'] else 'bright', (c['first'] + c['off']) / FPS, c['still'].sum() / FPS, 100 * c['still_share']), flush=True)
    if sys.argv[1:] == ['plan']:
        return
    os.makedirs(OUT, exist_ok=True)
    with ProcessPoolExecutor(6) as ex:
        res = list(ex.map(render, [c for c in clips if not numbers or c['num'] in numbers]))
    if not numbers:
        overview(clips)
        index(clips, res)
    print('written to', OUT)


if __name__ == '__main__':
    main()
