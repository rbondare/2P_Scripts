"""Static figures of the pipeline summary (current definitions only).  dlc-tf python:   python make_figures.py [fig names]

One question per panel, the answer in the title.  Everything is read from stored results; the formulas of the image-shift class are the ones of
brightness_qc/movement_states.build (re-implemented here, same lines).
Output: plots/pipeline_summary/figures/*.png and figures/numbers.json (every number quoted in a title)
"""
import json
import os
import subprocess
import sys

import cv2
import matplotlib
import numpy as np
import scipy.io as sio
from scipy.ndimage import gaussian_filter1d, uniform_filter1d

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

import ps_common as pc  # noqa: E402
import face_motion as fm  # noqa: E402
import quiet_cut as qc  # noqa: E402
import pupil_events as pe  # noqa: E402
import facts  # noqa: E402
import make_media as mm  # noqa: E402
import make_eye as me_  # noqa: E402

plt.rcParams.update({'font.size': 9, 'axes.titlesize': 10, 'axes.titleweight': 'bold', 'axes.spines.top': False, 'axes.spines.right': False, 'figure.dpi': 100})
FPS = 50
C = dict(whisk='#2563EB', on='#16A34A', art='#DC2626', jaw='#C026D3', pad='#EA580C', ctrl='#0891B2', pupil='#111827', sacc='#DC2626', img='#7C3AED', ball='#0F766E')
NUM = {}
os.makedirs(pc.FIG, exist_ok=True)


def save(fig, name):
    p = os.path.join(pc.FIG, name + '.png')
    fig.savefig(p, dpi=110, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print('wrote', p, flush=True)


def xs(session, names):
    p = next(os.path.join(d, session + '_xs.mat') for d in pc.XS_DIRS if os.path.exists(os.path.join(d, session + '_xs.mat')))
    return sio.loadmat(p, variable_names=names, squeeze_me=True)


def mid_frame(session, frac=0.6):
    T, info, _ = pc.load_whisker(session)
    video = pc.video_path(session)
    f = int(len(T) * frac)
    p = subprocess.run([pc.ffmpeg(), '-v', 'error', '-ss', '%.3f' % (f / FPS), '-i', video, '-frames:v', '1', '-f', 'image2pipe', '-vcodec', 'png', 'pipe:1'], capture_output=True)
    img = cv2.imdecode(np.frombuffer(p.stdout, np.uint8), cv2.IMREAD_GRAYSCALE)
    return img, int(T['anchor_x'].values[f]), int(T['anchor_y'].values[f]), f


# ------------------------------------------------------------------ F1 boxes
def fig_boxes():
    sess = [('AnimalRB24_261027_1456', 'MPEG-4, no spout'), ('AnimalRB24_261105_1549', 'H.264, no spout'), ('AnimalRB24_261105_1423', 'H.264, lick spout')]
    fig, axs = plt.subplots(1, 3, figsize=(15, 5.6))
    names = dict(front_top='front_top = whisking index', fan_down='fan_down = jaw / lick (JawME)', pad='pad = face motion (FacePadME)', ctrl='ctrl = background noise',
                 fan_front='fan_front (artifact check only)')
    cols = dict(front_top='#16A34A', fan_down='#C026D3', pad='#EA580C', ctrl='#0891B2', fan_front='#9CA3AF')
    win = (-340, -320, 360, 340)                         # wider than the video crop so that the ctrl box (-320..-200, -300..-180) is inside
    for ax, (s, lab) in zip(axs, sess):
        img, ax_, ay_, f = mid_frame(s)
        x0, y0 = ax_ + win[0], ay_ + win[1]
        assert x0 >= 0 and y0 >= 0, 'nose too close to the frame edge for the wide window'
        ax.imshow(img[y0:ay_ + win[3], x0:ax_ + win[2]], cmap='gray', extent=(win[0], win[2], win[3], win[1]), vmin=0, vmax=np.percentile(img, 99.7))
        for k, (a, b, c, d) in fm.BOXES.items():
            ax.add_patch(plt.Rectangle((a, b), c - a, d - b, fill=False, ec=cols[k], lw=2.4 if k == 'front_top' else 1.3, ls='--' if k == 'fan_front' else '-'))
        ax.plot(0, 0, 'r.', ms=10)
        ax.set_xlim(win[0], win[2])
        ax.set_ylim(win[3], win[1])
        ax.set_title('%s  %s' % (s.replace('Animal', ''), lab), fontsize=9)
        ax.set_xlabel('px from the nose anchor (red)')
        ax.spines[['left', 'bottom']].set_visible(True)
    axs[0].legend(handles=[plt.Line2D([], [], color=cols[k], lw=2.4 if k == 'front_top' else 1.3, ls='--' if k == 'fan_front' else '-', label=names[k]) for k in names],
                  loc='lower left', fontsize=7, framealpha=0.85)
    fig.suptitle('Five boxes follow the nose: only the upper-left whisker box (front_top, above the spout) gives the whisking index', fontweight='bold', fontsize=11)
    fig.tight_layout()
    save(fig, 'fig_boxes')


# ------------------------------------------------------------------ F2 index distributions
def fig_index_distribution():
    sess = [('AnimalRB24_261027_1456', 'RB24 10-27 (MPEG-4)'), ('AnimalRB24_261105_1549', 'RB24 11-05 1549 (H.264)'), ('AnimalRB24_261105_1423', 'RB24 11-05 1423 (H.264, spout)'),
            ('AnimalRB23_261022_1908', 'RB23 10-22 (MPEG-4)')]
    fig, axs = plt.subplots(1, 4, figsize=(15, 3.4), sharey=False)
    for ax, (s, lab) in zip(axs, sess):
        T, info, _ = pc.load_whisker(s)
        idx = T['whisk_index'].values.astype(float)[~T['artifact'].values.astype(bool)]
        lo, hi = info.get('whisk_off_below_index'), info.get('whisk_on_above_index')
        if lo is None:
            lo, hi = fm.ON_OFF[info['codec']]
        ax.hist(np.log10(np.clip(idx, 0.2, None)), 120, color=C['whisk'], alpha=0.85)
        ax.axvline(0, color='gray', ls=':', label='rest = 1')
        ax.axvline(np.log10(lo), color='tab:orange', ls='--')
        ax.axvline(np.log10(hi), color='tab:orange', ls='--', label='off / on level')
        p5 = float(np.percentile(idx, 5))
        on = float(np.nanmean(np.nan_to_num(T['whisk_on'].values.astype(float))[~T['artifact'].values.astype(bool)]))
        NUM['index_dist_' + s.replace('Animal', '')] = dict(p5=round(p5, 2), median=round(float(np.median(idx)), 2), p95=round(float(np.percentile(idx, 95)), 2), frac_on=round(on, 2))
        ax.set_title('%s\n5th pct %.2f, on %.0f %%' % (lab, p5, 100 * on), fontsize=9)
        ax.set_xlabel('log10 whisking index')
        ax.set_yticks([])
    axs[0].legend(fontsize=7)
    fig.suptitle('Where the on / off levels cut each recording: RB24 rests below the levels, RB23 never gets near rest', fontweight='bold', fontsize=11, y=1.04)
    save(fig, 'fig_index_distribution')


# ------------------------------------------------------------------ F3 validation
def fig_validation():
    R = os.path.join(pc.AX, 'whisking_lick_check', 'fix2_rollout')
    h = os.path.join(R, 'h264_blind_check')
    m4 = r'C:\Users\rbondarenko\DLC\whisking_check\clips'
    sets = [('MPEG-4, 23 blind clips (5 s)', os.path.join(m4, 'answer_key.csv'), os.path.join(m4, 'your_answers.csv'), 5.0, 'mpeg4'),
            ('H.264, 51 blind clips (5 s and 3 s)', None, None, None, 'h264')]
    fig, axs = plt.subplots(1, 2, figsize=(15, 4.4))
    res, rows4 = facts.clip_check(sets[0][1], sets[0][2], 5.0)
    r1, rows1 = facts.clip_check(os.path.join(h, 'answer_key_set1.csv'), os.path.join(h, 'your_answers_set1.csv'), 5.0)
    r2, rows2 = facts.clip_check(os.path.join(h, 'answer_key_strat.csv'), os.path.join(h, 'your_answers_strat.csv'), 3.0)
    for ax, (title, *_, codec), rows in ((axs[0], sets[0], rows4), (axs[1], sets[1], rows1 + rows2)):
        rows = sorted(rows, key=lambda r: r['mean_index'])
        x = np.arange(len(rows))
        y = np.array([r['mean_index'] for r in rows])
        yes = np.array([r['user'] == 'y' for r in rows])
        wrong = np.array([(r['on_frac'] > 0.5) != (r['user'] == 'y') for r in rows])
        ax.scatter(x[yes], y[yes], s=42, color=C['on'], label='you: whisking')
        ax.scatter(x[~yes], y[~yes], s=42, color='#6B7280', label='you: still')
        ax.scatter(x[wrong], y[wrong], s=150, facecolor='none', edgecolor='#DC2626', lw=1.8, label='code disagrees (whisk_on > 50 % of the clip)')
        lo, hi = fm.ON_OFF[codec]
        ax.axhline(hi, color='tab:orange', ls='--', lw=1)
        ax.axhline(lo, color='tab:orange', ls='--', lw=1)
        ax.axhline(1, color='gray', ls=':', lw=1)
        ax.set_yscale('log')
        ax.set_yticks([0.8, 1, 1.5, 2, 3, 5, 8])
        ax.set_yticklabels(['0.8', '1', '1.5', '2', '3', '5', '8'])
        ax.minorticks_off()
        ax.set_xlabel('clips, sorted by window-mean index')
        ax.set_ylabel('window-mean whisking index')
        n_w = int(wrong.sum())
        ax.set_title('%s: %d of %d clips disagree' % (title, n_w, len(rows)))
        ax.legend(fontsize=7, loc='upper left')
        NUM['validation_' + codec] = dict(n=len(rows), wrong=n_w, wrong_clips=[(r['clip'], r['session'].replace('Animal', ''), round(r['mean_index'], 2)) for r, w in zip(rows, wrong) if w])
    fig.suptitle('Index vs your blind labels: the 2 MPEG-4 disagreements are RB23 stretches, the 3 H.264 ones sit at index 1.3-1.4', fontweight='bold', fontsize=11, y=1.02)
    save(fig, 'fig_validation_blind_clips')


# ------------------------------------------------------------------ F4 lick-triggered
def fig_lick_triggered(session='AnimalRB24_261105_1423'):
    T, info, _ = pc.load_whisker(session)
    lf, lt, tcam = mm.lick_frames_of(session)
    n = len(T)
    ok = (lf > 60) & (lf < n - 60) & (np.asarray(T['artifact'].values) == 0)[np.clip(lf, 0, n - 1)]
    lf = lf[ok]
    lags = np.arange(-25, 26)
    out = {}
    rng = np.random.default_rng(3)
    fig, axs = plt.subplots(1, 3, figsize=(15, 3.8))
    for ax, k, lab, col in zip(axs, ('me_fan_down', 'me_front_top', 'me_pad'), ('jaw / lick box (fan_down)', 'whisker box (front_top)', 'pad box'), (C['jaw'], C['on'], C['pad'])):
        v = T[k].values.astype(float)
        v = v / np.nanmedian(v)
        avg = np.nanmean(v[lf[:, None] + lags[None, :]], 0)
        null = np.array([np.nanmean(v[(lf + rng.integers(FPS * 20, n - FPS * 20))[:, None] % (n - 70) + 35 + lags[None, :]], 0) for _ in range(100)])
        ax.fill_between(lags / FPS, np.percentile(null, 2.5, 0), np.percentile(null, 97.5, 0), color='#D1D5DB', label='licks shifted in time (95 %)')
        ax.plot(lags / FPS, avg, color=col, lw=2, label='average over %d licks' % len(lf))
        ax.axvline(0, color='k', lw=0.6)
        base = float(np.median(null))
        out[k] = dict(peak_rel=round(float(avg.max() / base), 2), peak_lag_ms=int(lags[np.argmax(avg)] * 20), min_rel=round(float(avg.min() / base), 2),
                      wave_pct=round(100 * float((avg.max() - avg.min()) / base), 1))
        ax.set_title('%s:\nlick-locked wave = %.0f %% of its typical level' % (lab, out[k]['wave_pct']), fontsize=9)
        ax.set_xlabel('time from the lick (s)')
        ax.set_ylabel('motion / session median')
        ax.legend(fontsize=7)
    NUM['lick_triggered'] = dict(session=session.replace('Animal', ''), n_licks=int(len(lf)), **out)
    fig.suptitle('Lick-triggered motion, RB24 11-05 1423 (spout session, all sensor licks, running and still together): the jaw box follows the licks, the whisker box less',
                 fontweight='bold', fontsize=10, y=1.06)
    save(fig, 'fig_lick_triggered')


# ------------------------------------------------------------------ image shift (brain movement, in plane)
def image_distance(xo, yo, still, fs):
    """movement_states.build lines 73-82: distance of the registration shift from the shift the image has while the face is still (running mean of the
    face-still frames, 300 s window), 1 s mean; limit = 95th percentile of that distance while the face is still"""
    n = len(xo)
    w = int(round(fs))
    st = still.astype(float)
    W = int(300 * fs) | 1
    wg = uniform_filter1d(st, W)
    thin = wg * W < 3 * fs
    ref = [np.interp(np.arange(n), np.flatnonzero(~thin), (uniform_filter1d(v * st, W) / np.maximum(wg, 1e-12))[~thin]) for v in (xo, yo)]
    disp = uniform_filter1d(np.hypot(xo - ref[0], yo - ref[1]), w)
    return disp, float(np.percentile(disp[still], 95))


def session_state(session, cut=None):
    """per 2P frame: tca, still mask (face-still rule on camera frames), face-moving mask; the shifts"""
    X = xs(session, ['tca', 'tcam'])
    tca, tcam = np.asarray(X['tca'], float), np.asarray(X['tcam'], float)
    T, info, _ = pc.load_whisker(session)
    pad = T['me_pad'].values.astype(float)[:len(tcam)]
    cut = float(np.exp(qc.cut_ln(session))) if cut is None else cut
    mv, _ = qc.moving_frames(tcam, pad, cut)
    mv2p = np.interp(tca, tcam, mv.astype(float)) > 0.5
    sh = np.load(os.path.join(pc.OUT, 'cache', session + '_shifts.npz'))
    xo, yo = sh['xoff'], sh['yoff']
    assert len(xo) == len(tca), (len(xo), len(tca))
    fs = 1 / np.median(np.diff(tca))
    still = ~mv2p
    disp, lim = image_distance(xo, yo, still, fs)
    cls = np.where(disp > lim, 2, np.where(still, 0, 1))
    return dict(tca=tca, tcam=tcam, T=T, mv2p=mv2p, still=still, xo=xo, yo=yo, disp=disp, lim=lim, cls=cls, fs=fs, cut=cut)


def fig_brain_motion(session='AnimalRB24_261027_1456'):
    S = session_state(session)
    tca, fs = S['tca'], S['fs']
    frac = [float((S['cls'] == k).mean()) for k in range(3)]
    NUM['brain_motion'] = dict(session=session.replace('Animal', ''), fs=round(fs, 2), limit_px=round(S['lim'], 3), frac_still=round(frac[0], 3), frac_moving_steady=round(frac[1], 3),
                               frac_image_moved=round(frac[2], 3), max_abs_x=float(np.abs(S['xo']).max()), max_abs_y=float(np.abs(S['yo']).max()))
    fig, axs = plt.subplots(3, 1, figsize=(15, 7.4), gridspec_kw=dict(height_ratios=[1.0, 1.3, 0.35]))
    ax = axs[0]
    ds = max(len(tca) // 6000, 1)
    ax.plot(tca[::ds] / 60, S['xo'][::ds], color=C['img'], lw=0.5, label='x shift')
    ax.plot(tca[::ds] / 60, S['yo'][::ds], color='#9CA3AF', lw=0.5, label='y shift')
    ax.set_ylabel('registration shift (px)')
    ax.set_xlabel('recording time (min)')
    ax.legend(loc='upper right', ncol=2, fontsize=7)
    ax.set_title('How far does the image move? Rigid suite2p shift of %s stays within +-%.0f px' % (session.replace('Animal', ''), max(NUM['brain_motion']['max_abs_x'], NUM['brain_motion']['max_abs_y'])))
    ax = axs[1]
    lo = tca[-1] / 2 - 90
    sl = (tca >= lo) & (tca < lo + 180)
    ax.fill_between(tca[sl] - lo, 0, 1, where=S['mv2p'][sl], color='#BBF7D0', lw=0, transform=ax.get_xaxis_transform(), label='face moving (pad rule)')
    ax.plot(tca[sl] - lo, S['disp'][sl], color=C['img'], lw=1.3, label='image distance from the face-still position (1 s mean)')
    ax.axhline(S['lim'], color='tab:orange', ls='--', label='limit = 95th pct at rest (%.2f px)' % S['lim'])
    ax.set_ylabel('distance (px)')
    ax.legend(loc='upper right', fontsize=7, ncol=3)
    ax.set_title('Class of every moment (3 min zoom): still / face moving with the image steady / image moved. Depth (z) is NOT measured')
    ax = axs[2]
    cmap = {0: '#E5E7EB', 1: '#86EFAC', 2: '#7C3AED'}
    for k in range(3):
        m = (S['cls'][sl] == k)
        ax.fill_between(tca[sl] - lo, 0, 1, where=m, color=cmap[k], lw=0, step='mid')
    ax.set_yticks([])
    ax.set_xlabel('time in this stretch (s)')
    ax.text(1.002, 0.5, '%.0f %% still\n%.0f %% face moving, image steady\n%.0f %% image moved\n(whole recording)' % (100 * frac[0], 100 * frac[1], 100 * frac[2]), transform=ax.transAxes, fontsize=7, va='center')
    for a in axs[1:]:
        a.set_xlim(0, 180)
    fig.tight_layout()
    save(fig, 'fig_brain_motion')


# ------------------------------------------------------------------ four rules
def fig_four_rules(session='AnimalRB24_261027_1456'):
    S = session_state(session)
    T = S['T']
    tca, tcam = S['tca'], S['tcam']
    pad = T['me_pad'].values.astype(float)
    n = len(tcam)
    pad60 = gaussian_filter1d(pad, 3)
    art = T['artifact'].values.astype(bool)
    lo, hi = np.percentile(pad60[np.isfinite(pad60) & ~art], [1, 99])         # v4_movement.m: range without artifact frames
    v4_move = pad60 > lo + 0.20 * (hi - lo)                                  # v4_movement 'moving'
    whisk = np.nan_to_num(T['whisk_on'].values.astype(float)) > 0
    t0 = float(tcam[n // 2]) - 45
    sl = (tcam >= t0) & (tcam < t0 + 90)
    s2 = (tca >= t0) & (tca < t0 + 90)
    rows = [('whisk_on: whisker-box index above 1.76 (MPEG-4)', whisk[:n], tcam, sl, C['on']),
            ('face moving: pad motion above the cut-off %.2f, 60 ms, bouts >= 0.3 s' % S['cut'], S['mv2p'], tca, s2, C['pad']),
            ("V4 'moving': pad (60 ms) above 20 %% of its 1st-99th pct range (>= %.1f gray levels), before the start rules" % (lo + 0.2 * (hi - lo)), v4_move[:n], tcam, sl, '#92400E'),
            ('image moved: shift distance above its 95th pct at rest', S['cls'] == 2, tca, s2, C['img'])]
    fig, axs = plt.subplots(len(rows), 1, figsize=(15, 5.4), sharex=True, gridspec_kw=dict(hspace=0.75))
    allm = []
    for ax, (lab, m, t, s, col) in zip(axs, rows):
        ax.fill_between(t[s] - t0, 0, 1, where=m[s], color=col, lw=0, step='mid')
        ax.set_yticks([])
        ax.set_ylabel(lab.split(':')[0], rotation=0, ha='right', va='center', fontsize=8)
        ax.set_title(lab, fontsize=8, loc='left', pad=1, fontweight='normal')
        ax.set_xlim(0, 90)
        ax.spines['left'].set_visible(False)
        allm.append(np.interp(np.arange(0, 90, 0.1), t[s] - t0, m[s].astype(float)) > 0.5)
    axs[-1].set_xlabel('time (s)')
    on_frac = [float(a.mean()) for a in allm]
    agree = float(np.mean(allm[0] == allm[1]))
    NUM['four_rules'] = dict(session=session.replace('Animal', ''), window_s=[round(t0, 1), round(t0 + 90, 1)], fraction_on=[round(x, 2) for x in on_frac],
                             agree_whisk_vs_face=round(agree, 2), pad_range_lo_hi=[round(float(lo), 2), round(float(hi), 2)])
    fig.suptitle('Four "moving" rules on the same 90 s of %s: whisking %.0f %%, face moving %.0f %%, V4 moving %.0f %%, image moved %.0f %% of the time' % (
        session.replace('Animal', ''), *(100 * x for x in on_frac)), fontweight='bold', fontsize=11, y=0.97)
    save(fig, 'fig_four_rules')


# ------------------------------------------------------------------ everything on one axis
def fig_overview(session='AnimalRB24_261105_1423'):
    T, info, _ = pc.load_whisker(session)
    X = xs(session, ['tca', 'tcam', 'dFF_pipe', 'PupilArea', 'PupilBad', 'PupilAzElRaw', 'loco_t', 'loco_fwd', 'loco_side', 'loco_sync_ok'])
    tca, tcam = np.asarray(X['tca'], float), np.asarray(X['tcam'], float)
    lf, lt, _ = mm.lick_frames_of(session)
    tr = pe.trace(dict(tcam=tcam, PupilArea=np.asarray(X['PupilArea'], float), PupilBad=np.asarray(X['PupilBad'], float)))
    ev = pe.detect(tr)
    det = me_.load_detect_saccades()
    ae = np.asarray(X['PupilAzElRaw'], float)
    ts, thr = det(tcam, ae[0], ae[1], np.asarray(X['PupilBad'], float) > 0)
    S = session_state(session, cut=1.65)
    # ball speed on 0.2 s bins
    lt_, fw, sd = (np.asarray(X[k], float) for k in ('loco_t', 'loco_fwd', 'loco_side'))
    nb = int(lt_.max() / 0.2) + 1
    b = np.minimum((lt_ / 0.2).astype(int), nb - 1)
    sp = np.hypot(np.bincount(b, np.nan_to_num(fw), nb), np.bincount(b, np.nan_to_num(sd), nb)) / 0.2
    tb = (np.arange(nb) + 0.5) * 0.2
    pop = np.nanmean(np.asarray(X['dFF_pipe'], float), 0)
    pop = gaussian_filter1d(np.nan_to_num(pop), 0.5 * S['fs'])
    # window: 180 s with whisking on and off, >= 2 lick bouts, >= 1 dilation, a running stretch
    best, bs = None, -1
    on = np.nan_to_num(T['whisk_on'].values.astype(float)) > 0
    for s in range(120, int(tcam[-1]) - 400, 15):
        m = (tcam >= s) & (tcam < s + 180)
        w = on[:len(tcam)][m]
        if w.mean() < 0.25 or w.mean() > 0.75:
            continue
        nl = ((lt >= s) & (lt < s + 180)).sum()
        nd = sum(1 for e in ev if s <= e['t'] < s + 180)
        ns = ((ts >= s) & (ts < s + 180)).sum()
        spd = sp[(tb >= s) & (tb < s + 180)]
        sc = min(nl, 100) / 100 + min(nd, 10) / 10 + min(ns, 10) / 10 + (spd > 30).mean() * 2
        if sc > bs:
            best, bs = s, sc
    t0 = best
    rngx = (0, 180)
    fig, axs = plt.subplots(8, 1, figsize=(15, 11.5), sharex=True, gridspec_kw=dict(height_ratios=[1, 1.2, 1, 1.2, 0.5, 0.9, 0.5, 0.9]))
    sl = (tcam >= t0) & (tcam < t0 + 180)
    sl2 = (tca >= t0) & (tca < t0 + 180)
    ax = axs[0]
    ax.plot(tca[sl2] - t0, pop[sl2], color='#0F172A', lw=0.8)
    ax.set_ylabel('axon population\n(pipeline dF/F,\nnoise-normalised)', fontsize=8)
    ax = axs[1]
    idx = T['whisk_index'].values.astype(float)[:len(tcam)]
    for a, bb in mm.runs(on[:len(tcam)] & sl):
        ax.axvspan(tcam[a] - t0, tcam[min(bb, len(tcam) - 1)] - t0, color='tab:green', alpha=0.18, lw=0)
    ax.plot(tcam[sl] - t0, idx[sl], color=C['whisk'], lw=0.9)
    for lev in fm.ON_OFF['h264']:
        ax.axhline(lev, color='tab:orange', ls='--', lw=0.8)
    ax.axhline(1, color='gray', ls=':', lw=0.8)
    ax.set_ylabel('whisking index\n(green = whisk_on)', fontsize=8)
    ax = axs[2]
    for k, c, lab in (('me_fan_down', C['jaw'], 'jaw / lick box'), ('me_pad', C['pad'], 'pad box')):
        v = gaussian_filter1d(T[k].values.astype(float), 3)[:len(tcam)]
        ax.plot(tcam[sl] - t0, v[sl] / np.nanpercentile(v, 5), color=c, lw=0.7, label=lab)
    ax.set_yscale('log')
    ax.legend(fontsize=7, ncol=2, loc='upper right')
    ax.set_ylabel('jaw, pad motion\n(x own 5th pct)', fontsize=8)
    ax = axs[3]
    ax.plot(tcam[sl] - t0, tr['s'][sl], color=C['pupil'], lw=1.0)
    for e in ev:
        if t0 <= e['t'] < t0 + 180:
            ax.axvspan(e['t'] - t0, e['t_peak'] - t0, color='tab:purple', alpha=0.2, lw=0)
    ax.set_ylabel('pupil diameter\n(% of p99.5;\npurple = dilation)', fontsize=8)
    ax = axs[4]
    k = ts[(ts >= t0) & (ts < t0 + 180)] - t0
    ax.vlines(k, 0, 1, color=C['sacc'], lw=0.9)
    ax.set_yticks([])
    ax.set_ylabel('saccades', fontsize=8)
    ax = axs[5]
    m = (tb >= t0) & (tb < t0 + 180)
    ax.fill_between(tb[m] - t0, 0, sp[m], color=C['ball'], lw=0, step='mid')
    ax.set_ylabel('ball speed (mm/s)\nsync flag 0 = not\nverified', fontsize=8)
    ax = axs[6]
    k = lt[(lt >= t0) & (lt < t0 + 180)] - t0
    ax.vlines(k, 0, 1, color='k', lw=0.5)
    ax.set_yticks([])
    ax.set_ylabel('licks\n(sensor)', fontsize=8)
    ax = axs[7]
    ax.plot(tca[sl2] - t0, S['disp'][sl2], color=C['img'], lw=0.9)
    ax.axhline(S['lim'], color='tab:orange', ls='--', lw=0.8)
    ax.set_ylabel('image shift\ndistance (px)', fontsize=8)
    ax.set_xlabel('time (s)')
    ax.set_xlim(*rngx)
    sync_ok = int(np.asarray(X['loco_sync_ok']).ravel()[0]) if np.size(X['loco_sync_ok']) else -1
    NUM['overview'] = dict(session=session.replace('Animal', ''), t0=round(float(t0), 1), ball_sync_ok=sync_ok, n_dilations=sum(1 for e in ev if t0 <= e['t'] < t0 + 180),
                           n_saccades=int(((ts >= t0) & (ts < t0 + 180)).sum()), n_licks=int(((lt >= t0) & (lt < t0 + 180)).sum()))
    fig.suptitle('Every measure on one time axis, RB24 11-05 1423 (H.264, lick task), 180 s from %.0f s: what the signals look like side by side (ball sync ok flag = %d)' % (t0, sync_ok),
                 fontweight='bold', fontsize=11, y=0.995)
    fig.tight_layout()
    save(fig, 'fig_one_axis_overview')


ALL = dict(boxes=fig_boxes, index=fig_index_distribution, validation=fig_validation, lick=fig_lick_triggered, brain=fig_brain_motion, rules=fig_four_rules, overview=fig_overview)


def main():
    want = sys.argv[1:] or list(ALL)
    jp = os.path.join(pc.FIG, 'numbers.json')
    old = json.load(open(jp)) if os.path.exists(jp) else {}
    NUM.update(old)
    for k in want:
        print('==', k, flush=True)
        ALL[k]()
        json.dump(NUM, open(jp, 'w'), indent=1, default=str)


if __name__ == '__main__':
    main()
