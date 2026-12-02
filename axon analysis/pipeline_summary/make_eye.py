"""Eye clip of the pipeline summary: DLC pupil, pupil-dilation events and saccade onsets exactly as the analysis defines them.

    dlc-tf python (ffmpeg on PATH):   python make_eye.py

  * pupil ellipse / points = the stored eye csv of the session (DLC eye model, 7-of-8 jackknife ellipse fit); the cropped eye video (150 px) of DLC/work
  * pupil trace + dilation events = pupil_dilation/pupil_events.py (trace(), detect()) on the aggregated-file pupil of the xs export
  * saccade onsets = detect_saccades() from paper_figures/event_triggered.py, its source text executed unchanged (4 deg floor / 8 MAD, 0.5 s refractory)
  * sync check: pupil area of the aggregated file against pi/4 x width x height of the eye csv of the same frame
Output: plots/pipeline_summary/media/v6_eye_pupil_saccade_RB24_1423.mp4 (+ stills), merged into media/clips.json
"""
import json
import os
import re
import subprocess
import sys

import cv2
import matplotlib
import numpy as np
import pandas as pd
import scipy.io as sio
from scipy.ndimage import median_filter

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

import ps_common as pc  # noqa: E402
import pupil_events as pe  # noqa: E402

FPS = 50
PLAY_FPS = 25
DUR_S = 15
W, TOP_H, TR_H = 1120, 520, 230
SESSION = 'AnimalRB24_261105_1423'
NAME = 'v6_eye_pupil_saccade_RB24_1423'


def load_detect_saccades():
    """the production detector, from its source text (importing event_triggered pulls in the whole cross-session machinery)"""
    src = open(os.path.join(pc.AX, 'paper_figures', 'event_triggered.py'), encoding='utf-8').read()
    f = src[src.index('def detect_saccades'):src.index('def analyse')]
    ns = {'np': np}
    exec(f, ns)  # noqa: S102 - our own repo file
    return ns['detect_saccades']


def displacement(tc, az, el):
    """the 100 ms displacement the detector thresholds (same lines as detect_saccades, for the trace panel only)"""
    fs = 1 / np.median(np.diff(tc))
    a = median_filter(np.where(np.isfinite(az), az, np.nanmedian(az)), 5)
    e = median_filter(np.where(np.isfinite(el), el, np.nanmedian(el)), 5)
    k = max(1, int(round(0.1 * fs)))
    d = np.hypot(a[k:] - a[:-k], e[k:] - e[:-k])
    return np.concatenate([d, np.zeros(k)])


def put(img, s, xy, scale=0.6, color=(255, 255, 255), thick=1):
    cv2.putText(img, s, xy, cv2.FONT_HERSHEY_SIMPLEX, scale, color, thick, cv2.LINE_AA)


def main():
    E = pd.read_csv(os.path.join(pc.WORK, SESSION, 'eye_results', SESSION + '_eye.csv'), skiprows=2, low_memory=False)
    X = sio.loadmat(os.path.join(pc.CACHE, 'xs_rb24', SESSION + '_xs.mat'), variable_names=['tcam', 'PupilArea', 'PupilBad', 'PupilAzElRaw'], squeeze_me=True)
    tcam = np.asarray(X['tcam'], float)
    n_all = len(tcam)
    # sync check
    area_xs = np.asarray(X['PupilArea'], float)
    area_csv = np.pi / 4 * E['pupil_width'].values[:n_all].astype(float) * E['pupil_height'].values[:n_all].astype(float)
    ok = np.isfinite(area_xs) & np.isfinite(area_csv) & (np.asarray(X['PupilBad'], float)[:n_all] == 0)
    r_area = float(np.corrcoef(area_xs[ok], area_csv[ok])[0, 1])
    ratio = float(np.median(area_xs[ok] / area_csv[ok]))
    print('pupil area xs vs eye csv: r %.4f, median ratio %.3f (n %d)' % (r_area, ratio, ok.sum()))
    if r_area < 0.99:
        raise RuntimeError('eye csv and aggregated pupil do not line up')
    # pupil events and saccades (whole session)
    tr = pe.trace(dict(tcam=tcam, PupilArea=area_xs, PupilBad=np.asarray(X['PupilBad'], float)))
    ev = pe.detect(tr)
    det = load_detect_saccades()
    ae = np.asarray(X['PupilAzElRaw'], float)
    bad = np.asarray(X['PupilBad'], float) > 0
    ts, thr = det(tcam, ae[0], ae[1], bad)
    dsp = displacement(tcam, ae[0], ae[1])
    print('%d dilation events, %d saccades (threshold %.2f deg)' % (len(ev), len(ts), thr))
    # window: first 100000 frames only (file 00000), 1 s-clean, with a dilation (start to peak) and >= 3 saccades; prefer the most
    sac_i = np.searchsorted(tcam, ts)
    n = DUR_S * FPS
    best, bs = None, -1
    for s in range(60 * FPS, 99000 - n, FPS):
        e_in = [e for e in ev if s <= e['i'] and e['peak'] < s + n]
        k_in = int(((sac_i >= s) & (sac_i < s + n)).sum())
        if not e_in or k_in < 3:
            continue
        gap = np.mean(np.isnan(tr['s'][s:s + n]))
        if gap > 0.02:
            continue
        sc = k_in + 4 * len(e_in) - 40 * gap
        if sc > bs:
            best, bs = s, sc
    first = best
    print('window starts at %.1f s (frame %d)' % (first / FPS, first))
    # decode the eye video
    video = pc.eye_video(SESSION)
    p = subprocess.Popen([pc.ffmpeg(), '-v', 'error', '-ss', '%.4f' % ((first - 0.5) / FPS), '-i', video, '-frames:v', str(n), '-vf', 'format=gray', '-f', 'rawvideo', 'pipe:1'],
                         stdout=subprocess.PIPE, bufsize=150 * 150 * 16)
    frames = []
    for _ in range(n):
        raw = p.stdout.read(150 * 150)
        if len(raw) != 150 * 150:
            break
        frames.append(np.frombuffer(raw, np.uint8).reshape(150, 150))
    p.stdout.close()
    p.wait()
    assert len(frames) == n, len(frames)
    # trace panel
    t = np.arange(n) / FPS
    sl = slice(first, first + n)
    fig = plt.figure(figsize=((W + 0.5) / 100, (TR_H + 0.5) / 100), dpi=100)
    ax = fig.add_axes([0.07, 0.40, 0.915, 0.50])
    ax.plot(t, tr['s'][sl], color='k', lw=1.3)
    for e in ev:
        if e['peak'] >= first and e['i'] < first + n:
            ax.axvspan(max(e['i'] - first, 0) / FPS, min(e['peak'] - first, n) / FPS, color='tab:purple', alpha=0.2, lw=0)
    ax.set_ylabel('pupil diameter\n(% of p99.5)', fontsize=8)
    ax.tick_params(labelbottom=False, labelsize=8)
    ax2 = fig.add_axes([0.07, 0.17, 0.915, 0.20])
    ax2.plot(t, dsp[sl], color='tab:blue', lw=0.9)
    ax2.axhline(thr, color='tab:orange', ls='--', lw=1)
    for k in sac_i:
        if first <= k < first + n:
            ax2.axvline((k - first) / FPS, color='tab:red', lw=1.2)
            ax.axvline((k - first) / FPS, color='tab:red', lw=1.0, alpha=0.8)
    ax2.set_ylabel('eye move\n100 ms (deg)', fontsize=8)
    ax2.set_xlabel('time in this clip (s)   purple = dilation (start to peak), red = saccade onset, orange = %.1f deg threshold' % thr, fontsize=8)
    ax2.tick_params(labelsize=8)
    for a in (ax, ax2):
        a.set_xlim(0, n / FPS)
    fig.canvas.draw()
    plot = cv2.cvtColor(np.asarray(fig.canvas.buffer_rgba()), cv2.COLOR_RGBA2BGR)
    x0, x1 = ax.get_window_extent().x0, ax.get_window_extent().x1
    py0, py1 = int(TR_H - ax.get_window_extent().y1), int(TR_H - ax2.get_window_extent().y0)
    plt.close(fig)
    col = lambda i: int(round(x0 + (i / (n - 1)) * (x1 - x0)))  # noqa: E731
    os.makedirs(pc.MEDIA, exist_ok=True)
    out = os.path.join(pc.MEDIA, NAME + '.mp4')
    enc = subprocess.Popen([pc.ffmpeg(), '-v', 'error', '-y', '-f', 'rawvideo', '-pix_fmt', 'bgr24', '-s', '%dx%d' % (W, TOP_H + TR_H), '-r', str(PLAY_FPS), '-i', 'pipe:0',
                            '-c:v', 'libx264', '-preset', 'medium', '-crf', '27', '-pix_fmt', 'yuv420p', '-movflags', '+faststart', out], stdin=subprocess.PIPE)
    names = ['pupilN', 'pupilNE', 'pupilE', 'pupilSE', 'pupilS', 'pupilSW', 'pupilW', 'pupilNW']
    sc = 3.4
    stills, want = {}, {int(n * f) for f in (0.2, 0.5, 0.8)}
    for i in range(n):
        fr = first + i
        r = E.iloc[fr]
        view = cv2.resize(cv2.cvtColor(frames[i], cv2.COLOR_GRAY2BGR), None, fx=sc, fy=sc, interpolation=cv2.INTER_CUBIC)
        if np.isfinite(r['pupil_width']):
            cv2.ellipse(view, (int(r['pupil3d_x'] * sc), int(r['pupil3d_y'] * sc)), (int(r['pupil_width'] * sc / 2), int(r['pupil_height'] * sc / 2)),
                        float(np.degrees(r['pupil_theta'])), 0, 360, (0, 255, 0), 2)
        for nm in names:
            xx, yy, lk = r[nm], r[nm + '.1'], r[nm + '.2']
            if np.isfinite(xx):
                cv2.circle(view, (int(xx * sc), int(yy * sc)), 4, (0, 255, 255) if lk >= 0.8 else (0, 0, 255), -1)
        canvas = np.zeros((TOP_H + TR_H, W, 3), np.uint8)
        canvas[5:5 + view.shape[0], 5:5 + view.shape[1]] = view
        X0 = 540
        put(canvas, 'eye: pupil, dilations and saccades', (X0, 28), 0.6, (255, 255, 255), 1)
        put(canvas, '%s  H.264  half speed' % SESSION.replace('Animal', ''), (X0, 54), 0.5, (200, 200, 200))
        put(canvas, 't = %4.1f s  (recording %d:%04.1f)' % (i / FPS, int((fr / FPS) // 60), (fr / FPS) % 60), (X0, 76), 0.5, (200, 200, 200))
        d = tr['s'][fr]
        dil = [e for e in ev if e['i'] <= fr <= e['peak']]
        put(canvas, 'pupil diameter %s' % ('n/a (bad frames)' if not np.isfinite(d) else '%.0f %% of p99.5' % d), (X0, 125), 0.7)
        put(canvas, 'DILATING' if dil else 'no dilation event', (X0, 175), 1.2 if dil else 0.8, (255, 120, 180) if dil else (170, 170, 170), 2 if dil else 1)
        recent = [k for k in sac_i if 0 <= fr - k <= 10]
        put(canvas, 'SACCADE' if recent else 'eye steady', (X0, 245), 1.2 if recent else 0.8, (60, 60, 255) if recent else (170, 170, 170), 2 if recent else 1)
        put(canvas, 'eye az %.1f  el %.1f deg   move in 100 ms %.1f deg' % (ae[0][fr], ae[1][fr], dsp[fr]), (X0, 290), 0.5)
        put(canvas, 'green ellipse = DLC pupil fit; dots = 8 pupil points', (X0, 350), 0.45, (200, 200, 200))
        put(canvas, '(yellow likelihood >= 0.8, red below: frame would be bad)', (X0, 372), 0.45, (200, 200, 200))
        put(canvas, 'dilation = rise >= %g %% (start at %g %% of the rise, >= %.1f s)' % (pe.DELTA, 100 * pe.ONSET_FRAC, pe.MIN_DUR), (X0, 420), 0.45, (200, 200, 200))
        put(canvas, 'saccade = >= max(4, median + 8 MAD) deg in 100 ms, 0.5 s refractory', (X0, 442), 0.45, (200, 200, 200))
        panel = plot.copy()
        cv2.line(panel, (col(i), py0), (col(i), py1), (0, 0, 220), 2)
        canvas[TOP_H:] = panel
        enc.stdin.write(canvas.tobytes())
        if i in want:
            stills[i] = canvas.copy()
    enc.stdin.close()
    if enc.wait():
        raise RuntimeError('ffmpeg failed')
    tiles = [cv2.resize(v, (W // 2, (TOP_H + TR_H) // 2), interpolation=cv2.INTER_AREA) for _, v in sorted(stills.items())]
    cv2.imwrite(os.path.join(pc.MEDIA, NAME + '_stills.png'), np.vstack([np.hstack(tiles[:2]), np.hstack([tiles[2], np.zeros_like(tiles[2])])]))
    jpath = os.path.join(pc.MEDIA, 'clips.json')
    J = json.load(open(jpath)) if os.path.exists(jpath) else dict(clips=[])
    J['clips'] = [c for c in J['clips'] if c['name'] != NAME] + [dict(
        name=NAME, session=SESSION, t0_s=first / FPS, dur_s=DUR_S, codec='h264', mode='eye', title='eye: pupil dilation and saccades', size_mb=round(os.path.getsize(out) / 1e6, 2),
        sync_pupil_area_r=round(r_area, 4), n_events_session=len(ev), n_saccades_session=int(len(ts)), saccade_threshold_deg=round(float(thr), 2),
        note='window chosen to hold a dilation and >= 3 saccades; detector blind check: precision 47/48 clips, recall 36/48 on continuous video (RB24_261105_1423 only)')]
    json.dump(J, open(jpath, 'w'), indent=1, default=str)
    print('wrote', out)


if __name__ == '__main__':
    main()
