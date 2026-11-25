"""Do the camera's whisking box and face-pad box measure what their names say, and why do they disagree?   (read-only on the videos and whisker csvs)

Run in the dlc-tf environment (needs cv2, pandas, scipy, matplotlib, and ffmpeg / ffprobe on PATH):
    python face_whisk_check.py survey                 all sessions, from the whisker csvs only: r between the boxes, with background noise removed   (~2 min)
    python face_whisk_check.py rest [worker n]        all sessions: 150 x 1 s video windows, forepaw motion = sensor-free rest test                   (~1 h alone; start n workers)
    python face_whisk_check.py rest-summary           table + figure from the 'rest' output
    python face_whisk_check.py maps <session> ...     per-pixel motion maps of the two extreme states (whisk box high / pad low and the reverse)       (~3 min each)
    python face_whisk_check.py scan <session> ...     whole video: eye-region displacement, whisker shafts on an arc in front of the snout, forepaw     (~15 min each)
<session> = AnimalRB23_261022_1908.  Output: ../plots/face_whisk_check/  (per-frame scan files and rest-test windows: 2P_cache/face_whisk_check).

Names: 'whisk box' = front_top (above and in front of the snout) = Behav.WhiskIndex;  'pad box' = pad (whisker-pad skin) = Behav.FacePadME, plotted as 'face motion'.
"""
import glob
import json
import os
import subprocess
import sys

import cv2
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.ndimage import binary_dilation, gaussian_filter1d

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'DLC', 'face_model'))
import face_motion as fm  # noqa: E402

ROOT = r'Z:\Group Members\Rima\preCamera'
OUT = os.path.join(HERE, '..', 'plots', 'face_whisk_check')
CACHE = r'C:\Users\rbondarenko\2P_cache\face_whisk_check'       # per-frame scan files, outside the repo
os.makedirs(CACHE, exist_ok=True)
FPS = 50
# boxes relative to the nose anchor (dx0, dy0, dx1, dy1), full-resolution px
PAW = (180, 380, 520, 490)          # forepaws / ball surface under the chest
EYE = (130, -200, 330, -40)         # eye and the skin around it: head / face displacement
MAP_CROP = (-340, -260, 330, 300)
ARC_CENTRE, ARC_R, ARC_DEG, ARC_N = (120, -10), 250, (-15.0, 40.0), 220      # arc through the whisker shafts in front of the pad
STILL_ABOVE_CTRL = 2.0              # forepaw ME below background + this (gray levels / frame) = forepaws at rest


def sessions():
    return sorted(glob.glob(os.path.join(ROOT, 'AnimalRB2[234]', '*', 'whisker_results', '*_whisker.csv')))


def folder(name):
    return os.path.join(ROOT, name.split('_')[0], name)


def load_csv(name):
    return pd.read_csv(os.path.join(folder(name), 'whisker_results', name + '_whisker.csv'))


def video_of(name):
    return glob.glob(os.path.join(folder(name), '*.mp4'))[0]


def open_video(path):
    cap = cv2.VideoCapture(path)
    if int(cap.get(3)) == 0:                      # first open over the network can time out
        cap = cv2.VideoCapture(path)
    if int(cap.get(3)) == 0:
        raise RuntimeError('cannot open ' + path)
    return cap


def corr(a, b):
    ok = np.isfinite(a) & np.isfinite(b)
    return float(np.corrcoef(a[ok], b[ok])[0, 1]) if ok.sum() > 20 else np.nan


def partial(a, b, c):
    ok = np.isfinite(a) & np.isfinite(b) & np.isfinite(c)
    m = np.stack([np.ones(ok.sum()), c[ok]], 1)
    res = [v[ok] - m @ np.linalg.lstsq(m, v[ok], rcond=None)[0] for v in (a, b)]
    return float(np.corrcoef(*res)[0, 1])


def binned(x, art, width):
    x = np.array(x, float)
    x[art] = np.nan
    n = len(x) // width * width
    m = x[:n].reshape(-1, width)
    c = np.isfinite(m).sum(1)
    return np.where(c > width // 2, np.nansum(m, 1) / np.maximum(c, 1), np.nan)


# ------------------------------------------------------------------ survey
def survey():
    def nsm(x, s):
        m = np.isfinite(x).astype(float)
        num = gaussian_filter1d(np.where(m > 0, x, 0), s)
        den = gaussian_filter1d(m, s)
        return np.where(den > 0.05, num / np.maximum(den, 1e-9), np.nan)

    rows = []
    for f in sessions():
        name = os.path.basename(f)[:-len('_whisker.csv')]
        t = pd.read_csv(f)
        art = binary_dilation(t.artifact.values > 0, iterations=25)
        g = {k: binned(t['me_' + k], art, 10) for k in ('front_top', 'pad', 'ctrl')}
        # 0.2 s grid, log, 1-30 s band-pass: the recipe of the per-recording flags
        lg = {k: nsm(np.log(np.maximum(v, 1e-6)), 5) - nsm(np.log(np.maximum(v, 1e-6)), 150) for k, v in g.items()}
        rows.append(dict(session=name, r_whisk_pad=corr(lg['front_top'], lg['pad']), r_whisk_pad_background_removed=partial(lg['front_top'], lg['pad'], lg['ctrl']),
                         whisk_box_me=float(np.nanmedian(g['front_top'])), pad_box_me=float(np.nanmedian(g['pad'])), background_me=float(np.nanmedian(g['ctrl']))))
        print(name, '%.2f' % rows[-1]['r_whisk_pad'], flush=True)
    pd.DataFrame(rows).round(3).to_csv(os.path.join(OUT, 'box_survey.csv'), index=False)


# ------------------------------------------------------------------ rest test (sampled video windows)
def rest(worker=0, n_workers=1, n_win=150, wlen=50):
    rows = []
    for f in sessions()[worker::n_workers]:
        name = os.path.basename(f)[:-len('_whisker.csv')]
        t = pd.read_csv(f)
        video = video_of(name)
        key = fm.keyframes(video)
        ax, ay = int(t.anchor_x.median()), int(t.anchor_y.median())
        cap = open_video(video)
        w, h = int(cap.get(3)), int(cap.get(4))
        x0, y0, x1, y1 = ax + PAW[0], ay + PAW[1], min(ax + PAW[2], w), min(ay + PAW[3], h)
        for s in np.linspace(100, min(len(t), len(key)) - wlen - 100, n_win).astype(int):
            cap.set(cv2.CAP_PROP_POS_FRAMES, int(s))
            prev, me = None, []
            for i in range(wlen):
                ok, frame = cap.read()
                if not ok:
                    break
                g = cv2.GaussianBlur(cv2.cvtColor(frame[y0:y1, x0:x1], cv2.COLOR_BGR2GRAY), (0, 0), 1).astype(np.float32)
                if prev is not None and not (key[s + i] or key[s + i - 1]):
                    me.append(np.abs(g - prev).mean())
                prev = g
            sl = t.iloc[s:s + wlen]
            rows.append(dict(session=name, start=int(s), paw=float(np.mean(me)) if me else np.nan, whisk=float(sl.me_front_top.mean()),
                             pad=float(sl.me_pad.mean()), ctrl=float(sl.me_ctrl.mean()), artifact=int(sl.artifact.any())))
        cap.release()
        pd.DataFrame(rows).to_csv(os.path.join(CACHE, 'rest_windows_%d.csv' % worker), index=False)
        print('done', name, flush=True)


def rest_summary():
    d = pd.concat([pd.read_csv(f) for f in glob.glob(os.path.join(CACHE, 'rest_windows_*.csv'))])
    d = d.drop_duplicates(['session', 'start'])
    rows = []
    for name, g in d.groupby('session'):
        # cv2 cannot seek past a point in some long H.264 files: those windows are unreadable (paw = NaN), so say how far into the video the test reaches
        covered = float(g.start[np.isfinite(g.paw)].max() / g.start.max())
        g = g[(g.artifact == 0) & np.isfinite(g.paw)]
        still = (g.paw < g.ctrl + STILL_ABOVE_CTRL).values
        lw, lp = np.log(g.whisk.values), np.log(g['pad'].values)
        rows.append(dict(session=name, n_windows=len(g), video_covered=covered, fraction_still=float(still.mean()), r_all=corr(lw, lp),
                         r_moving=corr(lw[~still], lp[~still]), r_still=corr(lw[still], lp[still]),
                         whisk_still=float(g.whisk[still].median()) if still.sum() >= 5 else np.nan, whisk_moving=float(g.whisk[~still].median()),
                         pad_still=float(g['pad'][still].median()) if still.sum() >= 5 else np.nan, pad_moving=float(g['pad'][~still].median())))
    s = pd.DataFrame(rows).sort_values('session')
    s.round(3).to_csv(os.path.join(OUT, 'rest_test.csv'), index=False)
    print(s.round(2).to_string(index=False))

    cols = {'AnimalRB22': '#1F77B4', 'AnimalRB23': '#D62728', 'AnimalRB24': '#2CA02C'}
    fig, axs = plt.subplots(1, 2, figsize=(12, 5), sharey=True)
    for animal, c in cols.items():
        a = s[s.session.str.startswith(animal)]
        axs[0].scatter(a.fraction_still, a.r_all, c=c, s=36, label=animal.replace('Animal', ''))
        axs[1].scatter(a.fraction_still, a.r_moving, c=c, s=36)
    for ax_, title in zip(axs, ('all windows', 'moving windows only')):
        ax_.axhline(0, color='gray', lw=0.8)
        ax_.set_title(title)
        ax_.set_xlabel('fraction of windows with forepaws still (from video)')
        ax_.set_ylim(-1, 1)
    axs[0].set_ylabel('r (whisk box, pad box), 1 s windows')
    axs[0].legend(frameon=False)
    fig.suptitle('The two boxes agree when the recording has rest periods to contrast with movement')
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, 'rest_vs_agreement.png'), dpi=150)
    plt.close(fig)


# ------------------------------------------------------------------ motion maps of the two states
def maps(name, win=100, n_win=25):
    t = load_csv(name)
    s = {k: gaussian_filter1d(t['me_' + k].values.astype(float), 3) for k in ('front_top', 'pad')}
    art = t.artifact.values > 0
    n = len(t) // win
    a = np.array([[s['front_top'][i * win:(i + 1) * win].mean(), s['pad'][i * win:(i + 1) * win].mean(), art[i * win:(i + 1) * win].any()] for i in range(n)])
    ok = a[:, 2] == 0
    ok[:2] = ok[-2:] = False
    z = lambda v: (v - v[ok].mean()) / v[ok].std()
    score = z(a[:, 0]) - z(a[:, 1])
    order = np.where(ok)[0][np.argsort(score[ok])]
    states = {'whisk box HIGH, pad box LOW': order[-n_win:], 'whisk box LOW, pad box HIGH': order[:n_win]}

    video = video_of(name)
    key = fm.keyframes(video)
    ax, ay = int(t.anchor_x.median()), int(t.anchor_y.median())
    cap = open_video(video)
    w, h = int(cap.get(3)), int(cap.get(4))
    x0, y0, x1, y1 = max(ax + MAP_CROP[0], 0), max(ay + MAP_CROP[1], 0), min(ax + MAP_CROP[2], w), min(ay + MAP_CROP[3], h)
    res = {}
    for label, wins in states.items():
        me = np.zeros((y1 - y0, x1 - x0))
        mean = np.zeros_like(me)
        n_me = n_mean = 0
        example = None
        for w_ in sorted(wins):
            cap.set(cv2.CAP_PROP_POS_FRAMES, int(w_ * win))
            prev = None
            for i in range(win):
                good, frame = cap.read()
                if not good:
                    break
                g = cv2.cvtColor(frame[y0:y1, x0:x1], cv2.COLOR_BGR2GRAY)
                gb = cv2.GaussianBlur(g, (0, 0), 1).astype(np.float32)
                mean += g
                n_mean += 1
                fi = w_ * win + i
                if prev is not None and not (key[fi] or key[fi - 1]):
                    me += np.abs(gb - prev)
                    n_me += 1
                prev = gb
                if example is None and i == win // 2:
                    example = g.copy()
        res[label] = dict(me=me / n_me, mean=mean / n_mean, example=example)
    cap.release()

    def draw(ax_):
        for k, col in zip(('front_top', 'pad', 'fan_down', 'ctrl'), ('lime', 'orange', 'magenta', 'cyan')):
            b = fm.BOXES[k]
            ax_.add_patch(plt.Rectangle((ax + b[0] - x0, ay + b[1] - y0), b[2] - b[0], b[3] - b[1], fill=False, ec=col, lw=1))
        ax_.set_xlim(0, x1 - x0)
        ax_.set_ylim(y1 - y0, 0)
        ax_.set_xticks([])
        ax_.set_yticks([])

    fig, axs = plt.subplots(2, 3, figsize=(15, 8.6))
    vmax = np.percentile(np.stack([r['me'] for r in res.values()]), 99.3)
    gmax = np.percentile(next(iter(res.values()))['mean'], 99.5)
    for row, (label, r) in enumerate(res.items()):
        for c, (img, title) in enumerate(((r['example'], label + ': one frame'), (r['mean'], 'mean of %d x 2 s windows' % n_win), (r['me'], 'motion energy per pixel'))):
            if c < 2:
                axs[row, c].imshow(np.clip(img / gmax, 0, 1) ** 0.6, cmap='gray')
            else:
                axs[row, c].imshow(img, cmap='inferno', vmin=0, vmax=vmax)
            axs[row, c].set_title(title, fontsize=10)
            draw(axs[row, c])
    fig.suptitle('%s   green = whisk box, orange = pad box ("face motion"), magenta = jaw, cyan = background' % name, fontsize=12)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, 'maps_%s.png' % name), dpi=100)
    plt.close(fig)
    print('maps', name, flush=True)


# ------------------------------------------------------------------ whole-video scan
def scan(name):
    cache = os.path.join(CACHE, 'scan_%s.npz' % name)
    t = load_csv(name)
    ax, ay = int(t.anchor_x.median()), int(t.anchor_y.median())
    if not os.path.exists(cache):
        video = video_of(name)
        _, w_full, h_full = fm.video_frames(video)
        if w_full == 0:
            _, w_full, h_full = fm.video_frames(video)
        x0, y0, x1, y1 = max(ax - 360, 0), max(ay - 240, 0), min(ax + 530, w_full), min(ay + 495, h_full)
        w, h = x1 - x0, y1 - y0

        def sl(b):
            return (slice(max(ay + b[1] - y0, 0), min(ay + b[3] - y0, h)), slice(max(ax + b[0] - x0, 0), min(ax + b[2] - x0, w)))

        th = np.deg2rad(np.linspace(ARC_DEG[0], ARC_DEG[1], ARC_N))
        map_x = np.stack([ax + ARC_CENTRE[0] - (ARC_R + k) * np.cos(th) - x0 for k in range(-6, 7, 3)]).astype(np.float32)
        map_y = np.stack([ay + ARC_CENTRE[1] - (ARC_R + k) * np.sin(th) - y0 for k in range(-6, 7, 3)]).astype(np.float32)
        cmd = [fm.find_tool('ffmpeg'), '-v', 'error', '-i', video, '-vf', 'crop=%d:%d:%d:%d:exact=1,format=gray' % (w, h, x0, y0), '-f', 'rawvideo', 'pipe:1']
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, bufsize=w * h * 16)
        hann = cv2.createHanningWindow((sl(EYE)[1].stop - sl(EYE)[1].start, sl(EYE)[0].stop - sl(EYE)[0].start), cv2.CV_32F)
        eye, paw, arc, prev = [], [], [], None
        while True:
            buf = proc.stdout.read(w * h)
            if len(buf) < w * h:
                break
            raw = np.frombuffer(buf, np.uint8).reshape(h, w)
            g = cv2.GaussianBlur(raw, (0, 0), 1).astype(np.float32)
            if prev is None:
                eye.append(0.0)
                paw.append(0.0)
            else:
                (dx, dy), _ = cv2.phaseCorrelate(prev[sl(EYE)], g[sl(EYE)], hann)
                eye.append(np.hypot(dx, dy))
                paw.append(float(np.abs(g[sl(PAW)] - prev[sl(PAW)]).mean()))
            arc.append(cv2.remap(raw, map_x, map_y, cv2.INTER_LINEAR).mean(0).astype(np.uint8))
            prev = g
        proc.wait()
        key = np.resize(fm.keyframes(video), len(arc))
        np.savez_compressed(cache, arc=np.array(arc), eye=fm.drop_codec_frames(np.array(eye), key), paw=fm.drop_codec_frames(np.array(paw), key))

    d = np.load(cache)
    eye = d['eye'] if 'eye' in d else np.hypot(d['eye_dx'], d['eye_dy'])
    n = min(len(t), len(d['arc']))
    art = binary_dilation(t.artifact.values[:n] > 0, iterations=25)
    a = d['arc'][:n].astype(np.float32)
    shafts = (a - gaussian_filter1d(a, 6, axis=1))[:, 8:-8].std(1)          # contrast of thin bright lines crossing the arc
    raw = {'whisk box': t.me_front_top.values[:n], 'pad box ("face motion")': t.me_pad.values[:n], 'whisker shafts on the arc': shafts,
           'eye-region displacement': eye[:n], 'forepaw motion': d['paw'][:n]}
    g = {k: binned(v, art, FPS) for k, v in raw.items()}
    names = list(g)
    c = pd.DataFrame([[corr(g[i], g[j]) for j in names] for i in names], index=names, columns=names)
    r0 = corr(g['whisk box'], g['pad box ("face motion")'])
    r1 = partial(g['whisk box'], g['pad box ("face motion")'], g['eye-region displacement'])
    c.round(3).to_csv(os.path.join(OUT, 'scan_%s.csv' % name))
    print('\n== %s (1 s bins)\n%s\nr(whisk box, pad box) %.2f ; with eye-region displacement regressed out %.2f' % (name, c.round(2).to_string(), r0, r1))
    fig, axs = plt.subplots(len(names), 1, figsize=(16, 10), sharex=True)
    for ax_, k in zip(axs, names):
        ax_.plot(np.arange(len(g[k])), g[k], lw=0.6, color='k')
        ax_.set_title(k, fontsize=9, loc='left')
        ax_.set_ylim(*np.nanpercentile(g[k], [0.3, 99.3]))
    axs[-1].set_xlabel('time in video (s)')
    fig.suptitle('%s   r(whisk, pad) = %.2f, eye-region displacement removed %.2f' % (name, r0, r1))
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, 'scan_%s.png' % name), dpi=90)
    plt.close(fig)


if __name__ == '__main__':
    cmd_, args = (sys.argv[1] if len(sys.argv) > 1 else ''), sys.argv[2:]
    if cmd_ == 'survey':
        survey()
    elif cmd_ == 'rest':
        rest(*[int(v) for v in args])
    elif cmd_ == 'rest-summary':
        rest_summary()
    elif cmd_ in ('maps', 'scan') and args:
        for nm in args:
            (maps if cmd_ == 'maps' else scan)(nm)
    else:
        print(__doc__)
