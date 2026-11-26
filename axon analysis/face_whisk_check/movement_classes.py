"""Split the face video into quiet / twitch / active whisking / chewing-grooming-pawing  (rules after Collins et al. 2023, eLife 12:e81826).   Read-only on the data.

    python movement_classes.py jaw <session> ...        track jaw and eye position over the whole video (ffmpeg pass, ~10-20 min each; cached)
    python movement_classes.py calibrate                jaw-rhythm level from the lick sensor (CAL_SESSION; needs its jaw track)
    python movement_classes.py classify [<session> ...] events, counts and one figure per recording (default: every recording with a whisker csv)
Run in the dlc-tf environment (cv2, pandas, scipy, ffmpeg).

Rules (50 frames/s)
  moving        whisker-pad motion energy (me_pad, 60 ms smoothing) above 20 % of its range (1st - 99th percentile, artifact frames left out)
  other         chewing / grooming / pawing: paw at face (artifact flag of face_motion.py), or rhythmic jaw movement (4 - 9 Hz power of the tracked jaw height
                relative to the eye, above the calibrated level), or a lick on the sensor.  Gaps < 0.5 s are closed.  Overrides everything below.
  twitch        a run of 'moving' shorter than 0.5 s          } onset needs 1 s of stillness (not moving, no 'other') BEFORE it  (the paper also requires it after;
  whisking      a run of 'moving' longer than 1 s             } our mice rarely stop), and no 'other' during its first 3 s.  0.5 - 1 s stays unclassified.
  quiet         not moving and no 'other'
Output: ../plots/face_whisk_check/classes/   (events_<session>.csv, <session>.png, counts.csv, jaw_threshold.json); jaw tracks in 2P_cache/face_whisk_check.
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
import scipy.io as sio
from scipy.ndimage import gaussian_filter1d, uniform_filter1d
from scipy.signal import butter, filtfilt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'DLC', 'face_model'))
import face_motion as fm  # noqa: E402
from nose_track_test import PATCH, SEARCH, peak  # noqa: E402

ROOT = r'Z:\Group Members\Rima\preCamera'
CACHE = r'C:\Users\rbondarenko\2P_cache\face_whisk_check'
OUT = os.path.join(HERE, '..', 'plots', 'face_whisk_check', 'classes')
THRESHOLD_FILE = os.path.join(OUT, 'jaw_threshold.json')
XS_DIRS = [r'C:\Users\rbondarenko\2P_cache\%s' % d for d in ('xs_rb24', 'xs_lick', 'xs')]
TASK_DIRS = [r'C:\Users\rbondarenko\2P_cache\%s' % d for d in ('xs_v2', 'xs_rb24_task', 'xs_lick', 'xs')]
CAL_SESSION = 'AnimalRB24_261105_1423'
FPS = 50
MOVING_FRACTION = 0.2                 # of the 1st - 99th percentile range (the paper: 20 % of the normalised pad signal)
TWITCH_MAX_S, BOUT_MIN_S = 0.5, 1.0
STILL_BEFORE_S = 1.0
CLEAN_AFTER_S = 3.0                   # no 'other' this long after an onset (or to the end of the run)
OTHER_GAP_S = 0.5
LICK_PAD_S = 0.25
RHYTHM_HZ = (4.0, 9.0)
CAL_PERCENTILE = 95                   # level = this percentile of the jaw rhythm in moving, lick-free frames of CAL_SESSION
CLASSES = ('quiet', 'twitch', 'whisking', 'other')
COLOURS = {'quiet': '#9CA3AF', 'twitch': '#2563EB', 'whisking': '#16A34A', 'other': '#DC2626'}


def runs(mask):
    d = np.diff(np.r_[False, mask, False].astype(int))
    return list(zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1)))


def folder(name):
    d = os.path.join(ROOT, name.split('_')[0], name)
    return d if os.path.isdir(d) else os.path.join(os.path.dirname(ROOT), 'Camera', name)       # a few recordings (e.g. RB24_261021_1630) live there


def load_csv(name):
    return pd.read_csv(os.path.join(folder(name), 'whisker_results', name + '_whisker.csv'),
                       usecols=['me_pad', 'artifact', 'anchor_x', 'anchor_y'])


# ------------------------------------------------------------------ jaw and eye tracking
def track_jaw(name, block=3000):
    """position of the jaw and eye patches for every video frame (template = median of the block; blocks are joined by their offset on the shared first frame)"""
    out = os.path.join(CACHE, 'jaw_%s.npz' % name)
    if os.path.exists(out):
        print(name, 'jaw track exists', flush=True)
        return
    os.makedirs(CACHE, exist_ok=True)
    video = glob.glob(os.path.join(folder(name), '*.mp4'))[0]
    t = load_csv(name)
    ax, ay = int(t.anchor_x.median()), int(t.anchor_y.median())
    _, width, height = fm.video_frames(video)
    if width == 0:                                          # first open over the network can time out
        _, width, height = fm.video_frames(video)
    boxes = {k: PATCH[k] for k in ('jaw', 'eye')}
    x0 = max(ax + min(b[0] for b in boxes.values()) - SEARCH, 0)
    y0 = max(ay + min(b[1] for b in boxes.values()) - SEARCH, 0)
    x1 = min(ax + max(b[2] for b in boxes.values()) + SEARCH, width)
    y1 = min(ay + max(b[3] for b in boxes.values()) + SEARCH, height)
    w, h = x1 - x0, y1 - y0
    slices = {}
    for k, b in boxes.items():
        sl = (slice(ay + b[1] - y0, ay + b[3] - y0), slice(ax + b[0] - x0, ax + b[2] - x0))
        big = (slice(sl[0].start - SEARCH, sl[0].stop + SEARCH), slice(sl[1].start - SEARCH, sl[1].stop + SEARCH))
        slices[k] = (sl, big)
    proc = subprocess.Popen([fm.find_tool('ffmpeg'), '-v', 'error', '-i', video, '-vf', 'crop=%d:%d:%d:%d:exact=1,format=gray' % (w, h, x0, y0),
                             '-f', 'rawvideo', 'pipe:1'], stdout=subprocess.PIPE, bufsize=w * h * 64)
    pos = {k: [] for k in boxes}
    edge = {k: [] for k in boxes}
    previous = {}
    offset = {k: np.zeros(2) for k in boxes}
    while True:
        frames = []
        while len(frames) < block:
            buf = proc.stdout.read(w * h)
            if len(buf) < w * h:
                break
            frames.append(cv2.GaussianBlur(np.frombuffer(buf, np.uint8).reshape(h, w), (0, 0), 1.0).astype(np.float32))
        if not frames:
            break
        sample = np.stack(frames[::max(len(frames) // 200, 1)])
        for k, (sl, big) in slices.items():
            template = np.median(sample[:, sl[0], sl[1]], 0).astype(np.float32)
            match = lambda f, tm: np.array(peak(cv2.matchTemplate(f[big], tm, cv2.TM_CCOEFF_NORMED))) - SEARCH
            raw = np.array([match(f, template) for f in frames])
            if k in previous:                               # same frame against both templates -> the jump between the templates
                offset[k] = offset[k] + match(frames[0], previous[k]) - raw[0]
            previous[k] = template
            pos[k].append(raw + offset[k])
            edge[k].append((np.abs(raw) >= SEARCH - 0.01).any(1))
        print(name, 'tracked', sum(len(p) for p in pos['jaw']), flush=True)
        if len(frames) < block:
            break
    proc.wait()
    np.savez_compressed(out, **{k: np.concatenate(v) for k, v in pos.items()}, **{k + '_edge': np.concatenate(v) for k, v in edge.items()}, anchor=[ax, ay])
    print(name, 'jaw track saved', flush=True)


def jaw_rhythm(name, n):
    """4 - 9 Hz power (px^2, 1 s window) of the jaw height relative to the eye; None when the recording has not been tracked"""
    f = os.path.join(CACHE, 'jaw_%s.npz' % name)
    if not os.path.exists(f):
        return None
    d = np.load(f)
    y = d['jaw'][:, 1] - d['eye'][:, 1]
    bad = d['jaw_edge'] | d['eye_edge']
    y = np.where(bad, np.nan, y)
    y = pd.Series(y).interpolate(limit_direction='both').values
    b, a = butter(3, [RHYTHM_HZ[0] / (FPS / 2), RHYTHM_HZ[1] / (FPS / 2)], 'bandpass')
    p = uniform_filter1d(filtfilt(b, a, y) ** 2, FPS)
    out = np.zeros(n)
    out[:min(n, len(p))] = p[:n]
    return out


# ------------------------------------------------------------------ lick sensor
def lick_frames(name, n):
    """video frame of every sensor lick, or None (no export for this recording)"""
    task = next((os.path.join(d, name + '_task.mat') for d in TASK_DIRS if os.path.exists(os.path.join(d, name + '_task.mat'))), None)
    xs = next((os.path.join(d, name + '_xs.mat') for d in XS_DIRS if os.path.exists(os.path.join(d, name + '_xs.mat'))), None)
    if task is None or xs is None:
        return None
    licks = np.atleast_1d(sio.loadmat(task, squeeze_me=True, variable_names=['lick_t']).get('lick_t', [])).astype(float)
    X = sio.loadmat(xs, squeeze_me=True, variable_names=['tcam', 'FacePadME'])
    tcam, pad = np.asarray(X['tcam'], float), np.asarray(X['FacePadME'], float)
    csv_pad = load_csv(name).me_pad.values
    offset = next((k for k in range(0, 5) if np.allclose(pad[:50], csv_pad[k:k + 50], atol=2e-3)), None)
    if offset is None:                                      # the export does not line up with the video: do not guess
        print(name, 'WARNING: export frames do not match the whisker csv; licks not used', flush=True)
        return None
    licks = licks[(licks >= tcam[0]) & (licks <= tcam[-1])]
    f = np.searchsorted(tcam, licks) + offset
    return f[f < n]


# ------------------------------------------------------------------ classes
def signals(name):
    t = load_csv(name)
    n = len(t)
    art = t.artifact.values > 0
    pad = gaussian_filter1d(t.me_pad.values.astype(float), fm.SMOOTH_SIGMA_FRAMES)
    lo, hi = np.percentile(pad[~art], [1, 99])
    moving = (pad - lo) / (hi - lo) > MOVING_FRACTION
    licks = lick_frames(name, n)
    lick = np.zeros(n, bool)
    if licks is not None:
        k = int(LICK_PAD_S * FPS)
        for f in licks:
            lick[max(f - k, 0):f + k + 1] = True
    power = jaw_rhythm(name, n)
    level = json.load(open(THRESHOLD_FILE))['level_px2'] if os.path.exists(THRESHOLD_FILE) else None
    rhythm = power > level if power is not None and level is not None else np.zeros(n, bool)
    other = art | lick | rhythm
    for a, b in runs(~other):
        if a > 0 and b < n and b - a < OTHER_GAP_S * FPS:
            other[a:b] = True
    return dict(n=n, pad=pad, pad_level=lo + MOVING_FRACTION * (hi - lo), moving=moving, art=art, lick=lick, rhythm=rhythm, other=other, power=power,
                level=level, has_licks=licks is not None, has_jaw=power is not None and level is not None)


def events(s):
    """list of dict(cls, start, stop, from_rest) in frames"""
    still = ~s['moving'] & ~s['other']
    before = int(STILL_BEFORE_S * FPS)
    rested = lambda a: a >= before and bool(still[a - before:a].all())
    out = []
    for a, b in runs(s['moving']):
        dur = (b - a) / FPS
        cls = 'twitch' if dur < TWITCH_MAX_S else 'whisking' if dur > BOUT_MIN_S else None
        if cls and rested(a) and not s['other'][a:min(b, a + int(CLEAN_AFTER_S * FPS))].any():
            out.append(dict(cls=cls, start=a, stop=b, from_rest=True))
    for a, b in runs(s['other']):
        out.append(dict(cls='other', start=a, stop=b, from_rest=rested(a)))
    for a, b in runs(still):
        if b - a >= int(2.5 * FPS):
            out.append(dict(cls='quiet', start=a, stop=b, from_rest=True))
    return sorted(out, key=lambda e: e['start'])


def other_source(s, e):
    sl = slice(e['start'], e['stop'])
    return '+'.join(k for k, v in (('lick', s['lick']), ('jaw', s['rhythm']), ('paw', s['art'])) if v[sl].any())


def figure(name, s, ev, path):
    """whole recording as a class strip, then a 60 s stretch with the pad trace coloured by class"""
    n = s['n']
    cls = np.zeros(n, int)                                  # 0 quiet, 1 unclassified moving, 2 twitch, 3 whisking, 4 other
    cls[s['moving']] = 1
    for e in ev:
        if e['cls'] in ('twitch', 'whisking'):
            cls[e['start']:e['stop']] = 2 if e['cls'] == 'twitch' else 3
    cls[s['other']] = 4
    colours = [COLOURS['quiet'], '#D1D5DB', COLOURS['twitch'], COLOURS['whisking'], COLOURS['other']]
    labels = ['quiet', 'moving, no clean onset', 'twitch', 'active whisking', 'chewing / grooming / pawing']
    fig, axs = plt.subplots(3, 1, figsize=(18, 8), gridspec_kw=dict(height_ratios=[0.7, 2.2, 2.2]))
    from matplotlib.colors import ListedColormap
    axs[0].imshow(cls[None, :], aspect='auto', cmap=ListedColormap(colours), vmin=-0.5, vmax=4.5, extent=(0, n / FPS / 60, 0, 1), interpolation='nearest')
    axs[0].set_yticks([])
    axs[0].set_xlabel('minutes')
    axs[0].set_title('%s   (lick sensor: %s, jaw rhythm: %s)' % (name, 'yes' if s['has_licks'] else 'no', 'yes' if s['has_jaw'] else 'not tracked'))
    onsets = [e for e in ev if e['cls'] in ('twitch', 'whisking')]
    # the 60 s with the most clean onsets
    starts = np.arange(0, max(n - 3000, 1), 750)
    best = int(starts[np.argmax([sum(a <= e['start'] < a + 3000 for e in onsets) for a in starts])])
    t = np.arange(n) / FPS
    for ax, a in ((axs[1], best), (axs[2], int(n * 0.5))):
        sl = slice(a, a + 3000)
        for k in range(5):
            y = np.where(cls[sl] == k, s['pad'][sl], np.nan)
            ax.plot(t[sl], y, color=colours[k], lw=1.3, label=labels[k])
        ax.axhline(s['pad_level'], color='black', lw=0.7, ls='--')
        for e in onsets:
            if a <= e['start'] < a + 3000:
                ax.axvline(t[e['start']], color=COLOURS[e['cls']], lw=0.8, alpha=0.6)
        ax.set_ylabel('pad motion')
        ax.set_xlim(t[a], t[a] + 60)
    axs[1].legend(loc='upper right', ncol=5, fontsize=9)
    axs[2].set_xlabel('seconds (dashed = level for "moving", vertical lines = clean onsets)')
    fig.tight_layout()
    fig.savefig(path, dpi=90)
    plt.close(fig)


def classify(names):
    os.makedirs(OUT, exist_ok=True)
    if not names:
        names = [os.path.basename(f)[:-len('_whisker.csv')] for f in sorted(glob.glob(os.path.join(ROOT, 'AnimalRB2[234]', '*', 'whisker_results', '*_whisker.csv')))]
    counts_file = os.path.join(OUT, 'counts.csv')
    old = pd.read_csv(counts_file) if os.path.exists(counts_file) else pd.DataFrame(columns=['session'])
    rows = []
    for name in names:
        s = signals(name)
        ev = events(s)
        tab = pd.DataFrame([dict(cls=e['cls'], start_frame=e['start'], stop_frame=e['stop'], start_s_video=round(e['start'] / FPS, 2),
                                 duration_s=round((e['stop'] - e['start']) / FPS, 2), from_rest=int(e['from_rest']),
                                 source=other_source(s, e) if e['cls'] == 'other' else '') for e in ev])
        tab.to_csv(os.path.join(OUT, 'events_%s.csv' % name), index=False)
        figure(name, s, ev, os.path.join(OUT, name + '.png'))
        count = lambda c, rest=False: sum(e['cls'] == c and (e['from_rest'] or not rest) for e in ev)
        rows.append(dict(session=name, minutes=round(s['n'] / FPS / 60, 1), lick_sensor=int(s['has_licks']), jaw_tracked=int(s['has_jaw']),
                         percent_moving=round(100 * s['moving'].mean()), percent_other=round(100 * s['other'].mean(), 1),
                         percent_quiet=round(100 * (~s['moving'] & ~s['other']).mean(), 1), twitch_onsets=count('twitch'), whisking_onsets=count('whisking'),
                         other_onsets=count('other'), other_onsets_from_rest=count('other', True), quiet_periods=count('quiet')))
        print('%-24s twitch %3d  whisking %3d  other %4d (%d from rest)  quiet %3d | moving %d%%, other %.1f%%%s' % (
            name, rows[-1]['twitch_onsets'], rows[-1]['whisking_onsets'], rows[-1]['other_onsets'], rows[-1]['other_onsets_from_rest'], rows[-1]['quiet_periods'],
            rows[-1]['percent_moving'], rows[-1]['percent_other'], '' if s['has_jaw'] else '  (no jaw track: chewing not detected)'), flush=True)
    new = pd.DataFrame(rows)
    pd.concat([old[~old.session.isin(new.session)], new]).sort_values('session').to_csv(counts_file, index=False)


def calibrate():
    """jaw-rhythm level: rarely exceeded during lick-free movement; report how much of sensor-confirmed licking it catches"""
    os.makedirs(OUT, exist_ok=True)
    t = load_csv(CAL_SESSION)
    n = len(t)
    art = t.artifact.values > 0
    pad = gaussian_filter1d(t.me_pad.values.astype(float), fm.SMOOTH_SIGMA_FRAMES)
    lo, hi = np.percentile(pad[~art], [1, 99])
    moving = (pad - lo) / (hi - lo) > MOVING_FRACTION
    power = jaw_rhythm(CAL_SESSION, n)
    licks = lick_frames(CAL_SESSION, n)
    assert power is not None and licks is not None, 'need the jaw track and the lick export of ' + CAL_SESSION
    rate = np.zeros(n)
    np.add.at(rate, licks, 1)
    near = uniform_filter1d(rate, FPS) * FPS                # licks within a 1 s window
    free = (uniform_filter1d(rate, 2 * FPS) == 0) | (uniform_filter1d(rate, 2 * FPS) < 1e-12)
    bout = (near >= 4) & ~art
    clean = free & moving & ~art
    level = float(np.percentile(power[clean], CAL_PERCENTILE))
    res = dict(session=CAL_SESSION, level_px2=level, percentile=CAL_PERCENTILE, lick_bout_frames_above=float((power[bout] > level).mean()),
               lick_free_moving_frames_above=float((power[clean] > level).mean()), median_power_lick_bout=float(np.median(power[bout])),
               median_power_lick_free=float(np.median(power[clean])), n_licks=int(len(licks)))
    json.dump(res, open(THRESHOLD_FILE, 'w'), indent=2)
    print(json.dumps(res, indent=2))


if __name__ == '__main__':
    cmd, args = (sys.argv[1] if len(sys.argv) > 1 else ''), sys.argv[2:]
    if cmd == 'jaw' and args:
        for nm in args:
            track_jaw(nm)
    elif cmd == 'calibrate':
        calibrate()
    elif cmd == 'classify':
        classify(args)
    else:
        print(__doc__)
