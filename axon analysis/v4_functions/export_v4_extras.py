"""Signals of the V4 MATLAB scripts that cannot be computed from the aggregated file, written to <out>/<session>_extras.mat.

    python export_v4_extras.py [session ...]        (default: every recording marked pool = yes in Recordings_DB/notes.csv)
Run with miniforge3\\envs\\suite2p_venv\\python.exe (numpy + scipy only).  Read-only on the data.

jaw_power   4-9 Hz power of the tracked jaw height relative to the eye, one value per VIDEO frame (face_whisk_check/movement_classes.jaw_rhythm).
            Needs the jaw track:  python face_whisk_check/movement_classes.py jaw <session>   (dlc-tf environment, ~10-20 min per video)
jaw_level   the calibrated level of that power above which the jaw moves rhythmically (plots/face_whisk_check/classes/jaw_threshold.json)
body        body-video motion energy per camera sample (rows) in the regions body_names (lc_in_sc/lc_body_motion.py), used by the saccade matching
"""
import csv
import json
import os
import sys

import numpy as np
import scipy.io as sio
from scipy.ndimage import uniform_filter1d
from scipy.signal import butter, filtfilt

HERE = os.path.dirname(os.path.abspath(__file__))
AX = os.path.dirname(HERE)
CACHE = r'C:\Users\rbondarenko\2P_cache'
OUT = os.path.join(CACHE, 'v4_extras')
ROOT = r'Z:\Group Members\Rima\preCamera'
DB = r'Z:\Group Members\Rima\Recordings_DB'
FPS = 50
RHYTHM_HZ = (4.0, 9.0)


def pool_yes():
    with open(os.path.join(DB, 'notes.csv'), encoding='utf-8-sig', newline='') as f:
        return sorted(r['session'] for r in csv.DictReader(f) if r['pool'].strip().lower() == 'yes')


def video_frames(name):
    """number of video frames = rows of the whisker csv"""
    d = os.path.join(ROOT, name.split('_')[0], name)
    if not os.path.isdir(d):
        d = os.path.join(os.path.dirname(ROOT), 'Camera', name)
    with open(os.path.join(d, 'whisker_results', name + '_whisker.csv'), newline='') as f:
        return sum(1 for _ in f) - 1


def jaw_rhythm(npz, n):
    d = np.load(npz)
    y = d['jaw'][:, 1] - d['eye'][:, 1]
    y = np.where(d['jaw_edge'] | d['eye_edge'], np.nan, y)
    ok = np.isfinite(y)
    y = np.interp(np.arange(len(y)), np.flatnonzero(ok), y[ok])
    b, a = butter(3, [RHYTHM_HZ[0] / (FPS / 2), RHYTHM_HZ[1] / (FPS / 2)], 'bandpass')
    p = uniform_filter1d(filtfilt(b, a, y) ** 2, FPS)
    out = np.zeros(n)
    out[:min(n, len(p))] = p[:n]
    return out


def export(name):
    out = dict(session=name)
    notes = []
    jaw = os.path.join(CACHE, 'face_whisk_check', 'jaw_%s.npz' % name)
    level_file = os.path.join(AX, 'plots', 'face_whisk_check', 'classes', 'jaw_threshold.json')
    if os.path.exists(jaw):
        out['jaw_power'] = jaw_rhythm(jaw, video_frames(name))
        out['jaw_level'] = float(json.load(open(level_file))['level_px2'])
        notes.append('jaw %d frames' % len(out['jaw_power']))
    else:
        out['jaw_power'] = np.zeros(0)
        out['jaw_level'] = np.nan
        notes.append('NO JAW TRACK (movement_classes.py jaw %s)' % name)
    body = os.path.join(CACHE, 'body_motion', name + '.npz')
    if os.path.exists(body):
        z = np.load(body)
        out['body'] = z['region'].astype(float)
        out['body_names'] = np.array([str(s) for s in z['names']], dtype=object)
        out['body_check_lag'] = int(z['check_lag'])
        out['body_check_r'] = float(z['check_r'])
        notes.append('body %d samples (alignment r %.2f, lag %d)' % (len(out['body']), out['body_check_r'], out['body_check_lag']))
    else:
        out['body'] = np.zeros((0, 0))
        out['body_names'] = np.array([], dtype=object)
        out['body_check_lag'] = 999
        out['body_check_r'] = np.nan
        notes.append('NO BODY MOTION (lc_in_sc/lc_body_motion.py %s)' % name)
    os.makedirs(OUT, exist_ok=True)
    sio.savemat(os.path.join(OUT, name + '_extras.mat'), out, do_compression=True)
    print('%-24s %s' % (name, ' | '.join(notes)), flush=True)


if __name__ == '__main__':
    for s in (sys.argv[1:] or pool_yes()):
        try:
            export(s)
        except Exception as e:  # keep going: one recording without a video must not stop the rest
            print('%-24s FAILED %s: %s' % (s, type(e).__name__, e), flush=True)
