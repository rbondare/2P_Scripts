"""Running and face movement per camera frame, and which recordings enter within.py  (axon analysis/state_by_field)

    miniforge3\\python.exe -B running.py        how well the video rule agrees with the ball, recording by recording
RUNNING = forepaw-strip motion (paw_motion.py), smoothed 0.5 s, above 2.89 gray levels; runs and gaps shorter than 1 s are removed.  The threshold is the one
stage_a.py fitted against the ball of 11-04 / 11-05, fixed here for every RB24 recording.  RB22 and RB23 have their own threshold, set by calibrate_mice.py
from their own ball logs.  No axon data are used anywhere in this file.
"""
import os, json, pickle
import numpy as np
from scipy import ndimage as ndi
import sbf
import sets as SS
import brightness_qc as bq
import paw_motion

PAW_THR = 2.89          # gray levels
MIN_BOUT = 1.0          # s
BALL_RUN = 30.0         # mm/s, for the comparison with the ball only
THR_FILE = os.path.join(sbf.CACHE, 'paw_thresholds.json')          # RB22, RB23 (calibrate_mice.py)
OVERRIDE = {}                                                       # mouse -> threshold, for sensitivity checks only
MIN_AGREE = 0.80        # where the ball is usable, the video rule must agree with it in this share of frames
LOST = {'AnimalRB24_261112_1408': '11 % of the camera frames were lost, behaviour cannot be timed'}


def mouse(name): return name.split('_')[0].replace('Animal', '')


def threshold(name):
    if mouse(name) in OVERRIDE: return OVERRIDE[mouse(name)]
    if mouse(name) == 'RB24': return PAW_THR
    return float(json.load(open(THR_FILE))[mouse(name)])


def recordings(animal='RB24'):
    """single-plane recordings of one mouse with a body video measurement, behaviour export and suite2p output"""
    out = []
    for s, row in sorted(SS.sessions_table().items(), key=lambda kv: kv[0].split('_')[-2:]):
        if not s.startswith('Animal' + animal + '_') or str(row.get('n_planes', '')).split('.')[0] != '1': continue
        if not os.path.isfile(paw_motion.cache_path(s)) or s not in SS.qc_table(): continue
        try: sbf.xs_vars(s, ['tcam'])
        except StopIteration: continue
        if not os.path.isfile(os.path.join(bq.s2p_dir(s), 'F.npy')): continue
        out.append(s)
    return out


def pool(name):
    """the user's tick 'include in analysis' (Recordings_DB/notes.csv)"""
    return (SS._table(os.path.join(SS.DB, 'notes.csv')).get(name, {}).get('pool') or '').strip().lower()


def excluded(name, B):
    """why a recording cannot be used, from behaviour alone ('' = usable)"""
    if name in LOST: return LOST[name]
    if mouse(name) != 'RB24':                                                       # the older pipeline's ball cache is mostly empty for these: use the raw log
        import ball_check as BC
        fps = 1.0 / np.median(np.diff(B['tc'])); t0 = float(np.atleast_1d(sbf.xs_vars(name, ['tca'])['tca'])[0])
        sp, cov = BC.ball_speed(name, B['tc'], t0, fps)
        if sp is not None and cov.sum() >= 600 * fps:
            a = float(np.mean(B['run'][cov] == clean(sp > BALL_RUN, fps)[cov]))
            if a < MIN_AGREE: return 'video and ball agree in only %.0f %% of frames' % (100 * a)
        return ''
    if B['ball_run'] is not None:
        a = float(np.mean(B['run'] == B['ball_run']))
        if a < MIN_AGREE: return 'video and ball agree in only %.0f %% of frames' % (100 * a)
    return ''


def clean(x, fps):
    """remove gaps and then runs shorter than MIN_BOUT"""
    n = int(round(MIN_BOUT * fps))
    for value in (False, True):
        lab, k = ndi.label(x == value)
        if k:
            size = np.bincount(lab.ravel()); small = (size < n); small[0] = False
            x = np.where(small[lab], not value, x)
    return x.astype(bool)


def behaviour(name, t0):
    """per camera frame, clock from the first imaging frame: tc, moving (face), run (video), ball_run (or None); stim = flash / loom / bar onsets"""
    B = sbf.behaviour(name, 1, t0); tc = B['tc']; fps = 1.0 / np.median(np.diff(tc))
    v = np.load(paw_motion.cache_path(name)).astype(float); n = min(len(v), len(tc))
    assert abs(len(v) - len(tc)) <= 5, '%s: %d video frames, %d camera times' % (name, len(v), len(tc))
    paw = np.full(len(tc), np.nan); paw[:n] = v[:n]; paw = np.where(np.isfinite(paw), paw, np.nanmedian(paw))
    paw = ndi.gaussian_filter1d(paw, 0.5 * fps)
    X = sbf.xs_vars(name, ['on_t', 'on_key'])
    on = np.atleast_1d(np.asarray(X.get('on_t', []), float)) - t0; key = [str(k).strip() for k in np.atleast_1d(X.get('on_key', []))]
    stim = np.array([t for t, k in zip(on, key) if k in sbf.FLASH_LIKE])
    return dict(tc=tc, moving=np.asarray(B['moving'], bool), paw=paw, run=clean(paw > threshold(name), fps), ball_run=ball(name, tc, t0, fps), stim=stim)


def ball(name, tc, t0, fps):
    """running from the ball where the older pipeline accepts its log (cache of rb24_recordings), on the camera clock"""
    p = os.path.join(sbf.AX, 'plots', 'rb24_recordings', 'cache', name + '.pkl')
    if not os.path.isfile(p): return None
    R = pickle.load(open(p, 'rb'))
    if not R.get('loco_ok'): return None
    tg = R['t'] + R['t_abs0'] - t0; sp = np.expm1(np.asarray(R['beh']['loco_raw'], float))
    ok = np.isfinite(sp)
    return clean(np.interp(tc, tg[ok], sp[ok]) > BALL_RUN, fps)


if __name__ == '__main__':
    print('video rule against the ball (frame by frame)')
    for s in recordings():
        t0 = float(np.atleast_1d(sbf.xs_vars(s, ['tca'])['tca'])[0]); B = behaviour(s, t0)
        line = '  %s  pool %-3s  running %3.0f %%  face moving %3.0f %%' % (sbf.label(s), pool(s) or '-', 100 * B['run'].mean(), 100 * B['moving'].mean())
        if B['ball_run'] is not None:
            a, b = B['run'], B['ball_run']
            line += '  | ball: running %3.0f %%, agreement %.2f (video sees %.2f of ball running, %.2f of ball rest)' % (100 * b.mean(), np.mean(a == b), np.mean(a[b]), np.mean(~a[~b]))
        print(line, flush=True)
