"""Do the axons differ between recordings of ONE field because of the animal's state?  (axon analysis/state_by_field)

Shared definitions: the groups of same-field recordings, the loaders, the activity measure and its self-test.
    miniforge3\\python.exe -B sbf.py                self-test of the measure on made-up traces
    miniforge3\\python.exe -B prepare.py            axon matching, overlay check, plane drift
    miniforge3\\python.exe -B stage_a.py            checks of the measure, then figure and tables

ACTIVITY   fluctuation SHARED between different fibres, % of brightness (the recipe of brightness_qc/qc_all.py slow_rise_pct, here per 20 s window)
  trace    x = (F - 0.5 Fneu - its running median over +-150 s) / (running median of F - dark), per ROI, Gaussian SD 0.5 s; mean over the ROIs of a fibre
  window   covariance between fibres inside a 20 s window (window mean removed); only pairs of DIFFERENT fibres, so independent photon noise adds nothing
  group    mean covariance over the windows of a category, then the signed square root
STATE      share of a window's camera frames in which the face moves (state_trends/quiet_cut.py)
           all moving >= 95 %, mostly moving 70-95 %, often still < 70 %

READING RULE (written before any result was computed)
  yardstick = 11-05 15:20 / 11-05 14:23 (same day, same task, similar time still).  A recording DIFFERS from the reference in a category when the 95 %
  interval of its ratio excludes 1 AND the ratio is further from 1 than the yardstick's ratio in that category.
LIMITS OF THE CHECKS (written before they were run)
  darkening: half the photons with the matching extra noise must change the activity by less than 10 %.
  control spots (not axons): their shared fluctuation must be at most one third of the axons'.
Z: is only read.
"""
import os, sys, math
import numpy as np
from scipy import ndimage as ndi
from scipy import io as sio

HERE = os.path.dirname(os.path.abspath(__file__)); AX = os.path.dirname(HERE)
for _p in ('same_field_days', 'brightness_qc', 'fov_matching', 'cross_session', 'rb24_recordings', 'state_trends'):
    if os.path.join(AX, _p) not in sys.path: sys.path.insert(0, os.path.join(AX, _p))
import sets as SS                      # same_field_days: recording settings from the database
import brightness_qc as bq
import quiet_cut as qc

OUT = os.path.join(AX, 'plots', 'state_by_field')
CACHE = r'C:\Users\rbondarenko\2P_cache\state_by_field'
for _d in (OUT, CACHE): os.makedirs(_d, exist_ok=True)

WIN_S, SMOOTH_S, BASE_S = 20.0, 0.5, 150.0
BLOCK_S, N_BOOT, MIN_WIN = 120.0, 2000, 8
CATS = [('all', 'whole\nrecording', None, None), ('moving', 'all moving\n(>= 95 %)', 0.95, 1.01), ('mostly', 'mostly moving\n(70-95 %)', 0.70, 0.95), ('still', 'often still\n(< 70 % moving)', -0.01, 0.70)]
SIM_MIN, DROP_MAX = 0.85, 0.25          # 5-min windows left out: structure similarity to the first window below SIM_MIN, or brightness down by > DROP_MAX in 5 min
DARK_TOL, SPOT_MAX = 0.10, 1.0 / 3.0

A = 'AnimalRB24_'
GROUPS = {
    'A': dict(title='RB24 11-05 / 11-06', key='sbf_A', ref=A + '261105_1423', yard=A + '261105_1520',
              members=[A + '261105_1423', A + '261105_1520', A + '261105_1549', A + '261106_1317'],
              border={A + '261104_1540': 'borderline: drifts out of plane', A + '261106_1529': 'borderline: image r 0.83'}, expect=(37, 10)),
    'B': dict(title='RB24 10-27', key='sbf_B', ref=A + '261027_1456', yard=None, members=[A + '261027_1456', A + '261027_1534'], border={}, expect=(8, 8)),
}
TASK = {'261104_1540': 'lick task', '261105_1423': 'lick task', '261105_1520': 'lick task', '261105_1549': 'visual stimuli, no spout',
        '261106_1317': 'lick task', '261106_1529': 'passive square, no spout', '261027_1456': 'passive square, no spout', '261027_1534': 'visual stimuli, no spout'}
FLASH_LIKE = ('flash', 'loom_expand', 'loom_recede', 'bar')


def short(name): return name.replace(A, '')
def label(name): return SS.label(name)


def register(gkey):
    """hand a group to same_field_days/match.py, with its output redirected into this study"""
    G = GROUPS[gkey]
    SS.SETS[G['key']] = dict(title=G['title'], animal='RB24', ref=G['ref'], sessions=list(G['members']), extra=list(G['border']))
    SS.OUT = os.path.join(OUT, 'match'); os.makedirs(SS.OUT, exist_ok=True)
    return G['key']


# ------------------------------------------------------------------------------------------------ measure
def trace(f, fn, fs, dark):
    """one ROI: fluctuation in % of the local brightness, smoothed"""
    f, fn = np.asarray(f, float), np.asarray(fn, float)
    fc = f - bq.NEUROPIL * fn
    bright = np.maximum(bq.running_pct(f, fs, BASE_S, 50) - dark, 1.0)
    return ndi.gaussian_filter1d(100.0 * (fc - bq.running_pct(fc, fs, BASE_S, 50)) / bright, SMOOTH_S * fs)


def window_cov(X, t, fs, win_s=WIN_S):
    """X = fibres x frames (a row of NaN = fibre not in this recording), t = frame times from 0.  -> windows x fibres x fibres (NaN where a window is incomplete)"""
    nwin = int(t[-1] // win_s); nf = len(X); C = np.full((nwin, nf, nf), np.nan)
    present = np.isfinite(X).all(1); idx = np.flatnonzero(present)
    edge = np.searchsorted(t, win_s * np.arange(nwin + 1))
    for w in range(nwin):
        i0, i1 = edge[w], edge[w + 1]
        if i1 - i0 < 0.9 * win_s * fs: continue
        s = X[idx, i0:i1]; s = s - s.mean(1, keepdims=True)
        C[w][np.ix_(idx, idx)] = s @ s.T / (s.shape[1] - 1)
    return C


def signed_sqrt(v): return np.sign(v) * np.sqrt(np.abs(v))


def activity(C, win_w, fib_w):
    """signed sqrt of the mean covariance between different fibres; win_w = weight per window, fib_w = weight (multiplicity) per fibre"""
    use = win_w > 0
    if not use.any(): return np.nan
    M = np.tensordot(win_w[use] / win_w[use].sum(), np.nan_to_num(C[use]), 1)
    W = np.triu(np.outer(fib_w, fib_w), 1)                 # pairs (i < j) only: a fibre never with itself
    return float(signed_sqrt((W * M).sum() / W.sum())) if W.sum() > 0 else np.nan


def block_weights(sel, win_s, rng):
    """one bootstrap draw of the windows: whole blocks of BLOCK_S are drawn with replacement among the blocks that hold selected windows"""
    block = (np.arange(len(sel)) * win_s // BLOCK_S).astype(int)
    have = np.unique(block[sel > 0])
    if not len(have): return sel * 0.0
    count = np.bincount(rng.choice(have, len(have)), minlength=block.max() + 1)
    return sel * count[block]


def compare(recs, ref, sels, win_s=WIN_S, n_boot=N_BOOT, seed=0):
    """recs = {name: dict(C, present)}; sels = {name: weight per window}.  The same fibre draw for every recording (paired), window blocks drawn per recording.
    -> {name: dict(value, lo, hi, ratio, ratio_lo, ratio_hi, n_win)}; ratios use the fibres present in BOTH the recording and the reference"""
    rng = np.random.default_rng(seed); nf = recs[ref]['C'].shape[1]
    draws = [np.bincount(rng.integers(0, nf, nf), minlength=nf).astype(float) for _ in range(n_boot)]
    out = {}
    R = recs[ref]
    for name, r in recs.items():
        both = (r['present'] & R['present']).astype(float)
        sel, rsel = sels[name], sels[ref]
        d = dict(n_win=int((sel > 0).sum()), value=activity(r['C'], sel, r['present'].astype(float)))
        a0, b0 = activity(r['C'], sel, both), activity(R['C'], rsel, both)
        d['ratio'] = a0 / b0 if np.isfinite(a0) and np.isfinite(b0) and b0 > 0 else np.nan
        vals, rats = [], []
        for fw in draws:
            v = block_weights(sel, win_s, rng)
            vals.append(activity(r['C'], v, fw * r['present']))
            a = activity(r['C'], v, fw * both); b = activity(R['C'], block_weights(rsel, win_s, rng), fw * both)
            rats.append(a / b if np.isfinite(a) and np.isfinite(b) and b > 0 else np.nan)
        d['lo'], d['hi'] = (np.nanpercentile(vals, [2.5, 97.5]) if np.isfinite(vals).any() else (np.nan, np.nan))
        d['ratio_lo'], d['ratio_hi'] = (np.nanpercentile(rats, [2.5, 97.5]) if np.isfinite(rats).any() else (np.nan, np.nan))
        out[name] = d
    return out


# ------------------------------------------------------------------------------------------------ loaders
def xs_vars(name, names):
    import rb24_common as rc
    path = next(os.path.join(d, name + '_xs.mat') for d in rc.XS_DIRS if os.path.exists(os.path.join(d, name + '_xs.mat')))
    return sio.loadmat(path, variable_names=names, squeeze_me=True)


def dark_level(name):
    i = SS.info(name); return i['dark'] * i['summed']


def behaviour(name, nwin, t0, win_s=WIN_S):
    """per window: share of camera frames with the face moving, median ln face motion, median pupil area, flash / loom / bar inside (or <= 5 s before)"""
    X = xs_vars(name, ['tcam', 'FacePadME', 'PupilArea', 'PupilBad', 'on_t', 'on_key'])
    tc = np.asarray(X['tcam'], float); me = np.asarray(X['FacePadME'], float)
    moving, _ = qc.moving_frames(tc, me, np.exp(qc.cut_ln(name)))
    pup = np.asarray(X.get('PupilArea', []), float); bad = np.asarray(X.get('PupilBad', []), float)
    pup = np.where(bad > 0, np.nan, pup) if pup.size == tc.size and bad.size == tc.size else np.full(tc.size, np.nan)
    fps = 1.0 / np.median(np.diff(tc)); rel = tc - t0
    share, face, pupil = np.full(nwin, np.nan), np.full(nwin, np.nan), np.full(nwin, np.nan)
    for w in range(nwin):
        i0, i1 = np.searchsorted(rel, [w * win_s, (w + 1) * win_s])
        if i1 - i0 < 0.8 * win_s * fps: continue
        share[w] = moving[i0:i1].mean(); face[w] = np.nanmedian(np.log(np.maximum(me[i0:i1], 1e-6)))
        if np.isfinite(pup[i0:i1]).any(): pupil[w] = np.nanmedian(pup[i0:i1])
    on = np.atleast_1d(np.asarray(X.get('on_t', []), float)) - t0; key = [str(k).strip() for k in np.atleast_1d(X.get('on_key', []))]
    flash = np.zeros(nwin, bool)
    for t, k in zip(on, key):
        if k in FLASH_LIKE: flash[max(0, int((t) // win_s)):min(nwin, int((t + 5.0) // win_s) + 1)] = True
    return dict(share=share, face=face, pupil=pupil, flash=flash, tc=rel, moving=moving, pup=pup)


# ------------------------------------------------------------------------------------------------ self-test
def selftest():
    """made-up traces: a known shared signal must be recovered, pure noise must give ~0, and halving the brightness (with photon noise) must change nothing"""
    rng = np.random.default_rng(1); fs, T, nf, dark = 30.0, 20 * 60.0, 10, 100.0
    n = int(T * fs); t = np.arange(n) / fs
    s = ndi.gaussian_filter1d(rng.standard_normal(n), 1.5 * fs); s *= 0.08 / s.std()                 # shared signal, 8 % of brightness

    def run(bright, signal, gain=1.5):
        X = []
        for _ in range(nf):
            clean = dark + bright * (1.0 + signal)
            f = clean + rng.standard_normal(n) * np.sqrt(gain * (clean - dark))
            X.append(trace(f, np.full(n, dark), fs, dark))
        C = window_cov(np.array(X), t, fs); w = np.ones(len(C))
        return activity(C, w, np.ones(nf))

    sm = 100 * ndi.gaussian_filter1d(s, SMOOTH_S * fs)
    nwin = int(t[-1] // WIN_S); k = int(WIN_S * fs)
    truth = math.sqrt(np.mean([sm[w * k:(w + 1) * k].var(ddof=1) for w in range(nwin)]))               # within-window SD of the shared signal
    bright, dim, noise = run(60.0, s), run(30.0, s), run(60.0, 0 * s)
    print('self-test: truth %.3f %%   bright %.3f   half as bright %.3f   no signal %.3f' % (truth, bright, dim, noise))
    assert abs(bright / truth - 1) < 0.05, 'known signal not recovered'
    assert abs(dim / bright - 1) < 0.05, 'measure changes with brightness'
    assert abs(noise) < 0.12 * truth, 'pure noise does not give ~0'
    C = np.zeros((1, 3, 3)); C[0] = np.eye(3) * 100.0                                                   # only self-covariance: pairs of different fibres give 0
    assert activity(C, np.ones(1), np.array([2.0, 1.0, 0.0])) == 0.0, 'a fibre is paired with itself'
    print('self-test passed')


if __name__ == '__main__':
    selftest()
