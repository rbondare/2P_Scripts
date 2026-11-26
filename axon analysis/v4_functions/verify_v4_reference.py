"""Reference values for verify_v4.m: the Python implementations the MATLAB functions were ported from, run on the SAME exported input.

    python verify_v4_reference.py <session> [...]        (miniforge3\\envs\\suite2p_venv\\python.exe)
Run verify_v4.m once first (or V4 / task V2): it writes the <session>_xs.mat export into C:\\Users\\rbondarenko\\2P_cache\\v4 that this script reads.
Writes 2P_cache\\v4\\verify\\ref_<session>.mat.  Read-only on everything else.
"""
import os
import pickle
import sys

import numpy as np
import scipy.io as sio

HERE = os.path.dirname(os.path.abspath(__file__))
AX = os.path.dirname(HERE)
for d in ('cross_session', 'pupil_dilation', 'paper_figures'):
    sys.path.insert(0, os.path.join(AX, d))
import xs_common as xc  # noqa: E402
import pupil_events as pe  # noqa: E402
import event_triggered as et  # noqa: E402
import stim_response as sr  # noqa: E402

CACHE = r'C:\Users\rbondarenko\2P_cache'
V4 = os.path.join(CACHE, 'v4')
OUT = os.path.join(V4, 'verify')
TASK_DIRS = [os.path.join(CACHE, d) for d in ('xs_v2', 'xs_rb24_task', 'xs_lick', 'xs')]
xc.XS_DIR = V4


def load_pkl(path):
    return pickle.load(open(path, 'rb')) if os.path.exists(path) else None


def reference(name):
    out = {}
    S = xc.Session(name, with_rejected=False, verbose=False)
    X = S.X
    out['pop'] = np.asarray(S.population('sig'), float)
    out['sig'] = S.sig.astype(float)
    tr = pe.trace(X)
    loco = (S.t, np.expm1(S.beh['loco'])) if S.loco_ok and 'loco' in S.beh else None
    ev = pe.label(pe.detect(tr), X, tr, loco)
    out['pupil_t'] = np.array([e['t'] for e in ev])
    out['pupil_cls'] = np.array([e['cls'] for e in ev], dtype=object)
    tc = np.asarray(X['tcam'], float)
    ae = np.asarray(X['PupilAzElRaw'], float)
    bad = np.asarray(X['PupilBad'], float) > 0
    out['sacc_t'], _ = et.detect_saccades(tc, ae[0], ae[1], bad)

    R = load_pkl(os.path.join(AX, 'plots', 'saccade_valid', 'cache', name + '.pkl'))
    if R is not None and R['match'].get('full') is not None:
        m = R['match']['full']
        out['sv'] = dict(n=R['n_sacc'], matched=m['n'], focal=m['n_focal'], diff=np.asarray(m['obs'], float), trace=np.asarray(R['groups']['all']['obs'], float))

    R = load_pkl(os.path.join(AX, 'plots', 'recording_figures', 'cache', name + '.pkl'))
    if R is not None:
        out['stim'] = {}
        for k, v in R['stim'].items():
            rel = np.asarray(v['rel'], float)
            P = np.asarray(v['P'], float)
            # the cached trials were baseline-subtracted with unrounded times: where a window starts at -2 s the onset bin (t = -4e-16) counted as baseline and
            # the -1.0 s bin did not. Re-baselined here on the intended bins (this only removes that offset; the trials are otherwise the cached ones)
            ok = (np.round(rel, 3) >= sr.BWIN[k][0]) & (np.round(rel, 3) < sr.BWIN[k][1])
            P = P - np.nanmean(P[:, ok], 1, keepdims=True)
            out['stim'][k] = dict(n=v['n'], mean=np.nanmean(P, 0), rel=rel)

    R = load_pkl(os.path.join(AX, 'plots', 'lick_classes', 'cache', name + '.pkl'))
    if R is not None:
        lk = dict(counts={k: float(v) for k, v in R['counts'].items()}, n_hit=float(R['n_hit']))
        lk['raw'] = {k: np.asarray(v['P'], float) for k, v in R['raw'].items()}
        mt = {}
        for k, v in R.get('matched', {}).get('P', {}).items():
            o = v.get('obs') or {}
            mt[k] = dict(matched=float(o.get('matched') if o.get('matched') is not None else np.nan), n_matched=float(v.get('n_matched', 0)), n_focal=float(v.get('n_focal', 0)))
        lk['matched'] = mt
        out['lick'] = lk

    tf = next((os.path.join(d, name + '_task.mat') for d in TASK_DIRS if os.path.exists(os.path.join(d, name + '_task.mat'))), None)
    if tf is not None:
        T = sio.loadmat(tf, squeeze_me=True)
        out['task'] = {k: np.asarray(T[k], float) for k in ('on_t', 'lick_t', 'hit', 'rew_t', 'rew_kind', 'bout_on', 'sp_on') if k in T}
    os.makedirs(OUT, exist_ok=True)
    sio.savemat(os.path.join(OUT, 'ref_%s.mat' % name), out, long_field_names=True)
    print(name, 'reference written:', ', '.join(sorted(out)), flush=True)


if __name__ == '__main__':
    for s in sys.argv[1:]:
        reference(s)
