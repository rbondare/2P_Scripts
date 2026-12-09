"""Window table of every recording: axon activity and what the mouse was doing in the same window  (axon analysis/spout_vs_passive)

    miniforge3/python.exe -B measures.py            self-test, then the table of all recordings (cached)

AXON ACTIVITY (window)   fluctuation SHARED between different fibres, in % of local brightness: signed square root of the mean covariance over all pairs of
                         DIFFERENT fibres inside the window (window mean removed).  Independent photon noise adds nothing to a covariance between fibres, so a dimmer
                         field does not look quieter.  Signal = paper/bundle.py fib_det (F - 0.5 Fneu, % of local brightness, running median +-150 s removed, 0.5 s smooth).
                         Same recipe as state_by_field/sbf.py, computed on the 0.2 s grid of the bundles.
WINDOWS                  non-overlapping, WIN_S long; a window counts when >= 90 % of its bins are usable time ("free" = no stimulus and the 10 s after it, paper_common.spontaneous,
                         the waits between squares in task / passive recordings; 5-min stretches that drifted out of plane are dropped) and the behaviour is there.
FIBRE SETS               "all"   every accepted fibre (paper A2 / A3).  Recordings differ in how many weak ROIs they hold, which dilutes a mean over all pairs.
                         "top8"  the TOP_K fibres that share most with the others, chosen on the OTHER half of the recording (alternate 60 s blocks of all usable time) and
                                 measured on this half, so the choice cannot inflate the number.  Recordings with fewer fibres use all of them.
BEHAVIOUR (window)       run      share of the window the forepaw-video rule says running (state_by_field/running.py, fixed RB24 threshold)
                         moving   share of the window the face moves (state_trends/quiet_cut.py, threshold per recording)
                         whisk    mean ln whisking index (front_top box, refreshed 2026-11-10; same scale for every recording in scope: all H.264)
                         pupil    mean pupil diameter, camera pixels (blink frames out, gaps <= 1 s filled); not normalised per recording
                         pupil_sd, whisk_sd   SD inside the window (how much it changed)
Nothing here looks at a result: conditions come from groups.py (recordings database).
Z: is only read.
"""
import os, sys, pickle
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); AX = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(AX, 'paper'))
import build_bundles                       # patches the drift lookup for recordings without data.bin
import paper_common as pc
import bundle as bd
import sbf, groups

DT = bd.DT
CACHE = os.path.join(pc.CACHE, 'spout_vs_passive'); os.makedirs(CACHE, exist_ok=True)
MIN_VALID = 0.90
TOP_K, FOLD_S = 8, 60.0
EARLY_LAST = '261105'          # face-quiet state exists up to 11-05, not after (state_trends); 11-06 onward the mouse nearly always moves


def regime(name): return 'early' if groups.date(name) <= EARLY_LAST else 'late'


def pupil_px(name, n):
    """pupil diameter (camera px) on the 0.2 s grid of the bundle, short gaps filled"""
    X = sbf.xs_vars(name, ['tcam', 'tca', 'PupilArea', 'PupilBad'])
    t0 = float(np.atleast_1d(X['tca'])[0]); tc = np.asarray(X['tcam'], float) - t0
    area = np.asarray(X['PupilArea'], float); bad = np.asarray(X['PupilBad'], float) > 0
    dia = 2 * np.sqrt(np.where(bad, np.nan, area) / np.pi)
    mid = (np.arange(n) + 0.5) * DT
    p = bd.binned(tc, dia, n)[0]; good = np.isfinite(p)
    if not good.any(): return p
    filled = np.interp(mid, mid[good], p[good])
    last = np.maximum.accumulate(np.where(good, np.arange(n), 0)); nxt = np.minimum.accumulate(np.where(good, np.arange(n), n - 1)[::-1])[::-1]
    return np.where(good | (nxt - last <= int(1.0 / DT)), filled, np.nan).astype(np.float32)


def signed_sqrt(v): return np.sign(v) * np.sqrt(np.abs(v))


def pair_activity(C, fibre_w=None):
    """C = fibres x fibres covariance; mean over pairs of different fibres, signed sqrt"""
    nf = C.shape[0]; w = np.ones(nf) if fibre_w is None else fibre_w
    W = np.triu(np.outer(w, w), 1)
    return float(signed_sqrt((W * C).sum() / W.sum())) if W.sum() > 0 else np.nan


def topk_sets(X, good, k=TOP_K, fold_s=FOLD_S):
    """-> (2 x fibres boolean): row f = fibres to use for evaluating folds f, ranked on the other fold.  X = fibres x bins (0.2 s), good = usable bins"""
    nf, n = X.shape; fold = (np.arange(n) * DT // fold_s).astype(int) % 2; out = np.zeros((2, nf), bool)
    for f in (0, 1):
        tr = good & (fold != f) & np.isfinite(X).all(0)
        if tr.sum() < 300 or nf <= k: out[f] = True; continue
        x = X[:, tr] - X[:, tr].mean(1, keepdims=True); C = x @ x.T / (x.shape[1] - 1)
        coupling = (C.sum(1) - np.diag(C)) / (nf - 1); out[f, np.argsort(coupling)[::-1][:k]] = True
    return out


def window_table(name, win_s=10.0, mode='free'):
    """-> dict of arrays, one value per usable window (+ the covariance matrices for bootstrapping)"""
    b = bd.load(name); n = len(b['t']); k = int(round(win_s / DT)); nw = n // k
    X = np.asarray(b['fib_det'], np.float64)[:, :nw * k]
    use = (b['spont'] if mode == 'free' else b['good'])[:nw * k].astype(float)
    beh = {}
    beh['run'] = np.asarray(b['run'], float)[:nw * k]; beh['moving'] = np.asarray(b['moving'], float)[:nw * k]
    beh['whisk'] = None if b['whisk'] is None else np.asarray(b['whisk'], float)[:nw * k]
    beh['pupil'] = pupil_px(name, n)[:nw * k].astype(float)
    why = b['run_why_not'] or ''
    if name in groups.NO_BEHAVIOUR: beh['run'][:] = np.nan; beh['moving'][:] = np.nan; beh['pupil'][:] = np.nan
    rows = []; Cs = []; sels = []
    top = topk_sets(np.asarray(b['fib_det'], np.float64), b['good'].astype(bool))
    for w in range(nw):
        sl = slice(w * k, (w + 1) * k)
        if use[sl].mean() < MIN_VALID: continue
        x = X[:, sl]
        if not np.isfinite(x).all(): continue
        x = x - x.mean(1, keepdims=True); C = x @ x.T / (x.shape[1] - 1)
        r = dict(w=w, t0=w * win_s, act=pair_activity(C), var=float(np.mean(np.diag(C))), mean_trace_sd=float(np.sqrt(np.mean(C))) if np.mean(C) > 0 else 0.0)
        r['run'] = np.nanmean(beh['run'][sl]) if np.isfinite(beh['run'][sl]).any() else np.nan
        r['moving'] = np.nanmean(beh['moving'][sl]) if np.isfinite(beh['moving'][sl]).any() else np.nan
        p = beh['pupil'][sl]; r['pupil'] = np.nanmean(p) if np.isfinite(p).mean() > 0.8 else np.nan; r['pupil_sd'] = np.nanstd(p) if np.isfinite(p).mean() > 0.8 else np.nan
        if beh['whisk'] is not None:
            wv = beh['whisk'][sl]; r['whisk'] = np.nanmean(wv) if np.isfinite(wv).any() else np.nan; r['whisk_sd'] = np.nanstd(wv) if np.isfinite(wv).any() else np.nan
        else: r['whisk'] = r['whisk_sd'] = np.nan
        rows.append(r); Cs.append(C); sels.append(top[int((w * win_s) // FOLD_S) % 2])
    cols = {k_: np.array([r[k_] for r in rows], float) for k_ in rows[0]} if rows else {}
    cols['C'] = np.array(Cs); cols['sel_top'] = np.array(sels); cols['name'] = name; cols['n_fib'] = int(X.shape[0]); cols['win_s'] = win_s; cols['mode'] = mode
    return cols


def table_path(win_s, mode): return os.path.join(CACHE, 'windows_%gs_%s.pkl' % (win_s, mode))


def all_tables(win_s=10.0, mode='free', force=False):
    p = table_path(win_s, mode)
    if os.path.isfile(p) and not force:
        T = pickle.load(open(p, 'rb'))
        if all('sel_top' in t or not len(t.get('act', [])) for t in T.values()): return T      # older cache without the fibre sets: rebuild
    out = {}
    for r in groups.table():
        if not r['in_set']: continue
        out[r['name']] = window_table(r['name'], win_s, mode)
    pickle.dump(out, open(p, 'wb')); return out


# ------------------------------------------------------------------------------------------------ self-test
def selftest():
    """made-up fibres: a known shared signal is recovered, pure noise gives ~0, halving the light with matching noise changes nothing"""
    rng = np.random.default_rng(3); k = 50; nf = 12; res = {}
    sig = rng.standard_normal(k * 400); from scipy import ndimage as ndi
    sig = ndi.gaussian_filter1d(sig, 4); sig *= 6.0 / sig.std()                  # shared signal, 6 % of brightness
    def run(amp, noise):
        X = amp * sig[None, :] + noise * rng.standard_normal((nf, len(sig)))
        acts = []
        for w in range(400):
            x = X[:, w * k:(w + 1) * k]; x = x - x.mean(1, keepdims=True); acts.append(x @ x.T / (k - 1))
        return pair_activity(np.mean(acts, 0))
    truth = np.sqrt(np.mean([sig[w * k:(w + 1) * k].var(ddof=1) for w in range(400)]))
    a, b, c = run(1.0, 4.0), run(1.0, 8.0), run(0.0, 4.0)
    print('self-test: truth %.2f   noise 4: %.2f   noise 8: %.2f   no signal: %.2f' % (truth, a, b, c))
    assert abs(a / truth - 1) < 0.06 and abs(b / truth - 1) < 0.08, 'shared signal not recovered through noise'
    assert abs(c) < 0.12 * truth, 'noise alone does not give ~0'
    print('self-test passed')


if __name__ == '__main__':
    selftest()
    T = all_tables(force='force' in sys.argv)
    print('%-18s %-8s %-6s windows  act%%  run  move whisk pupil' % ('recording', 'cond', 'regime'))
    cond = {r['name']: r['cond'] for r in groups.table()}
    for n, t in T.items():
        if not len(t.get('act', [])): print('%-18s no usable window' % n[6:]); continue
        print('%-18s %-8s %-6s %6d  %5.2f %5.2f %5.2f %5.2f %6.1f' % (n[6:], cond[n], regime(n), len(t['act']), signed_sqrt(np.mean(t['C'].mean(0)[np.triu_indices(t['n_fib'], 1)])),
              np.nanmean(t['run']), np.nanmean(t['moving']), np.nanmean(t['whisk']), np.nanmean(t['pupil'])))
