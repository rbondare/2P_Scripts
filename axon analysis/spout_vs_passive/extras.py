"""Beyond amplitude: does the axon signal FOLLOW behaviour differently, and does it answer the square differently?  (axon analysis/spout_vs_passive)

    miniforge3/python.exe -B extras.py             -> results/extras.csv, results/extras.pkl

Per recording, all usable time (5-min stretches that drifted out of plane dropped), signal = mean over all fibres of paper/bundle.py fib_det (the population trace of paper Figure 2).
COUPLING  Pearson r between the population trace and each behaviour (running, face moving, whisking index, pupil diameter), the behaviour drift-removed and smoothed like the
          axons (running median +-150 s, 0.5 s), highest |r| over lags -3..+3 s (paper Figure 2 recipe).  Not chance-corrected here: every recording is treated the same, and the
          comparison is between recordings of one day.
R2        cross-validated R2 of a ridge model of the population trace on all four behaviours at lags -2, -1, 0, +1, +2 s.  Five folds of contiguous blocks (so a fold never sits next to
          its own training data except at the seams), penalty chosen inside the training folds.  Measures how much of the signal behaviour can predict.
SQUARE    response to the square onset: mean of the population trace (F - 0.5 Fneu, % of local brightness, no drift removal) 0-3 s after minus 3-0 s before, over the squares; interval by
          resampling squares.  Task squares followed by a lick inside the 3 s window are left out, so the passive and the task recording are compared on squares without licking.
Nothing is tuned on a result: windows, lags and folds are fixed here.
Z: is only read.
"""
import os, sys, csv, pickle
import numpy as np
from scipy import ndimage as ndi
HERE = os.path.dirname(os.path.abspath(__file__)); AX = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import measures as M, groups, bundle as bd

DT = bd.DT; OUT = os.path.join(HERE, 'results'); os.makedirs(OUT, exist_ok=True)
LAGS_R = np.arange(-3.0, 3.0 + 1e-9, 0.2); LAGS_M = [-2.0, -1.0, 0.0, 1.0, 2.0]
SQ_PRE, SQ_POST = 3.0, 3.0


def detr(x, sm=0.5, base=150.0):
    x = np.asarray(x, float); ok = np.isfinite(x)
    if ok.sum() < 100: return np.full_like(x, np.nan)
    y = np.interp(np.arange(len(x)), np.flatnonzero(ok), x[ok])
    med = ndi.median_filter(y, size=int(base / DT) * 2 + 1, mode='nearest')
    y = ndi.gaussian_filter1d(y - med, sm / DT); y[~ok] = np.nan; return y


def behaviours(name, b, n):
    out = {'run': b['run'], 'moving': b['moving'], 'whisk': b['whisk'], 'pupil': M.pupil_px(name, n)}
    if name in groups.NO_BEHAVIOUR: return {k: None for k in out}
    return {k: (None if v is None else detr(np.asarray(v, float)[:n])) for k, v in out.items()}


def best_lag_r(a, v, ok):
    best = (np.nan, np.nan)
    for L in LAGS_R:
        s = int(round(L / DT)); vv = np.roll(v, s); m = ok & np.roll(ok, s) & np.isfinite(a) & np.isfinite(vv)
        if m.sum() < 300: continue
        r = float(np.corrcoef(a[m], vv[m])[0, 1])
        if not np.isfinite(best[0]) or abs(r) > abs(best[0]): best = (r, float(L))
    return best


def cv_r2(a, B, ok, n_fold=5, alphas=(1.0, 10.0, 100.0, 1000.0, 10000.0)):
    """ridge on lagged behaviours; folds = contiguous blocks of the usable bins"""
    cols = [k for k in ('run', 'moving', 'whisk', 'pupil') if B.get(k) is not None]
    if len(cols) < 3: return np.nan
    feats = []
    for k in cols:
        v = B[k]; z = (v - np.nanmean(v[ok])) / np.nanstd(v[ok])
        for L in LAGS_M: feats.append(np.roll(z, int(round(L / DT))))
    X = np.stack(feats, 1); y = a.copy()
    m = ok & np.isfinite(y) & np.isfinite(X).all(1); idx = np.flatnonzero(m)
    if len(idx) < 1500: return np.nan
    y = (y - y[idx].mean()) / y[idx].std(); folds = np.array_split(idx, n_fold)

    def fit(tr, alpha):
        A = X[tr]; return np.linalg.solve(A.T @ A + alpha * np.eye(A.shape[1]), A.T @ y[tr])

    pred = np.full(len(y), np.nan)
    for f in range(n_fold):
        te = folds[f]; tr = np.concatenate([folds[g] for g in range(n_fold) if g != f])
        inner = np.array_split(tr, 4); best, ba = np.inf, alphas[0]
        for al in alphas:
            err = 0.0
            for g in range(4):
                itr = np.concatenate([inner[h] for h in range(4) if h != g]); w = fit(itr, al); err += np.sum((y[inner[g]] - X[inner[g]] @ w) ** 2)
            if err < best: best, ba = err, al
        pred[te] = X[te] @ fit(tr, ba)
    return float(1 - np.sum((y[idx] - pred[idx]) ** 2) / np.sum((y[idx] - y[idx].mean()) ** 2))


def square_response(b, n, rng, n_boot=2000):
    on = np.asarray(b['stim_t'], float)[np.asarray(b['stim_key'], object) == 'square']
    if not len(on): return np.nan, np.nan, np.nan, 0
    raw = np.nanmean(np.asarray(b['roi_raw'], float), 0); good = np.asarray(b['good'], bool)
    lick = np.asarray(b['task']['lick'], float) if b.get('task') is not None else np.array([])
    pre, post = int(SQ_PRE / DT), int(SQ_POST / DT); vals = []
    for o in on:
        i0 = int(o / DT)
        if i0 - pre < 0 or i0 + post >= len(raw) or not good[i0 - pre:i0 + post].all(): continue
        if len(lick) and np.any((lick >= o) & (lick < o + SQ_POST)): continue
        vals.append(np.nanmean(raw[i0:i0 + post]) - np.nanmean(raw[i0 - pre:i0]))
    v = np.array(vals); v = v[np.isfinite(v)]
    if len(v) < 5: return np.nan, np.nan, np.nan, len(v)
    bs = v[rng.integers(0, len(v), (n_boot, len(v)))].mean(1)
    return float(v.mean()), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5)), len(v)


def run_all():
    rng = np.random.default_rng(11); rows = []
    for r in groups.table():
        if not r['in_set']: continue
        n = r['name']; b = bd.load(n); good = np.asarray(b['good'], bool); T = len(b['t'])
        a = detr(np.nanmean(np.asarray(b['fib_det'], float), 0)); B = behaviours(n, b, T)
        row = dict(name=n, cond=r['cond'], regime=M.regime(n), date=r['date'], minutes_used=float(good.sum() * DT / 60), n_fib=int(b['n_fib']))
        for k in ('run', 'moving', 'whisk', 'pupil'):
            v = B.get(k)
            if v is None: row['r_' + k] = row['lag_' + k] = np.nan; continue
            row['r_' + k], row['lag_' + k] = best_lag_r(a, v, good & np.isfinite(v))
        row['cv_r2'] = cv_r2(a, B, good)
        free = good & np.asarray(b['spont'], bool)                                                   # waits only: no stimulus, no reward period (paper_common.spontaneous)
        row['cv_r2_free'] = cv_r2(a, B, free); row['minutes_free'] = float(free.sum() * DT / 60)
        sd = lambda v, m: float(np.nanstd(v[m])) if v is not None and np.isfinite(v[m]).sum() > 100 else np.nan
        row['sd_run'] = sd(B.get('run'), good); row['sd_pupil'] = sd(B.get('pupil'), good); row['sd_whisk'] = sd(B.get('whisk'), good)                    # behavioural range (drift-removed)
        row['sq_resp'], row['sq_lo'], row['sq_hi'], row['sq_n'] = square_response(b, T, rng)
        rows.append(row)
        print('%-17s %-8s r run %5.2f face %5.2f whisk %5.2f pupil %5.2f  cv R2 %5.2f (waits only %5.2f, %4.1f min)  square %6.2f [%5.2f, %5.2f] n=%d' % (n[6:], r['cond'], row['r_run'], row['r_moving'], row['r_whisk'], row['r_pupil'], row['cv_r2'], row['cv_r2_free'], row['minutes_free'],
              row['sq_resp'], row['sq_lo'], row['sq_hi'], row['sq_n']), flush=True)
    pickle.dump(rows, open(os.path.join(OUT, 'extras.pkl'), 'wb'))
    keys = list(rows[0].keys())
    with open(os.path.join(OUT, 'extras.csv'), 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f); w.writerow(keys)
        for r in rows: w.writerow([('%.4g' % r[k]) if isinstance(r[k], float) else r[k] for k in keys])
    return rows


def selftest():
    """a population trace that is a known mix of two behaviours plus noise: r and cross-validated R2 must match the truth; unrelated noise must give ~0"""
    rng = np.random.default_rng(2); n = 6000
    run = ndi.gaussian_filter1d(rng.standard_normal(n), 25); run /= run.std(); pupil = ndi.gaussian_filter1d(rng.standard_normal(n), 15); pupil /= pupil.std()
    sig = 0.6 * run + 0.4 * pupil; noise = rng.standard_normal(n) * 1.0; a = sig + noise
    truth_r2 = sig.var() / a.var(); ok = np.ones(n, bool)
    B = dict(run=run, moving=run + 0.3 * rng.standard_normal(n), whisk=pupil + 0.3 * rng.standard_normal(n), pupil=pupil)
    r2 = cv_r2(a, B, ok); r, L = best_lag_r(a, run, ok)
    r2_null = cv_r2(rng.standard_normal(n), B, ok)
    print('self-test: truth R2 %.2f, cross-validated %.2f; r with run %.2f (lag %.1f); R2 of pure noise %.3f' % (truth_r2, r2, r, L, r2_null))
    assert abs(r2 - truth_r2) < 0.08 and r2_null < 0.02 and r > 0.4, 'coupling measures do not recover the known mix'
    print('self-test passed')


if __name__ == '__main__':
    selftest()
    run_all()
