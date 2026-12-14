"""Why do the fibres share nothing on 11-06?  Step 4: does a single fibre follow the behaviour state with mixed signs that cancel in the average?

    miniforge3\\python.exe -B why_1106_fibre_coupling.py

Per recording: every fibre's 1 s trace (as in threechecks.py) against the behaviour state (same state trace, lags -2..+3 s, best lag per fibre).
  median r, median |r| and the share of fibres with r > +0.2 / < -0.2, against the same after circular shifts of the state (>= 60 s, 300 shifts).
  'beyond chance' = share of fibres whose best |r| exceeds the 95th percentile of ONE fibre's best |r| under the shifts.
Output  plots/state_by_field/why_1106/fibre_coupling.csv, fibre_coupling.txt      Z: is only read.
"""
import os, sys, csv
import numpy as np
import sbf
import within as W
import pauses_look as PL
import why_1106_blocks_analysis as BA

OUT = os.path.join(sbf.OUT, 'why_1106')
LAGS = np.arange(-2, 4)
NAMES = ['AnimalRB24_261027_1456', 'AnimalRB24_261028_1826', 'AnimalRB24_261104_1540', 'AnimalRB24_261105_1423', 'AnimalRB24_261105_1520', 'AnimalRB24_261105_1549',
         'AnimalRB24_261106_1317', 'AnimalRB24_261106_1529', 'AnimalRB24_261106_1555', 'AnimalRB24_261106_1604', 'AnimalRB24_261109_1506', 'AnimalRB24_261111_1452', 'AnimalRB24_261111_1626']


def best_abs(F, y, ok):
    """per fibre: signed correlation at the lag with the largest |r|"""
    out = np.full(len(F), np.nan); best = np.zeros(len(F))
    for l in LAGS:
        ys = np.roll(y, -int(l)); o = ok & np.isfinite(ys)
        A = F[:, o] - F[:, o].mean(1, keepdims=True); b = ys[o] - ys[o].mean()
        r = (A @ b) / (np.sqrt((A ** 2).sum(1)) * np.sqrt((b ** 2).sum()) + 1e-12)
        take = np.abs(r) > best; best = np.where(take, np.abs(r), best); out = np.where(take, r, out)
    return out


def one(name, rng, n_shift=300):
    R = W.load(name)
    n = int(R['t'][-1]); m = n
    state, _ = BA.state_trace(name, m)
    F = np.array([PL.bins(x, R['t'], n) for x in R['X']])
    good = ~R['bad5'][np.minimum((np.arange(n) // 300).astype(int), len(R['bad5']) - 1)]
    ok = np.isfinite(F).all(0) & np.isfinite(state) & good
    r = best_abs(F, state, ok)
    null = []
    for _ in range(n_shift):
        s = np.roll(state, int(rng.integers(60, n - 60))); null.append(np.abs(best_abs(F, s, ok)))
    null = np.array(null)                                              # shifts x fibres
    thr = float(np.percentile(null.ravel(), 95))
    return dict(name=name, nf=len(F), r_med=float(np.median(r)), abs_med=float(np.median(np.abs(r))), null_abs=float(np.mean(np.median(null, 1))), null_abs_hi=float(np.percentile(np.median(null, 1), 97.5)),
                pos=float(np.mean(r > 0.2)), neg=float(np.mean(r < -0.2)), beyond=float(np.mean(np.abs(r) > thr)), thr=thr, mean_trace_r=float(np.corrcoef(F[:, ok].mean(0), state[ok])[0, 1]))


def main():
    res = []
    for s in NAMES:
        try: d = one(s, np.random.default_rng(int(s[-4:]))); res.append(d); print('done', sbf.label(s), flush=True)
        except Exception as e: print('FAILED', s, repr(e))
    keys = ['nf', 'r_med', 'abs_med', 'null_abs', 'null_abs_hi', 'pos', 'neg', 'beyond', 'thr', 'mean_trace_r']
    with open(os.path.join(OUT, 'fibre_coupling.csv'), 'w', newline='') as fh:
        w = csv.writer(fh); w.writerow(['recording'] + keys)
        for d in res: w.writerow([sbf.label(d['name'])] + ['%.3f' % d[k] for k in keys])
    lines = ['%-12s %4s | %7s %7s %9s %9s | %6s %6s | %7s %6s | %9s' % ('recording', 'fib', 'r_med', '|r|_med', '|r| chance', 'chance hi', 'r>.2', 'r<-.2', 'beyond', 'thr', 'mean-tr r')]
    for d in res:
        lines.append('%-12s %4d | %+7.2f %7.2f %9.2f %9.2f | %6.2f %6.2f | %7.2f %6.2f | %+9.2f' % (sbf.label(d['name']), d['nf'], d['r_med'], d['abs_med'], d['null_abs'], d['null_abs_hi'], d['pos'], d['neg'], d['beyond'], d['thr'], d['mean_trace_r']))
    open(os.path.join(OUT, 'fibre_coupling.txt'), 'w').write('\n'.join(lines) + '\n'); print('\n'.join(lines))


if __name__ == '__main__':
    main()
