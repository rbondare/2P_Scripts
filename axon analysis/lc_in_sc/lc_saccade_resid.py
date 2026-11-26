"""Is the step in axon activity at saccade onset explained by the time course of the measured behaviour?
usage: python lc_saccade_resid.py      -> cache/saccresid[_shift]_<session>.pkl (without / with the rigid brain shift as an extra predictor)   (needs cache/sacc_<session>.pkl of lc_saccade.py)
Per recording: ridge regression of the axon mean on face motion, whisking, ball and pupil at lags -2..+2 s (fitted on all bins, which is conservative:
activity that merely coincides with these behaviours is removed too), then the saccade-minus-matched-control time course (same pairs as lc_saccade.py)
of the measured axon trace, of the part the behaviour predicts and of what is left over."""
import sys, os, traceback
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lc_common import *
import lc_saccade                      # sets up the same task-table loading as the matched run
import matched_behaviour as mb
from stim_response import fit_ridge, predict
from lc_fig_C import pooled_flag, eff

LAGS_S = np.arange(-2.0, 2.01, 0.2)


def run(name, with_shift=False):
    R0 = pickle.load(open(os.path.join(CACHE, 'sacc_%s.pkl' % name), 'rb')); rr = R0['res']['all_post']
    R = (lc_saccade.RecS if with_shift else mb.Rec)(name, par=dict(n_sur=100))
    tau = rr['tau']; k = np.round(tau / DT).astype(int); fidx = rr['focal_bins']; refs = rr['ref_bins']; nb = R.nb

    def trace(x, anchors):
        ii = np.asarray(anchors)[:, None] + k[None, :]; o = np.full(ii.shape, np.nan); v = (ii >= 0) & (ii < nb); o[v] = x[ii[v]]; return o

    def diff(x):
        return np.nanmean(trace(x, fidx) - np.stack([np.nanmean(trace(x, r), 0) for r in refs], 0), 0)

    check = float(np.nanmax(np.abs(diff(R.P) - rr['traces']['P']['diff_mean'])))
    if check > 1e-4: raise ValueError('rebuilt axon trace differs from the one of the matched run (max %.2g)' % check)
    names = [b for b in ('face', 'whisk', 'loco', 'pupil') + (('shift',) if with_shift else ()) if b in R.beh]
    if with_shift and 'shift' not in names: raise ValueError('no brain shift for this recording')
    lags = np.round(LAGS_S / DT).astype(int)
    Xd = np.concatenate([np.stack([np.roll(R.beh[b], -l) for l in lags], 1) for b in names], 1)
    model = fit_ridge(Xd, R.P)                    # ridge, penalty chosen by blocked cross-validation
    yhat = predict(model, Xd)
    resid = R.P - yhat
    sd = R0['sd_P']
    ok = np.isfinite(yhat) & np.isfinite(R.P)
    out = dict(name=name, tau=tau, beh=names, r2=float(1 - np.var(resid[ok]) / np.var(R.P[ok])), axon=diff(R.P) / sd, predicted=diff(yhat) / sd, left=diff(resid) / sd)
    pickle.dump(out, open(os.path.join(CACHE, 'saccresid_%s%s.pkl' % ('shift_' if with_shift else '', name)), 'wb'))
    return out


def win(o, key, a, b):
    m = (o['tau'] >= a - 1e-6) & (o['tau'] <= b + 1e-6); return float(np.nanmean(o[key][m]))


def main(with_shift=False):
    names, res = [], []
    print('\n===== regression %s brain shift =====' % ('WITH' if with_shift else 'without'))
    for n in usable():
        f = os.path.join(CACHE, 'sacc_%s.pkl' % n)
        if not (pooled_flag(n) and os.path.exists(f) and eff(pickle.load(open(f, 'rb')), 'all_post')): continue
        try: res.append(run(n, with_shift)); names.append(n)
        except Exception as e: print('FAILED', n, e); traceback.print_exc()
    print('%d recordings | behaviour regression R2 median %.2f (range %.2f-%.2f)' % (len(res), np.median([o['r2'] for o in res]), min(o['r2'] for o in res), max(o['r2'] for o in res)))
    measures = [('level before the saccade (-1.6..-0.2 s)', lambda o, key: win(o, key, -1.6, -0.2)),
                ('level after (+0.2..+1.6 s)', lambda o, key: win(o, key, 0.2, 1.6)),
                ('change across onset (+0.2..+0.6 minus -0.6..-0.2)', lambda o, key: win(o, key, 0.2, 0.6) - win(o, key, -0.6, -0.2)),
                ('same-length change just before (-0.6..-0.2 minus -1.4..-1.0)', lambda o, key: win(o, key, -0.6, -0.2) - win(o, key, -1.4, -1.0)),
                ('onset-specific jump (the difference of the two)', lambda o, key: (win(o, key, 0.2, 0.6) - win(o, key, -0.6, -0.2)) - (win(o, key, -0.6, -0.2) - win(o, key, -1.4, -1.0)))]
    for lab, fn in measures:
        print('\n' + lab)
        for key, kl in (('axon', 'measured'), ('predicted', 'predicted by behaviour'), ('left', 'left over')):
            v = [fn(o, key) for o in res]; h = hboot(v, names)
            print('   %-24s %+.3f [%+.3f, %+.3f] SD   positive in %2d of %d   per animal %s' % (kl, h['est'], h['lo'], h['hi'], h['k_pos'], h['n_sessions'], '  '.join('%s %+.3f' % (a, m[0]) for a, m in sorted(h['per_animal'].items()))))


if __name__ == '__main__':
    for ws in (False, True): main(ws)
