"""Saccade-locked LC-axon activity in the recordings marked pool = yes.   usage: python sv_run.py [session ...]   -> plots/saccade_valid/cache/<session>.pkl
(figures and tables: sv_figs.py)

All definitions were fixed from behaviour counts only, before any axon values were looked at.
  Saccade      detect_saccades (> 4 deg in 100 ms), no stimulus onset from 12 s before to 3 s after.
  Axon trace   mean of the signal-like ROIs, 30 s high-passed, in SD of the recording; 0.2 s bins.
  Chance       all saccade times circularly shifted by >= 60 s (N_SHIFT draws).  A shifted time is classified by the behaviour found THERE, so for a behavioural state the shifted
               draws are 'moments in the same state, regardless of saccades' = the reference of analyses 2 and 3.
  1  all       all saccades
  2  whisk     on  = classed whisking in >= 80 %% of -0.4..+0.4 s, off = <= 20 %%
     whiskrel  least / most whisking third of the recording's saccades (continuous whisker index, -0.4..+0.4 s; thresholds from the real saccades)
  3  pupil     diameter change (+1..+2 s minus -1..-0.2 s) in SD of that difference over the recording: dilating > +0.5, same within +-0.5, constricting < -0.5
  4  matched   each saccade paired 1:1 with a moment without a saccade (no saccade within 1.6 s) that has the same behaviour: face, whisking, pupil, body video (whole frame, chest, ear,
               ball surface), brain shift and ball speed where usable, each in three windows (-1.4..-0.6, -0.4..+0.4, +0.6..+1.6 s) plus pupil at +1.8..+2.6 s.
               Hungarian assignment, every feature within CAL SD.  Checks: shifted events through the same matching (chance); what an axon that ONLY followed behaviour would show with the
               same pairs (held-out ridge prediction); movement bursts without a saccade matched the same way (should give nothing).
"""
import sys, os, time, pickle, zlib, traceback
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sv_common import *
from stim_response import fit_ridge, predict
from scipy.spatial.distance import cdist
from scipy.optimize import linear_sum_assignment

N_SHIFT, N_SHIFT_MATCH, MIN_EVENTS, CAL, BIG = 2000, 500, 8, 1.5, 1e9
FEATS = ['face', 'whisk', 'pupil', 'body_all', 'body_chest', 'body_ear', 'body_ball', 'shift']      # + 'loco' where the ball is usable
BINS = [(-1.4, -0.6), (-0.4, 0.4), (0.6, 1.6)]
PUPIL_LATE = (1.8, 2.6)
PUPIL_PRE_ONLY = [(-2.4, -1.6), (-1.4, -0.8), (-0.6, -0.2)]
SHOW_BEH = ['face', 'whisk', 'pupil', 'body_all', 'body_chest', 'body_ball', 'shift', 'loco']


def mean_rows(M, idx):
    if len(idx) == 0: return np.full(M.shape[1], np.nan)
    return np.nanmean(M[idx], 0)


def shifts_for(v, n, tag):
    rng = np.random.default_rng(zlib.crc32((v.name + tag).encode()))
    lo = int(60 / DT); return rng.integers(lo, v.nb - lo, n)


# ------------------------------------------------------------------------------------------------ analyses 1-3
def states(v):
    """boolean membership of EVERY bin in each group (so shifted times are classified like saccades)"""
    allb = np.arange(v.nb)
    ws = np.full(v.nb, -1)
    f = window_mean(v.whisk_on, allb, k_of(-0.4, 0.4), mincov=0.8)
    ws[f >= 0.8] = 1; ws[f <= 0.2] = 0
    wi = window_mean(v.beh['whisk'], allb, k_of(-0.4, 0.4))
    q1, q2 = np.nanpercentile(wi[v.sacc], [100 / 3, 200 / 3])
    ps = v.pupil_state(allb)
    groups = {'all': np.ones(v.nb, bool), 'whisk_on': ws == 1, 'whisk_off': ws == 0, 'whisk_low': wi <= q1, 'whisk_high': wi > q2,
              'pupil_dil': ps == 1, 'pupil_same': ps == 0, 'pupil_con': ps == 2}
    return groups


def event_groups(v, M, groups):
    """observed and chance traces of every group of saccades"""
    allb = np.arange(v.nb)
    shifts = shifts_for(v, N_SHIFT, 'events')
    shifted_sets = [(v.sacc + k) % v.nb for k in shifts]
    shifted_sets = [s[v.free[s]] for s in shifted_sets]
    out = {}
    for g, member in groups.items():
        ev = v.sacc[member[v.sacc]]
        nul = np.stack([mean_rows(M, s[member[s]]) for s in shifted_sets]).astype(np.float32)
        out[g] = dict(n=int(len(ev)), obs=mean_rows(M, ev).astype(np.float32), null=nul, beh={})
        for b in ('whisk', 'face', 'pupil', 'body_all'):
            out[g]['beh'][b] = mean_rows(traces(v.beh[b], allb), ev).astype(np.float32)
        out[g]['beh']['diam'] = (mean_rows(traces(v.diam, allb), ev) / np.nanmedian(v.diam) * 100).astype(np.float32)
    # sensitivity: every saccade, including those near stimuli
    out['all_incl_stim'] = dict(n=int(len(v.sacc_all)), obs=mean_rows(M, v.sacc_all).astype(np.float32),
                                null=np.stack([mean_rows(M, (v.sacc_all + k) % v.nb) for k in shifts]).astype(np.float32))
    return out


# ------------------------------------------------------------------------------------------------ analysis 4
def feature_matrix(v, pupil_mode='full'):
    allb = np.arange(v.nb); cols = []
    names = FEATS + (['loco'] if 'loco' in v.beh else [])
    for n in names:
        bins = BINS
        if n == 'pupil': bins = BINS + [PUPIL_LATE] if pupil_mode == 'full' else PUPIL_PRE_ONLY
        cols += [window_mean(v.beh[n], allb, k_of(a, b)) for a, b in bins]
    return np.stack(cols, 1)


def do_match(F, ok, focal, pool):
    mu, sd = F[ok].mean(0), F[ok].std(0) + 1e-9
    Zf, Zr = (F[focal] - mu) / sd, (F[pool] - mu) / sd
    C = np.cov(Zr.T) + 0.05 * np.eye(Zr.shape[1]); w, E = np.linalg.eigh(C); W = E @ np.diag(w ** -0.5) @ E.T
    cost = cdist(Zf @ W, Zr @ W, 'sqeuclidean'); cost[cdist(Zf, Zr, 'chebyshev') > CAL] = BIG
    r, j = linear_sum_assignment(cost); good = cost[r, j] < BIG / 2
    return focal[r[good]], pool[j[good]], Zf, Zr, r[good], j[good]


def near_mask(nb, events, half_s=1.6):
    h = int(round(half_s / DT)); m = np.zeros(nb, bool)
    for b in events: m[max(0, b - h):b + h + 1] = True
    return m


def matched_once(v, M, F, ok, focal_all, block_events, adjust=False):
    focal = focal_all[ok[focal_all] & v.free[focal_all]]
    pool = np.flatnonzero(ok & v.free & ~near_mask(v.nb, block_events))
    if len(focal) < MIN_EVENTS or len(pool) < 50: return None
    fm, rm, Zf, Zr, r, j = do_match(F, ok, focal, pool)
    if len(fm) < MIN_EVENTS: return None
    D = M[fm] - M[rm]
    res = dict(n_focal=int(len(focal)), n=int(len(fm)), fm=fm, rm=rm, diff=np.nanmean(D, 0))
    if adjust:                     # remove what the leftover behaviour difference inside the pairs would predict (ridge on the control pool, one fit per time bin)
        Y = M[pool]; Y = np.where(np.isfinite(Y), Y, np.nanmean(Y, 0)); Y = Y - Y.mean(0)
        X = Zr - Zr.mean(0); n, p = X.shape
        B = np.linalg.solve(X.T @ X + 0.01 * n * np.eye(p), X.T @ Y)
        res['adj'] = np.nanmean(D - (Zf[r] - Zr[j]) @ B, 0)
        res['smd_before'] = Zf.mean(0) - Zr.mean(0); res['smd_after'] = (Zf[r] - Zr[j]).mean(0)
    return res


def behaviour_only_prediction(v):
    """held-out ridge prediction of the axon trace from every behaviour at lags -2..+2 s, trained away from saccades (+-2 s) and stimuli: an axon with NO saccade signal"""
    lags = np.arange(-10, 11)
    names = FEATS + (['loco'] if 'loco' in v.beh else [])
    X = np.concatenate([np.stack([np.roll(v.beh[n], -l) for l in lags], 1) for n in names], 1)
    X = np.where(np.isfinite(X), X, np.nan)
    ok = np.isfinite(X).all(1) & np.isfinite(v.P)
    train = ok & v.free & ~near_mask(v.nb, v.sacc_all, 2.0)
    out = np.full(v.nb, np.nan); idx = np.flatnonzero(ok); e = np.linspace(0, len(idx), 9).astype(int)
    for f in range(8):
        te = idx[e[f]:e[f + 1]]
        tr = train.copy(); tr[max(0, te[0] - 25):te[-1] + 26] = False
        model = fit_ridge(X[tr], v.P[tr])
        if model is not None: out[te] = predict(model, X[te])
    r2 = 1 - np.nanvar(v.P - out) / np.nanvar(v.P[np.isfinite(out)])
    return out, float(r2)


def movement_bursts(v):
    """starts of whole-frame body movement (crossing the 75th percentile after >= 1 s low), no saccade within 2 s, away from stimuli"""
    x = v.beh['body_all']; hi, med = np.nanpercentile(x, 75), np.nanmedian(x); q = int(round(1.0 / DT))
    on = [i for i in range(q, v.nb - 1) if x[i] > hi and np.all(x[i - q:i] < med + 0.5 * (hi - med)) and np.median(x[i - q:i]) < med]
    on = np.array(on, int)
    if len(on): on = on[np.r_[True, np.diff(on) > q]]
    near = near_mask(v.nb, v.sacc_all, 2.0)
    return on[v.free[on] & ~near[on]] if len(on) else on


def matched_analysis(v, M, groups):
    out = {}
    for mode in ('full', 'pre_pupil'):
        F = feature_matrix(v, mode); ok = np.isfinite(F).all(1) & np.isfinite(v.P)
        obs = matched_once(v, M, F, ok, v.sacc, v.sacc_all, adjust=True)
        if obs is None: out[mode] = None; continue
        nul = []
        by = {g: [] for g in groups}                    # the same pairs, split by the state of the saccade (or of the shifted time)
        def split(r, g):
            if r is None: return 0, np.full(M.shape[1], np.nan)
            m = groups[g][r['fm']]
            if m.sum() < MIN_EVENTS: return int(m.sum()), np.full(M.shape[1], np.nan)
            return int(m.sum()), np.nanmean(M[r['fm'][m]] - M[r['rm'][m]], 0)
        for k in shifts_for(v, N_SHIFT_MATCH, 'match' + mode):
            r = matched_once(v, M, F, ok, (v.sacc + k) % v.nb, (v.sacc_all + k) % v.nb)
            nul.append(r['diff'] if r is not None else np.full(M.shape[1], np.nan))
            for g in groups: by[g].append(split(r, g)[1])
        fm, rm = obs['fm'], obs['rm']
        d = dict(n=obs['n'], n_focal=obs['n_focal'], obs=obs['diff'].astype(np.float32), adj=obs['adj'].astype(np.float32), null=np.stack(nul).astype(np.float32),
                 focal=mean_rows(M, fm).astype(np.float32), ref=mean_rows(M, rm).astype(np.float32), smd_before=obs['smd_before'], smd_after=obs['smd_after'])
        d['by_group'] = {}
        for g in groups:
            n_g, diff_g = split(obs, g)
            d['by_group'][g] = dict(n=n_g, obs=diff_g.astype(np.float32), null=np.stack(by[g]).astype(np.float32))
        d['beh'] = {}
        allb = np.arange(v.nb)
        for b in SHOW_BEH:
            if b in v.beh:
                T = traces(v.beh[b], allb); d['beh'][b] = (mean_rows(T, fm).astype(np.float32), mean_rows(T, rm).astype(np.float32), mean_rows(T, v.sacc).astype(np.float32))
        if mode == 'full':
            pred, r2 = behaviour_only_prediction(v); Tp = traces(pred, allb)
            d['behonly'] = np.nanmean(Tp[fm] - Tp[rm], 0).astype(np.float32); d['r2'] = r2
            b = movement_bursts(v)
            bb = matched_once(v, M, F, ok, b, np.r_[v.sacc_all, b], adjust=True) if len(b) >= MIN_EVENTS else None
            if bb is not None:
                T = traces(v.beh['body_all'], allb)
                d['burst'] = dict(n=bb['n'], n_focal=bb['n_focal'], obs=bb['diff'].astype(np.float32), adj=bb['adj'].astype(np.float32), unmatched=mean_rows(M, b).astype(np.float32),
                                  body=(mean_rows(T, bb['fm']).astype(np.float32), mean_rows(T, bb['rm']).astype(np.float32)))
        out[mode] = d
    return out


def run(name):
    t0 = time.time()
    v = V(name); M = traces(v.P, np.arange(v.nb)).astype(np.float32)
    out = dict(name=name, animal=animal_of(name), tau=TAU_K * DT, n_sig=v.n_sig, sd_P=v.sd_P, minutes=v.R.S.dur / 60, n_sacc=int(len(v.sacc)), n_sacc_all=int(len(v.sacc_all)), has_loco='loco' in v.beh)
    groups = states(v)
    out['groups'] = event_groups(v, M, groups)
    out['match'] = matched_analysis(v, M, groups)
    pickle.dump(out, open(os.path.join(CDIR, name + '.pkl'), 'wb'))
    m = out['match']['full']
    print('%s  saccades %d | whisk on/off %d/%d | pupil dil/same %d/%d | matched %s | bursts %s | %.0f s' % (name[6:], out['n_sacc'], out['groups']['whisk_on']['n'], out['groups']['whisk_off']['n'],
          out['groups']['pupil_dil']['n'], out['groups']['pupil_same']['n'], '-' if m is None else '%d/%d' % (m['n'], m['n_focal']),
          '-' if m is None or 'burst' not in m else '%d/%d' % (m['burst']['n'], m['burst']['n_focal']), time.time() - t0), flush=True)


if __name__ == '__main__':
    import concurrent.futures as cf
    names = sys.argv[1:] or valid_recordings()
    if len(names) == 1: run(names[0])
    else:
        with cf.ProcessPoolExecutor(max_workers=int(os.environ.get('NW', 4))) as ex:
            for n, f in [(n, ex.submit(run, n)) for n in names]:
                try: f.result()
                except Exception as e: print('FAILED', n, e); traceback.print_exc()
    print('SV_DONE')
