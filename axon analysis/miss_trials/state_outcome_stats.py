"""Does the arousal state BEFORE the square predict hit vs ignore?  (user 2026-12-17: arousal only; brainstorm ideas 1 + 2)

    miniforge3\\python.exe -B state_outcome_stats.py       (needs plots/miss_trials/state_outcome.mat from state_outcome_export.m)  -> state_outcome_results.json + printed numbers

hit    = lick inside the lick window (the task's rule)         ignore = no lick at all on..off the square (mistimed misses left out)
state  = mean of the session-z trace in a window BEFORE the onset (primary -5..-0.5 s; absolute level, nothing baseline-subtracted)
         arousal streams: pupil (diameter), pad (face pad motion), whisk, loco (ball, where usable); control streams: noise-like ROIs; reference only: jaw, lick (the act itself)
1  stratified AUC (only hit/ignore pairs from the SAME recording, so base rates and recording differences cannot enter): P(state of a hit > state of an ignore); label shuffles within recording
   time-resolved version in 1 s bins; cross-validated logistic model (recording intercepts) behaviour vs behaviour + axons
2  P(hit) in five bins of the state (bins from each recording's own ranks), quadratic term for an inverted U
"""
import os, json, sys, warnings
import numpy as np
import scipy.io as sio
from scipy.stats import rankdata
from sklearn.linear_model import LogisticRegression
warnings.filterwarnings('ignore')
ADIR = r'c:\Users\rbondarenko\projects\2P_Scripts\axon analysis\plots\miss_trials'
NPERM, NBOOT = 5000, 2000
rng = np.random.default_rng(1)

# ---------------------------------------------------------------------------------------------------------------- data
raw = sio.loadmat(os.path.join(ADIR, 'state_outcome.mat'), squeeze_me=True, struct_as_record=False)['OUT']
STREAMS = ['pupil', 'pad', 'whisk', 'loco', 'axon', 'noise', 'jaw', 'lick']      # + 'axon_cm' (derived below)
RECS = []
for key in raw._fieldnames:
    S = getattr(raw, key)
    r = dict(key=key, short=str(S.short), rel=np.asarray(S.rel, float), outcome=np.asarray(S.outcome).astype(int), imaged=np.asarray(S.imaged).astype(bool), lvl=np.asarray(S.lvl, float),
             sub=np.asarray(S.sub).astype(int), npre=np.asarray(S.n_lick_pre5, float), loco_ok=bool(S.loco_ok), n_noise=int(S.n_noise), tr={}, fin={})
    for s in STREAMS:
        r['tr'][s] = np.asarray(getattr(S, 'tr_' + s), float); r['fin'][s] = float(getattr(S, 'fin_' + s))
    r['use'] = r['imaged'] & np.isin(r['outcome'], [1, 2])
    RECS.append(r)
# axon_cm = axon population with the common mode removed: per recording one coefficient from regressing the pre-onset window mean (-5..-0.5 s) of the axons on that of the noise-like ROIs
# (all imaged trials, outcome not used); the same coefficient is applied to the whole trace.  Planned control: the pre-onset axon level is mostly common mode (r 0.4-0.95 with the noise-like ROIs).
for r in RECS:
    r['cm_beta'] = np.nan
    rel = r['rel']; m = (rel >= -5 - 1e-9) & (rel < -0.5 - 1e-9)
    xa = np.nanmean(r['tr']['axon'][:, m], 1) if np.isfinite(r['tr']['axon'][:, m]).any() else None
    xn = np.nanmean(r['tr']['noise'][:, m], 1) if np.isfinite(r['tr']['noise'][:, m]).any() else None
    r['tr']['axon_cm'] = r['tr']['axon'].copy(); r['fin']['axon_cm'] = r['fin']['axon']
    if xa is not None and xn is not None:
        ok = r['imaged'] & np.isfinite(xa) & np.isfinite(xn)
        if ok.sum() > 10 and xn[ok].std() > 0:
            b = np.cov(xa[ok], xn[ok])[0, 1] / xn[ok].var(ddof=1); r['cm_beta'] = float(b)
            r['tr']['axon_cm'] = r['tr']['axon'] - b * np.nan_to_num(r['tr']['noise'], nan=0.0) * np.isfinite(r['tr']['noise'])
STREAMS = STREAMS + ['axon_cm']
print('recordings:', [(r['short'], int((r['use'] & (r['outcome'] == 1)).sum()), int((r['use'] & (r['outcome'] == 2)).sum())) for r in RECS])

def feat(r, s, win):
    rel = r['rel']; m = (rel >= win[0] - 1e-9) & (rel < win[1] - 1e-9)
    V = r['tr'][s][:, m]; fin = np.isfinite(V); cnt = fin.sum(1)
    tot = np.where(fin, V, 0).sum(1)
    return np.where(cnt >= 0.6 * m.sum(), tot / np.maximum(cnt, 1), np.nan)

def stream_ok(r, s):
    if s == 'whisk' and r['short'].startswith('RB23'): return False         # RB23 whisking index is anti-correlated (unreliable, memory 11-19 / 12-02)
    if s == 'loco' and not r['loco_ok']: return False
    if s == 'noise' and r['n_noise'] < 3: return False
    if s == 'axon_cm' and not np.isfinite(r['cm_beta']): return False
    return r['fin'][s] > 0.3

def items_for(s, win, detrend=False, l3=False, recs=None):
    out = []
    for r in (recs or RECS):
        if not stream_ok(r, s): continue
        m = r['use'].copy()
        if l3: m &= r['lvl'] == 3
        x = feat(r, s, win); m &= np.isfinite(x)
        y = (r['outcome'] == 1)[m]; xx = x[m]; sub = r['sub'][m]
        if y.sum() < 3 or (~y).sum() < 3: continue
        if detrend:
            for b in np.unique(sub): xx[sub == b] -= xx[sub == b].mean()
        out.append(dict(name=r['short'], x=xx, y=y, sub=sub, idx=np.where(m)[0]))
    return out

# ----------------------------------------------------------------------------------------------------- stratified AUC
def auc_pair(xh, xi):
    allx = np.concatenate([xh, xi]); rk = rankdata(allx)
    return (rk[:len(xh)].sum() - len(xh) * (len(xh) + 1) / 2) / (len(xh) * len(xi))

def strat_auc(items, nperm=NPERM, nboot=NBOOT, by_sub=False, per_rec=True):
    if not items: return None
    nh = np.array([it['y'].sum() for it in items]); ni = np.array([(~it['y']).sum() for it in items])
    ranks = [rankdata(it['x']) for it in items]
    U = sum(rk[it['y']].sum() - h * (h + 1) / 2 for rk, it, h in zip(ranks, items, nh))
    auc = U / (nh * ni).sum()
    # label shuffles within recording (or within sub-session)
    perm_sum = np.zeros(nperm);
    for rk, it in zip(ranks, items):
        groups = [np.where(it['sub'] == b)[0] for b in np.unique(it['sub'])] if by_sub else [np.arange(len(rk))]
        for g in groups:
            k = int(it['y'][g].sum())
            if k == 0 or k == len(g): perm_sum += rk[g][:k].sum(); continue
            order = np.argsort(rng.random((nperm, len(g))), axis=1)[:, :k]
            perm_sum += rk[g][order].sum(1)
    perm_auc = (perm_sum - (nh * (nh + 1) / 2).sum()) / (nh * ni).sum()
    p = (1 + np.sum(np.abs(perm_auc - 0.5) >= abs(auc - 0.5) - 1e-12)) / (nperm + 1)
    # stratified bootstrap (within recording and outcome)
    bs = np.zeros(nboot)
    for b in range(nboot):
        u = 0.0
        for it in items:
            xh = it['x'][it['y']]; xi = it['x'][~it['y']]
            u += auc_pair(rng.choice(xh, len(xh)), rng.choice(xi, len(xi))) * len(xh) * len(xi)
        bs[b] = u / (nh * ni).sum()
    res = dict(auc=float(auc), p=float(p), lo=float(np.percentile(bs, 2.5)), hi=float(np.percentile(bs, 97.5)), n_hit=int(nh.sum()), n_ign=int(ni.sum()), n_rec=len(items))
    if per_rec:
        res['rec'] = []
        for it in items:
            xh = it['x'][it['y']]; xi = it['x'][~it['y']]
            a = auc_pair(xh, xi); rk = rankdata(it['x']); h = len(xh)
            pp = np.array([rk[rng.permutation(len(rk))[:h]].sum() for _ in range(2000)]); pa = (pp - h * (h + 1) / 2) / (h * len(xi))
            res['rec'].append(dict(name=it['name'], auc=float(a), p=float((1 + np.sum(np.abs(pa - 0.5) >= abs(a - 0.5) - 1e-12)) / 2001), n_hit=int(h), n_ign=int(len(xi))))
    return res

def fmt(r):
    return 'AUC %.3f [%.3f, %.3f] p %.4f (hit %d / ignore %d, %d rec)' % (r['auc'], r['lo'], r['hi'], r['p'], r['n_hit'], r['n_ign'], r['n_rec']) if r else 'n/a'

RES = {}
WIN = (-5.0, -0.5)
print('\n================ 1a  state before the square, AUC = P(state of a hit > state of an ignore), window %g..%g s ================' % WIN)
RES['auc'] = {}
for s in STREAMS:
    r = strat_auc(items_for(s, WIN)); RES['auc'][s] = r
    print('%-6s %s' % (s, fmt(r)))
    if r:
        print('       per recording: ' + ' | '.join('%s %.2f%s' % (q['name'].replace('RB24 ', '').replace('RB23 ', 'RB23 '), q['auc'], '*' if q['p'] < 0.05 else '') for q in r['rec']))

print('\n---- sensitivity (pupil, pad, whisk, axon, noise) ----')
RES['sens'] = {}
for label, kw in [('window -2..-0.5', dict(win=(-2.0, -0.5))), ('window -8..-0.5', dict(win=(-8.0, -0.5))), ('detrended per sub-session, shuffles within sub-session', dict(win=WIN, detrend=True, by_sub=True)),
                  ('level-3 trials only (no free pump)', dict(win=WIN, l3=True)), ('three early recordings (1540, 1423, 1520)', dict(win=WIN, rec3=True)), ('later five recordings', dict(win=WIN, late5=True))]:
    RES['sens'][label] = {}
    for s in ['pupil', 'pad', 'whisk', 'axon', 'axon_cm', 'noise']:
        kw2 = dict(kw); recs = None
        if kw2.pop('rec3', False): recs = RECS[:3]
        if kw2.pop('late5', False): recs = RECS[3:]
        by_sub = kw2.pop('by_sub', False)
        r = strat_auc(items_for(s, recs=recs, **kw2), by_sub=by_sub, per_rec=False, nboot=500, nperm=2000); RES['sens'][label][s] = r
        print('%-55s %-6s %s' % (label, s, fmt(r)))

# ------------------------------------------------------------------------------------------------ time-resolved AUC
print('\n================ 1b  AUC in 1 s bins relative to the onset (bins after 0 contain the lick) ================')
edges = np.arange(-8, 4, 1.0)
RES['time'] = {'edges': edges.tolist(), 'auc': {}}
for s in ['pupil', 'pad', 'whisk', 'axon', 'axon_cm', 'noise', 'jaw', 'lick']:
    row = []
    for a in edges:
        r = strat_auc(items_for(s, (a, a + 1.0)), nperm=300, nboot=300, per_rec=False)
        row.append(None if r is None else dict(auc=r['auc'], lo=r['lo'], hi=r['hi'], p=r['p']))
    RES['time']['auc'][s] = row
    print('%-6s ' % s + ' '.join('%5.2f' % (q['auc'] if q else np.nan) for q in row))
print('bins  ' + ' '.join('%5g' % a for a in edges))

# ------------------------------------------------------------------------------------------------ cross-validated model
print('\n================ 1c  cross-validated logistic model (recording intercepts), CV stratified AUC ================')
def design(cols, win=WIN, recs=None):
    """rows = hit/ignore trials of all recordings; columns = within-recording z of the window means; missing stream in a recording -> 0 (its recording mean)"""
    recs = recs or RECS; X, Y, R, T = [], [], [], []
    for ri, r in enumerate(recs):
        m = r['use']; y = (r['outcome'] == 1)[m]
        cols_ = []
        for c in cols:
            if c == 'npre': v = r['npre'][m]
            elif stream_ok(r, c): v = feat(r, c, win)[m]
            else: v = np.zeros(m.sum())
            v = np.where(np.isfinite(v), v, np.nanmean(v) if np.isfinite(v).any() else 0.0)
            sd = v.std()
            cols_.append((v - v.mean()) / sd if sd > 0 else np.zeros_like(v))
        X.append(np.column_stack(cols_) if cols_ else np.zeros((m.sum(), 0))); Y.append(y); R.append(np.full(m.sum(), ri)); T.append(np.where(m)[0])
    return np.vstack(X), np.concatenate(Y).astype(int), np.concatenate(R), np.concatenate(T)

def cv_auc(X, y, R, C=0.3, nrep=10, seed=0):
    nr = R.max() + 1; Xi = np.hstack([X, np.eye(nr)[R]]); pred = np.zeros(len(y)); rs = np.random.default_rng(seed)
    for rep in range(nrep):
        fold = np.zeros(len(y), int)
        for ri in range(nr):
            for cls in (0, 1):
                ix = np.where((R == ri) & (y == cls))[0]; rs.shuffle(ix); fold[ix] = np.arange(len(ix)) % 5
        for f in range(5):
            tr, te = fold != f, fold == f
            mdl = LogisticRegression(C=C, max_iter=500).fit(Xi[tr], y[tr])
            pred[te] += mdl.decision_function(Xi[te])
    pred /= nrep
    nh = 0; U = 0.0
    for ri in range(nr):
        m = R == ri; yh, yi = pred[m & (y == 1)], pred[m & (y == 0)]
        if len(yh) < 2 or len(yi) < 2: continue
        U += auc_pair(yh, yi) * len(yh) * len(yi); nh += len(yh) * len(yi)
    return U / nh

MODELS = {'behaviour (pupil + pad + whisk)': ['pupil', 'pad', 'whisk'], 'axons only': ['axon'], 'behaviour + axons': ['pupil', 'pad', 'whisk', 'axon'],
          'behaviour + axons, common mode removed': ['pupil', 'pad', 'whisk', 'axon_cm'], 'axons only, common mode removed': ['axon_cm'],
          'behaviour + noise-like ROIs (control)': ['pupil', 'pad', 'whisk', 'noise'], 'behaviour + licks before the onset': ['pupil', 'pad', 'whisk', 'npre'],
          'pupil only': ['pupil'], 'pad only': ['pad'], 'whisk only': ['whisk']}
RES['model'] = {}
for name, cols in MODELS.items():
    X, y, R, _ = design(cols); a = cv_auc(X, y, R); RES['model'][name] = dict(auc=float(a), cols=cols)
    print('%-42s CV AUC %.3f  (%d trials)' % (name, a, len(y)))
# does the axon add to behaviour?  shuffle the axon column within recording (refit each time)
X0, y0, R0, _ = design(['pupil', 'pad', 'whisk', 'axon'])
base = cv_auc(X0[:, :3], y0, R0, nrep=4); full = cv_auc(X0, y0, R0, nrep=4); d_obs = full - base
nd = np.zeros(300)
for k in range(300):
    Xp = X0.copy()
    for ri in np.unique(R0):
        ix = np.where(R0 == ri)[0]; Xp[ix, 3] = X0[rng.permutation(ix), 3]
    nd[k] = cv_auc(Xp, y0, R0, nrep=4) - base
RES['axon_added'] = dict(base=float(base), full=float(full), delta=float(d_obs), p=float((1 + np.sum(nd >= d_obs)) / 301), null_mean=float(nd.mean()), null_hi=float(np.percentile(nd, 95)))
print('axons added to behaviour: CV AUC %.3f -> %.3f (delta %+.3f, shuffled-axon null mean %+.3f, 95th %+.3f, one-sided p %.3f)' % (base, full, d_obs, nd.mean(), np.percentile(nd, 95), RES['axon_added']['p']))

# ------------------------------------------------------------------------------------------- 2  P(hit) against the state
print('\n================ 2  P(hit) in five state bins (bins from each recording\'s own ranks; pooled hit rate per bin) ================')
def wilson(k, n, z=1.96):
    if n == 0: return (np.nan, np.nan)
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (c - h, c + h)

def fit_quad(z, y, Rr, perm=None):
    nr = Rr.max() + 1; Xi = np.column_stack([z, z * z, np.eye(nr)[Rr]])
    mdl = LogisticRegression(C=1e4, max_iter=1000, fit_intercept=False).fit(Xi, y)
    return mdl.coef_[0][0], mdl.coef_[0][1]

RES['bins'] = {}
NB = 5
for s in ['pupil', 'pad', 'whisk', 'loco', 'axon', 'axon_cm', 'noise']:
    its = items_for(s, WIN)
    if not its: continue
    z, y, Rr, bn = [], [], [], []
    for ri, it in enumerate(its):
        x = it['x']; zz = (x - x.mean()) / x.std(); rk = rankdata(x) - 0.5
        z.append(zz); y.append(it['y']); Rr.append(np.full(len(x), ri)); bn.append(np.minimum((NB * rk / len(x)).astype(int), NB - 1))
    z = np.concatenate(z); y = np.concatenate(y).astype(int); Rr = np.concatenate(Rr); bn = np.concatenate(bn)
    rows = []
    for b in range(NB):
        m = bn == b; k, n_ = int(y[m].sum()), int(m.sum()); lo, hi = wilson(k, n_)
        rows.append(dict(bin=b, n=n_, hit=k, rate=k / n_, lo=lo, hi=hi, z_mean=float(z[m].mean())))
    lin, quad = fit_quad(z, y, Rr)
    nq = np.zeros(1000); nl = np.zeros(1000)
    for k_ in range(1000):
        yp = y.copy()
        for ri in np.unique(Rr):
            ix = np.where(Rr == ri)[0]; yp[ix] = y[rng.permutation(ix)]
        nl[k_], nq[k_] = fit_quad(z, yp, Rr)
    pq = (1 + np.sum(np.abs(nq) >= abs(quad))) / 1001; pl = (1 + np.sum(np.abs(nl) >= abs(lin))) / 1001
    # outer two bins against the three middle bins
    outer = (bn == 0) | (bn == NB - 1); ho = y[outer].mean(); hm = y[~outer].mean()
    RES['bins'][s] = dict(rows=rows, lin=float(lin), quad=float(quad), p_lin=float(pl), p_quad=float(pq), outer=float(ho), middle=float(hm), n=int(len(y)))
    print('%-6s hit rate by bin (low -> high state): ' % s + '  '.join('%.2f (%d/%d)' % (q['rate'], q['hit'], q['n']) for q in rows) +
          ' | linear coef %+.2f (p %.3f), quadratic %+.2f (p %.3f) | outer bins %.2f vs middle %.2f' % (lin, pl, quad, pq, ho, hm))

# does the common-mode-free axon add to behaviour?
X0, y0, R0, _ = design(['pupil', 'pad', 'whisk', 'axon_cm'])
base = cv_auc(X0[:, :3], y0, R0, nrep=4); full = cv_auc(X0, y0, R0, nrep=4); d_obs = full - base
nd = np.zeros(300)
for k in range(300):
    Xp = X0.copy()
    for ri in np.unique(R0):
        ix = np.where(R0 == ri)[0]; Xp[ix, 3] = X0[rng.permutation(ix), 3]
    nd[k] = cv_auc(Xp, y0, R0, nrep=4) - base
RES['axon_cm_added'] = dict(base=float(base), full=float(full), delta=float(d_obs), p=float((1 + np.sum(nd >= d_obs)) / 301), null_mean=float(nd.mean()), null_hi=float(np.percentile(nd, 95)))
print('common-mode-free axons added to behaviour: CV AUC %.3f -> %.3f (delta %+.3f, null mean %+.3f, 95th %+.3f, one-sided p %.3f)' % (base, full, d_obs, nd.mean(), np.percentile(nd, 95), RES['axon_cm_added']['p']))

# how well do the pre-onset axons follow the arousal streams across ALL imaged trials of a recording?
print('\n================ does the pre-onset axon level follow the arousal state?  Pearson r across all imaged trials (window -5..-0.5 s) ================')
RES['axon_follows'] = {}
def rr(a, b, m):
    m = m & np.isfinite(a) & np.isfinite(b)
    return float(np.corrcoef(a[m], b[m])[0, 1]) if m.sum() > 10 and np.std(a[m]) > 0 and np.std(b[m]) > 0 else np.nan
for r in RECS:
    d = {}
    for ax in ['axon', 'axon_cm']:
        xa = feat(r, ax, WIN)
        d[ax] = {s: rr(xa, feat(r, s, WIN), r['imaged']) for s in ['pupil', 'pad', 'whisk', 'noise'] if stream_ok(r, s)}
    RES['axon_follows'][r['short']] = dict(r=d, beta=r['cm_beta'])
    print('%-16s beta %.2f | axon vs %s | common-mode-free axon vs %s' % (r['short'], r['cm_beta'], ' '.join('%s %+.2f' % kv for kv in d['axon'].items()), ' '.join('%s %+.2f' % kv for kv in d['axon_cm'].items())))

json.dump(RES, open(os.path.join(ADIR, 'state_outcome_results.json'), 'w'), indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o))
print('\nsaved state_outcome_results.json')
