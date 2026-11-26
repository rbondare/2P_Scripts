"""Pupil dilations: which pupil signal predicts the LC-axon mean, and does one rule fit all dilations?

Rules fixed on 2026-11-25 BEFORE looking at results (agreed with the user: dilations split by size at dilation start, spontaneous periods only,
a split must predict >= 10 % better than the pooled model).

Data     5 Hz grid; axon = mean best dF/F of the signal-like ROIs; pupil = diameter, % of p99.5, 0.2 s median (pupil_events.trace).
         Spontaneous bins = clean_mask() (the 'spontaneous' rules of pupil_events.label); a bin is used only if the whole pupil window t-1 .. t+5 s is clean.
         The SAME Gaussian high-pass (half amplitude at a period of 120 s, baseline from spontaneous samples only) on axon and pupil.
Score    held-out R2: 5 contiguous folds, 30 s gaps, ridge penalty chosen inside the training folds; R2 against the training mean.
Step 1   size | signed rate | dilation only (positive rate) | size + dilation: ONE pupil value each; lag AND smoothing (0, 0.5, 1, 2 s) chosen on
         the training data, so that the noisier rate of change is not at a disadvantage
         full = size, dilation and constriction filters over -1 .. +5 s (pupil after axons)
Step 2   dilation response = presence, pupil rise since the start and rate during a detected dilation, each over -1 .. +5 s in 1 s steps
         one rule   = full + ONE dilation response for all detected spontaneous dilations together
         split      = full + one dilation response per class (start size: thirds within block type | duration: 0.5-2 / 2-10 / > 10 s)
         gain       = split minus one rule (both know where the detected dilations are, only the split knows their class)
         chance     = 500 axon series simulated from the one-rule model (its prediction + its residuals, sign-flipped in 30 s blocks, which keeps
                      when the axons are noisy) and scored the same way with the REAL labels = the gain to expect if one rule were true
Step 3   coherence and phase per frequency band (positive phase = axons lead the pupil)
Step 4   simulation: one-rule prediction + shifted residual + a known class difference -> how often does the test above find it?
"""
import os, sys, pickle, zlib
import numpy as np
from scipy.signal import butter, sosfiltfilt, hilbert
from scipy.stats import rankdata

HERE = os.path.dirname(os.path.abspath(__file__)); AX = os.path.dirname(HERE)
for _d in ('rb24_recordings', 'recording_figures', 'paper_figures', 'cross_session'): sys.path.insert(0, os.path.join(AX, _d))
sys.path.insert(0, HERE)
import rb24_common as rc
from rb24_common import xc
import pupil_events as pe

DT = xc.DT
CACHE = r'C:\Users\rbondarenko\2P_cache\pupil_models'
LAGS = np.arange(-5, 26)                          # bins: pupil at t + LAGS*DT against the axons at t  (-1 .. +5 s)
NL = len(LAGS)
CGROUPS = np.array_split(np.arange(NL), 6)        # time resolution of the dilation responses of step 2 (about 1 s)
HP_S = 120.0
SMOOTH_S = (0.0, 0.5, 1.0, 2.0)                   # Gaussian smoothing of the pupil a single-value predictor may choose
ATOM = 50                                         # bins (10 s): unit of the folds and of the sufficient statistics
N_OUT, N_IN, GAP_S = 5, 4, 30.0
BLOCK_S = 30.0                                    # block length of the residual sign flips (chance level of step 2)
ALPHAS = np.logspace(-5, 1, 13)                   # ridge penalty / number of training samples, on standardised predictors
BANDS = ((0.01, 0.03), (0.03, 0.1), (0.1, 0.4), (0.4, 1.0))
MIN_CLEAN_MIN, MIN_DIL, MIN_R2 = 5.0, 30, 0.05
SPLITS = {'start size': ('small start', 'middle start', 'large start'), 'duration': ('0.5-2 s', '2-10 s', '> 10 s')}
DELTAS = (3.0, 5.0, 10.0)                         # minimum rise (% of max) of a dilation; 5 = primary


def mouse(name): return name.replace('Animal', '')[:4]
def seed(*parts): return zlib.crc32('|'.join(map(str, parts)).encode())


# ------------------------------------------------------------------ data
def clean_mask(X, t):
    """True where the pupil is 'spontaneous' at time t: same rules as pupil_events.label"""
    on, key, span, bkey = pe.stimuli(X); t = np.asarray(t, float); ok = np.ones(t.shape, bool)
    for o, k in zip(on, key):
        if not np.isfinite(o): continue
        d = t - o
        if k == 'flash': ok &= ~((d >= 0) & (d <= 11))
        elif k == 'fff': ok &= ~((d >= 0) & (d <= 32))
        if k in pe.LOCKED_KEYS: ok &= ~((d >= -0.2) & (d <= 6))
    if len(span):
        for e in span[np.isfinite(span).all(1)].ravel(): ok &= ~((t - e >= -0.5) & (t - e <= 11))
        for k, (a, b) in zip(bkey, span):
            if k.startswith('other'): ok &= ~((t >= a) & (t <= b))
    return ok


def load(name, force=False):
    """everything the test needs from one recording (cached outside the repo)"""
    os.makedirs(CACHE, exist_ok=True); f = os.path.join(CACHE, name + '.pkl')
    if os.path.exists(f) and not force:
        return pickle.load(open(f, 'rb'))
    S = rc.Sess(name, with_rejected=True, verbose=False); X = S.X
    tr = pe.trace(X)
    p = xc.bin_rows(tr['t'], tr['s'], S.edges)[0].astype(float)
    events = {}
    for d in DELTAS:
        ev = pe.label(pe.detect(tr, delta=d), X, tr)
        events[d] = {k: np.array([e[k] for e in ev]) for k in ('t', 't_peak', 'pre', 'rise', 'dur', 'cls', 'cond')}
    D = dict(name=name, t=S.t.copy(), edges=S.edges.copy(), p=p, y=np.asarray(S.population('sig'), float), roi=np.asarray(S.dff[S.sig], np.float32),
             rej=None if S.rej is None or len(S.rej['dff']) < 10 else np.nanmean(S.rej['dff'], 0).astype(float),
             face=np.asarray(S.beh['face'], float) if 'face' in S.beh else None,
             shift=np.asarray(S.beh['shift'], float) if 'shift' in S.beh else None,
             clean=clean_mask(X, S.t), events=events, n_sig=int(S.sig.sum()))
    pickle.dump(D, open(f, 'wb'))
    return D


# ------------------------------------------------------------------ signals and usable bins
def hp(x, period_s=HP_S, mask=None):
    """Gaussian high-pass with half amplitude at `period_s` (None = only remove the mean); the baseline comes from the samples in `mask`; NaN stay NaN"""
    x = np.asarray(x, float); xm = x if mask is None else np.where(mask, x, np.nan)
    if period_s is None: return x - np.nanmean(xm)
    out = x - xc.nsmooth(xm, 0.1874 * period_s / DT)
    out[~np.isfinite(x)] = np.nan
    return out


def base_mask(D, p, y):
    """the samples every filter is computed from: spontaneous, with pupil and axon data"""
    return D['clean'] & np.isfinite(p) & np.isfinite(y)


def pupil_features(p, period_s=HP_S, mask=None, smooth_s=0.0):
    s = hp(p, period_s, mask)
    if smooth_s > 0:
        sm = xc.nsmooth(s if mask is None else np.where(mask, s, np.nan), smooth_s / DT); sm[~np.isfinite(s)] = np.nan; s = sm
    r = np.gradient(s) / DT
    return dict(size=s, rate=r, dil=np.where(np.isfinite(r), np.maximum(r, 0), np.nan), con=np.where(np.isfinite(r), np.minimum(r, 0), np.nan))


def usable(clean, F, *series):
    """indices of the bins whose whole pupil window is clean and finite and whose `series` (axon, regressors) are finite"""
    bad = ~clean | ~np.isfinite(F['size']) | ~np.isfinite(F['rate'])
    n = len(bad); cum = np.r_[0, np.cumsum(bad)]
    i = np.arange(-LAGS[0], n - LAGS[-1])
    ok = (cum[i + LAGS[-1] + 1] - cum[i + LAGS[0]]) == 0
    for s in series: ok &= np.isfinite(s[i])
    return i[ok]


def lagmat(x, idx): return x[idx[:, None] + LAGS[None, :]]


# ------------------------------------------------------------------ folds, sufficient statistics, ridge and best-subset
class Folds:
    def __init__(self, idx):
        a = idx // ATOM
        self.atoms, self.row_atom, self.count = np.unique(a, return_inverse=True, return_counts=True)
        self.rows = [np.where(self.row_atom == k)[0] for k in range(len(self.atoms))]
        self.t0 = self.atoms * ATOM * DT; self.t1 = self.t0 + ATOM * DT
        every = np.arange(len(self.atoms))
        self.outer = []
        for tr, te in self._split(every, N_OUT):
            self.outer.append((tr, te, self._split(tr, N_IN)))

    def _split(self, members, k):
        c = self.count[members].astype(float); pos = (np.cumsum(c) - c / 2) / c.sum()
        group = np.minimum((pos * k).astype(int), k - 1); out = []
        for g in range(k):
            te = members[group == g]
            if len(te) == 0: continue
            lo, hi = self.t0[te].min() - GAP_S, self.t1[te].max() + GAP_S
            tr = members[(group != g) & ~((self.t1[members] > lo) & (self.t0[members] < hi))]
            if len(tr): out.append((tr, te))
        return out


class Design:
    """sufficient statistics of one design matrix, kept as running sums over the atoms (time order); everything is fitted and scored from them"""

    def __init__(self, X, folds):
        self.folds = folds; self.X = X; p = X.shape[1]; na = len(folds.atoms)
        self.cn = np.r_[0.0, np.cumsum(folds.count)]; self.csx = np.zeros((na + 1, p)); self.cG = np.zeros((na + 1, p, p))
        for k, r in enumerate(folds.rows):
            Xa = X[r]; self.csx[k + 1] = self.csx[k] + Xa.sum(0); self.cG[k + 1] = self.cG[k] + Xa.T @ Xa
        self._eig = {}; self._cov = {}

    @staticmethod
    def total(C, atoms):
        """sum over the (sorted) atom numbers, from the running sums C: one subtraction per contiguous stretch"""
        cut = np.where(np.diff(atoms) != 1)[0]
        return (C[np.r_[atoms[cut], atoms[-1]] + 1] - C[np.r_[atoms[0], atoms[cut + 1]]]).sum(0)

    def y_stats(self, Y):
        """running sums for one axon series (1D) or many at once (rows x K)"""
        Y = Y[:, None] if Y.ndim == 1 else Y
        na = len(self.folds.atoms); K = Y.shape[1]; csy = np.zeros((na + 1, K)); cyy = np.zeros((na + 1, K)); cXy = np.zeros((na + 1, self.X.shape[1], K))
        for k, r in enumerate(self.folds.rows):
            Ya = Y[r]; csy[k + 1] = csy[k] + Ya.sum(0); cyy[k + 1] = cyy[k] + (Ya ** 2).sum(0); cXy[k + 1] = cXy[k] + self.X[r].T @ Ya
        return csy, cyy, cXy

    def cov(self, key, atoms):
        """n, mean, centred covariance, sum and raw cross-products of the predictors over `atoms`"""
        if key not in self._cov:
            n = self.total(self.cn, atoms); sx = self.total(self.csx, atoms); G = self.total(self.cG, atoms); mx = sx / n
            self._cov[key] = (n, mx, G - n * np.outer(mx, mx), sx, G)
        return self._cov[key]

    def eig(self, key, atoms):
        if key not in self._eig:
            n, _, C = self.cov(key, atoms)[:3]
            sd = np.sqrt(np.maximum(np.diag(C), 0) / n); sd[sd < 1e-12] = 1.0
            w, V = np.linalg.eigh(C / np.outer(sd, sd))
            self._eig[key] = (sd, np.maximum(w, 0), V)
        return self._eig[key]

    def fit_terms(self, key, atoms, ys):
        n, mx = self.cov(key, atoms)[:2]; sd, w, V = self.eig(key, atoms)
        my = self.total(ys[0], atoms) / n; c = (self.total(ys[2], atoms) - n * np.outer(mx, my)) / sd[:, None]
        return n, mx, my, sd, w, V, V.T @ c

    @staticmethod
    def coefs(fit, alpha):
        """ridge coefficients (p x K) and intercepts; alpha = one value, or one per series"""
        n, mx, my, sd, w, V, Vc = fit
        B = (V @ (Vc / (w[:, None] + n * alpha))) / sd[:, None]
        return B, my - mx @ B

    def sse(self, key, atoms, ys, B, b0):
        """squared error on `atoms`, one value per series"""
        n, _, _, sx, G = self.cov(key, atoms)
        sy = self.total(ys[0], atoms); yy = self.total(ys[1], atoms); Xy = self.total(ys[2], atoms)
        return yy - 2 * b0 * sy - 2 * (Xy * B).sum(0) + n * b0 ** 2 + 2 * b0 * (sx @ B) + ((G @ B) * B).sum(0)

    def sst(self, key, atoms, ys, my):
        """squared error of 'predict the training mean' on `atoms`"""
        n = self.cov(key, atoms)[0]
        return self.total(ys[1], atoms) - 2 * my * self.total(ys[0], atoms) + n * my ** 2

    def ridge_cv_many(self, ys, pred=None):
        """held-out R2 per series and the penalty chosen in every outer fold (folds x K).  pred (rows) gets the held-out predictions of the first series"""
        K = ys[0].shape[1]; sse = np.zeros(K); sst = np.zeros(K); chosen = []
        for i, (tr, te, inner) in enumerate(self.folds.outer):
            err = np.zeros((len(ALPHAS), K))
            for j, (itr, ite) in enumerate(inner):
                fit = self.fit_terms((i, j), itr, ys)
                for a, alpha in enumerate(ALPHAS):
                    err[a] += self.sse(('t', i, j), ite, ys, *self.coefs(fit, alpha))
            best = ALPHAS[np.argmin(err, 0)]; chosen.append(best)
            fit = self.fit_terms((i,), tr, ys); B, b0 = self.coefs(fit, best)
            if pred is not None:
                rows = np.concatenate([self.folds.rows[k] for k in te]); pred[rows] = self.X[rows] @ B[:, 0] + b0[0]
            sse += self.sse(('t', i), te, ys, B, b0); sst += self.sst(('t', i), te, ys, fit[2])
        return 1 - sse / sst, np.array(chosen)

    def ridge_cv(self, y, pred=None):
        r2, alphas = self.ridge_cv_many(self.y_stats(y), pred)
        return float(r2[0]), alphas[:, 0]

    def fit_all(self, y, alpha):
        fit = self.fit_terms(('all',), np.arange(len(self.folds.atoms)), self.y_stats(y))
        B, b0 = self.coefs(fit, alpha)
        return self.X @ B[:, 0] + b0[0]

    def subset_cv(self, y, groups):
        """held-out R2 when ONE column of every group (one or two groups) is used; the columns are chosen on the training data"""
        ys = self.y_stats(y); sse = sst = 0.0; picks = []
        for i, (tr, te, _) in enumerate(self.folds.outer):
            n, mx, C = self.cov((i,), tr)[:3]; my = self.total(ys[0], tr)[0] / n; c = self.total(ys[2], tr)[:, 0] - n * mx * my; v = np.diag(C)
            J = np.asarray(groups[0])
            if len(groups) == 1:
                cols = [J[int(np.argmax(np.where(v[J] > 1e-12, c[J] ** 2 / np.maximum(v[J], 1e-12), 0)))]]
            else:
                K = np.asarray(groups[1]); Cjk = C[np.ix_(J, K)]
                det = np.outer(v[J], v[K]) - Cjk ** 2
                gain = (np.outer(c[J] ** 2, v[K]) - 2 * np.outer(c[J], c[K]) * Cjk + np.outer(v[J], c[K] ** 2)) / np.where(det > 1e-9 * np.outer(v[J], v[K]), det, np.inf)
                a, b = np.unravel_index(int(np.argmax(gain)), gain.shape); cols = [J[a], K[b]]
            beta = np.linalg.lstsq(C[np.ix_(cols, cols)], c[cols], rcond=None)[0]
            B = np.zeros((len(v), 1)); B[cols, 0] = beta; b0 = np.array([my - mx[cols] @ beta])
            sse += self.sse(('t', i), te, ys, B, b0)[0]; sst += self.sst(('t', i), te, ys, np.array([my]))[0]
            picks.append([int(q) for q in cols])
        return float(1 - sse / sst), picks


# ------------------------------------------------------------------ dilation classes
def event_bins(D, delta):
    """per grid bin: index of the dilation whose rise (start -> peak) contains it, else -1"""
    ev = D['events'][delta]; n = len(D['t']); out = np.full(n, -1)
    for k, (a, b) in enumerate(zip(ev['t'], ev['t_peak'])):
        i0, i1 = np.searchsorted(D['edges'], [a, b], side='right') - 1
        if i1 < 0 or i0 >= n: continue
        out[max(i0, 0):min(i1, n - 1) + 1] = k
    return out


def classes(D, delta, split):
    """class (0..2) of every dilation, -1 = not classified (only spontaneous dilations are classified)"""
    ev = D['events'][delta]; spont = ev['cls'] == 'spontaneous'; lab = np.full(len(spont), -1)
    if split == 'start size':
        for c in np.unique(ev['cond'][spont]) if spont.any() else []:
            m = spont & (ev['cond'] == c)
            lab[m] = np.minimum((3 * (rankdata(ev['pre'][m]) - 0.5) / m.sum()).astype(int), 2)
    else:
        d = ev['dur']
        lab[spont & (d >= 0.5) & (d < 2)] = 0; lab[spont & (d >= 2) & (d <= 10)] = 1; lab[spont & (d > 10)] = 2
    return lab


def event_series(F, ebin, lab, target):
    """during the rises of the dilations with class `target`: presence, pupil rise since the start of that dilation, positive rate (0 elsewhere)"""
    if len(lab) == 0: return np.zeros(len(ebin)), np.zeros(len(ebin)), np.zeros(len(ebin))
    k = np.maximum(ebin, 0); on = (ebin >= 0) & (lab[k] == target)
    u, first = np.unique(ebin, return_index=True); start = np.full(len(lab), np.nan); start[u[u >= 0]] = F['size'][first[u >= 0]]
    rise = np.nan_to_num(np.where(on, F['size'] - start[k], 0.0))
    return on.astype(float), rise, np.nan_to_num(np.where(on, F['dil'], 0.0))


def coarse(x, idx):
    L = lagmat(x, idx)
    return np.stack([L[:, g].mean(1) for g in CGROUPS], 1)


def class_matrix(F, ebin, lab, idx, targets=(0, 1, 2)):
    """the dilation response (3 series x 6 time steps) of every class"""
    return np.concatenate([coarse(x, idx) for c in targets for x in event_series(F, ebin, lab, c)], 1)


def n_events_used(D, delta, lab, idx):
    """classified dilations of every class that have at least one used bin inside their pupil window"""
    ebin = event_bins(D, delta); seen = np.unique(ebin[(idx[:, None] + LAGS[None, :]).ravel()]); seen = seen[seen >= 0]
    return [int((lab[seen] == c).sum()) for c in range(3)]


# ------------------------------------------------------------------ steps 1 and 2
class Problem:
    """one axon series against one pupil series: usable bins, folds, pooled designs"""

    def __init__(self, D, y=None, period_s=HP_S, extra=None, p=None):
        self.D = D; self.period_s = period_s
        self.p_raw = D['p'] if p is None else p
        y_raw = D['y'] if y is None else y
        self.mask = base_mask(D, self.p_raw, y_raw)
        self.F = pupil_features(self.p_raw, period_s, self.mask)
        self.y_full = hp(y_raw, period_s, self.mask)
        self.extra = None if extra is None else np.nan_to_num(hp(extra, period_s, self.mask & np.isfinite(extra)))
        self.idx = usable(D['clean'], self.F, self.y_full)
        self.y = self.y_full[self.idx]
        self.folds = Folds(self.idx)
        self.minutes = len(self.idx) * DT / 60
        self._pooled = None; self._rule = {}

    def block(self, key): return lagmat(self.F[key], self.idx)

    def pooled_X(self):
        parts = [self.block('size'), self.block('dil'), self.block('con')]
        if self.extra is not None: parts.append(lagmat(self.extra, self.idx))
        return np.concatenate(parts, 1)

    def pooled(self):
        if self._pooled is None:
            des = Design(self.pooled_X(), self.folds); r2, alphas = des.ridge_cv(self.y)
            self._pooled = (des, r2, alphas)
        return self._pooled

    def step1(self):
        feats = [pupil_features(self.p_raw, self.period_s, self.mask, s) for s in SMOOTH_S]
        X = np.concatenate([lagmat(F[k], self.idx) for k in ('size', 'rate', 'dil') for F in feats], 1)
        assert np.mean(~np.isfinite(X)) < 0.001, 'smoothed pupil features have gaps inside the used bins'
        des = Design(np.nan_to_num(X), self.folds)
        nb = NL * len(SMOOTH_S)                                                  # columns per signal: every smoothing x every lag
        size, rate, dil = (np.arange(nb) + k * nb for k in range(3))
        out = {}
        for nm, groups in (('size', [size]), ('rate of change', [rate]), ('dilation only', [dil]), ('size + dilation', [size, dil])):
            r2, picks = des.subset_cv(self.y, groups)
            lag = [float(np.median([LAGS[q[g] % NL] for q in picks])) * DT for g in range(len(groups))]
            smooth = [float(np.median([SMOOTH_S[(q[g] % nb) // NL] for q in picks])) for g in range(len(groups))]
            out[nm] = dict(r2=float(r2), lag_s=lag, smooth_s=smooth)
        out['full'] = dict(r2=float(self.pooled()[1]), lag_s=[], smooth_s=[])
        return out

    def split_design(self, lab, delta):
        ebin = event_bins(self.D, delta)
        X = np.concatenate([self.pooled_X(), class_matrix(self.F, ebin, lab, self.idx)], 1)
        return Design(X, self.folds)

    def rule(self, delta):
        """the one-rule model: full + one dilation response for all detected spontaneous dilations -> (design, held-out R2, penalties)"""
        if delta not in self._rule:
            union = np.where(classes(self.D, delta, 'duration') >= 0, 0, -1)
            X = np.concatenate([self.pooled_X(), class_matrix(self.F, event_bins(self.D, delta), union, self.idx, targets=(0,))], 1)
            des = Design(X, self.folds); r2, alphas = des.ridge_cv(self.y)
            self._rule[delta] = (des, float(r2), alphas)
        return self._rule[delta]

    def split_gain(self, split, delta, n_boot, rng):
        """held-out R2 of the split model, its gain over the one-rule model, and the gains to expect if one rule were true"""
        lab = classes(self.D, delta, split); base = self.rule(delta)[1]; mod = self.split_design(lab, delta)
        r2 = mod.ridge_cv(self.y)[0]; gain = r2 - base
        null = null_gains(self, mod, delta, self.y, n_boot, rng)
        return dict(r2_rule=base, r2_split=r2, gain=gain, rel=gain / base if base > 0 else np.nan, null=null.astype(np.float32),
                    null95=float(np.percentile(null, 95)), p=float((1 + (null >= gain).sum()) / (1 + len(null))), n_events=n_events_used(self.D, delta, lab, self.idx))


def gains(rule_mod, split_mod, Y, chunk=250):
    """split minus one-rule held-out R2 for every axon series (column of Y)"""
    out = []
    for i in range(0, Y.shape[1], chunk):
        Yc = Y[:, i:i + chunk]
        out.append(split_mod.ridge_cv_many(split_mod.y_stats(Yc))[0] - rule_mod.ridge_cv_many(rule_mod.y_stats(Yc))[0])
    return np.concatenate(out)


def null_gains(P, split_mod, delta, y, n_boot, rng):
    """gains on axon series simulated from the one-rule model of y: prediction + residuals with their sign flipped in random BLOCK_S blocks"""
    des = P.rule(delta)[0]
    yhat = des.fit_all(y, float(np.median(des.ridge_cv(y)[1]))); res = y - yhat
    _, block = np.unique(P.idx // int(round(BLOCK_S / DT)), return_inverse=True)
    flips = rng.integers(0, 2, (block.max() + 1, n_boot)) * 2.0 - 1.0
    return gains(des, split_mod, yhat[:, None] + res[:, None] * flips[block])


def other_recording_r2(P, donors, rng, n_offset=3):
    """full pooled model fitted with the pupil of OTHER recordings (chance level of 'there is a relation at all')"""
    out = []; n = len(P.D['t'])
    for name, p in donors:
        fin = np.isfinite(p)
        if fin.sum() < 600: continue
        q = np.interp(np.arange(len(p)), np.where(fin)[0], p[fin])
        for _ in range(n_offset):
            s = np.resize(np.roll(q, rng.integers(len(q))), n)
            F = pupil_features(s, P.period_s, P.mask)
            X = np.concatenate([lagmat(F[k], P.idx) for k in ('size', 'dil', 'con')], 1)
            out.append(Design(X, P.folds).ridge_cv(P.y)[0])
    return np.array(out)


def reference_r2(P, series):
    """held-out R2 of the same kind of lagged filter for another behaviour channel (face motion), on the same bins where it exists"""
    x = hp(series, P.period_s, P.mask & np.isfinite(series)); fin = np.isfinite(x)
    if fin[P.idx].mean() < 0.8: return np.nan
    x = np.interp(np.arange(len(x)), np.where(fin)[0], x[fin])
    return float(Design(lagmat(x, P.idx), P.folds).ridge_cv(P.y)[0])


def ceiling(roi, idx, period_s, rng, mask, n_split=20):
    """reliability of the ROI mean from random split halves (Spearman-Brown): rough upper bound of any R2"""
    if len(roi) < 4: return np.nan
    H = np.stack([hp(r, period_s, mask & np.isfinite(r)) for r in roi])[:, idx]
    out = []
    for _ in range(n_split):
        o = rng.permutation(len(H)); a = np.nanmean(H[o[:len(H) // 2]], 0); b = np.nanmean(H[o[len(H) // 2:]], 0)
        r = np.corrcoef(a, b)[0, 1]; out.append(2 * r / (1 + r))
    return float(np.median(out))


# ------------------------------------------------------------------ step 3: timescales without events
SUB = 3                                           # narrow sub-bands per band: over a wide band a fixed time lag cancels the coherence


def sub_bands():
    return [(e[k], e[k + 1]) for e in (np.geomspace(lo, hi, SUB + 1) for lo, hi in BANDS) for k in range(SUB)]


def band_analytic(x, ok):
    """analytic signal of x per sub-band; the bins outside `ok` are bridged linearly BEFORE filtering so that stimulus stretches do not leak in"""
    n = len(x); y = np.interp(np.arange(n), np.where(ok)[0], x[ok])
    return [hilbert(sosfiltfilt(butter(2, band, 'bandpass', fs=1 / DT, output='sos'), y)) for band in sub_bands()]


def coherency(za, zp, use):
    return np.sum(za[use] * np.conj(zp[use])) / np.sqrt(np.sum(np.abs(za[use]) ** 2) * np.sum(np.abs(zp[use]) ** 2))


def step3(D, donors, rng, n_offset=3):
    """per band: mean coherence of its sub-bands (chance = pupil of other recordings) and the phase of its middle sub-band"""
    y, p = D['y'], D['p']; use = D['clean'] & np.isfinite(y) & np.isfinite(p); n = len(y)
    Za = band_analytic(y, use); Zp = band_analytic(p, use)
    obs = np.array([coherency(a, b, use) for a, b in zip(Za, Zp)]).reshape(len(BANDS), SUB)
    null = []
    for name, q in donors:
        fin = np.isfinite(q)
        if fin.sum() < 600: continue
        q = np.interp(np.arange(len(q)), np.where(fin)[0], q[fin])
        for _ in range(n_offset):
            Zq = band_analytic(np.resize(np.roll(q, rng.integers(len(q))), n), use)
            null.append(np.abs([coherency(a, b, use) for a, b in zip(Za, Zq)]).reshape(len(BANDS), SUB).mean(1))
    null95 = np.percentile(np.array(null), 95, axis=0) if null else np.full(len(BANDS), np.nan)
    out = []
    for k, ((lo, hi), q) in enumerate(zip(BANDS, null95)):
        a, b = sub_bands()[k * SUB + SUB // 2]; f = float(np.sqrt(a * b)); ph = float(np.angle(obs[k, SUB // 2]))
        out.append(dict(band=(lo, hi), coh=float(np.abs(obs[k]).mean()), null95=float(q), f=f, phase_deg=float(np.degrees(ph)), lead_s=float(ph / (2 * np.pi * f))))
    return out


# ------------------------------------------------------------------ pictures: around the dilation starts
ALIGN = np.arange(-15, 76)                        # bins: -3 .. +15 s around the dilation start
RESP_WIN = (-1.0, 1.5)


def aligned(D, x, delta=5.0):
    """x (on the grid, NaN where not used) around every spontaneous dilation start -> (dilation numbers, time, events x time)"""
    ev = D['events'][delta]; n = len(x)
    sp = np.where(ev['cls'] == 'spontaneous')[0]
    i0 = np.searchsorted(D['edges'], ev['t'][sp], side='right') - 1
    keep = (i0 >= 0) & (i0 < n); sp, i0 = sp[keep], i0[keep]
    J = i0[:, None] + ALIGN[None, :]
    return sp, ALIGN * DT, np.where((J >= 0) & (J < n), x[np.clip(J, 0, n - 1)], np.nan)


def size_grid(D, obs, pred, delta=5.0):
    """observed and one-rule-predicted axon level around the start, for dilations grouped by start third x peak third (descriptive: 'small to big', ...)"""
    ev = D['events'][delta]; sp, rel, A = aligned(D, obs, delta); B = aligned(D, pred, delta)[2]
    w = (rel >= RESP_WIN[0]) & (rel < RESP_WIN[1])

    def mean_win(M):
        nw = np.isfinite(M[:, w]).sum(1)
        return np.where(nw >= 0.8 * w.sum(), np.nansum(M[:, w], 1) / np.maximum(nw, 1), np.nan)
    Ro, Rp = mean_win(A), mean_win(B)
    pre = ev['pre'][sp]; peak = pre + ev['rise'][sp]; cond = ev['cond'][sp]
    a = np.zeros(len(sp), int); b = np.zeros(len(sp), int)
    for c in np.unique(cond) if len(sp) else []:
        m = cond == c
        edges = np.percentile(pre[m], [100 / 3, 200 / 3])             # the same two diameter limits for start and peak
        a[m] = np.searchsorted(edges, pre[m]); b[m] = np.searchsorted(edges, peak[m])
    vo = np.full((3, 3), np.nan); vp = np.full((3, 3), np.nan); num = np.zeros((3, 3), int)
    for i in range(3):
        for j in range(3):
            m = (a == i) & (b == j) & np.isfinite(Ro) & np.isfinite(Rp); num[i, j] = m.sum()
            if m.sum() >= 5: vo[i, j] = Ro[m].mean(); vp[i, j] = Rp[m].mean()
    return vo, vp, num


# ------------------------------------------------------------------ step 4: could a class difference be seen?
def step4(P, split, target, mults=(1.0, 1.5, 2.0, 3.0), n_sim=60, n_boot=99, delta=5.0, rng=None):
    """simulated axons = one-rule prediction + circularly shifted residual + (mult-1) x the axon rise per unit of pupil rise, during the target class;
    every simulation goes through the same test as the data (null_gains): share found at p <= 0.05"""
    des, _, alphas = P.rule(delta); y = P.y
    yhat = des.fit_all(y, float(np.median(alphas))); res = y - yhat
    lab = classes(P.D, delta, split); ebin = event_bins(P.D, delta)
    rise_all = event_series(P.F, ebin, np.where(lab >= 0, 0, -1), 0)[1]
    X1 = lagmat(rise_all, P.idx); Xc = X1 - X1.mean(0); v = (Xc ** 2).sum(0); c = Xc.T @ (y - y.mean())
    j = int(np.argmax(np.where((v > 0) & (c > 0), c ** 2 / np.maximum(v, 1e-12), 0)))                 # best single-lag 'axons rise with the dilation' rule
    b = max(c[j] / v[j], 0.0) if v[j] > 0 else 0.0
    extra = b * event_series(P.F, ebin, lab, target)[1][P.idx + LAGS[j]]
    n = len(y)
    shifts = rng.integers(300, n - 300, n_sim) if n > 900 else rng.integers(1, n, n_sim)
    mod = P.split_design(lab, delta)
    out = {}
    for m in mults:
        Y = np.stack([yhat + np.roll(res, s) + (m - 1) * extra for s in shifts], 1)
        g = gains(des, mod, Y); base = des.ridge_cv_many(des.y_stats(Y))[0]
        found = [(1 + (null_gains(P, mod, delta, Y[:, k], n_boot, rng) >= g[k]).sum()) / (1 + n_boot) <= 0.05 for k in range(n_sim)]
        out[m] = dict(rel=float(np.nanmedian(np.where(base > 0, g / np.where(base > 0, base, 1), np.nan))), gain=float(np.median(g)), found=float(np.mean(found)))
    return dict(split=split, target=SPLITS[split][target], b=float(b), lag_s=float(LAGS[j] * DT), n_sim=n_sim, res=out)
