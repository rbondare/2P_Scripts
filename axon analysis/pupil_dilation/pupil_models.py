"""Pupil dilations: which pupil signal predicts the LC-axon mean, and does one rule fit all dilations?

Rules fixed on 2026-11-25 BEFORE looking at results (agreed with the user: dilations split by size at dilation start, spontaneous periods only,
a split must predict >= 10 % better than the pooled model).

Data     5 Hz grid; axon = mean best dF/F of the signal-like ROIs; pupil = diameter, % of p99.5, 0.2 s median (pupil_events.trace).
         Spontaneous bins = clean_mask() (the 'spontaneous' rules of pupil_events.label); a bin is used only if the whole pupil window t-1 .. t+5 s is clean.
         The SAME Gaussian high-pass (half amplitude at a period of 120 s) on axon and pupil.
Score    held-out R2: 5 contiguous folds, 30 s gaps, ridge penalty chosen inside the training folds; R2 against the training mean.
Step 1   size | signed rate | dilation only (positive rate) | size + dilation: ONE pupil value each, lag chosen on the training data
         full = size, dilation and constriction filters over -1 .. +5 s (pupil after axons)
Step 2   full + one extra dilation filter per class (start size: thirds within block type | duration: 0.5-2 / 2-10 / > 10 s)
         chance = the same model with the class labels circularly shifted over the dilations
Step 3   coherence and phase per frequency band (positive phase = axons lead the pupil)
Step 4   simulation: full-model prediction + shifted residual + a known class difference -> how often is it found?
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
HP_S = 120.0
ATOM = 50                                         # bins (10 s): unit of the folds and of the sufficient statistics
N_OUT, N_IN, GAP_S = 5, 4, 30.0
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
def hp(x, period_s=HP_S):
    """Gaussian high-pass with half amplitude at `period_s` (None = only remove the mean); NaN stay NaN"""
    x = np.asarray(x, float)
    if period_s is None: return x - np.nanmean(x)
    out = x - xc.nsmooth(x, 0.1874 * period_s / DT)
    out[~np.isfinite(x)] = np.nan
    return out


def pupil_features(p, period_s=HP_S):
    s = hp(p, period_s); r = np.gradient(s) / DT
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
    """sufficient statistics (per atom) of one design matrix; everything is fitted and scored from them"""

    def __init__(self, X, folds):
        self.folds = folds; p = X.shape[1]; na = len(folds.atoms)
        self.n = folds.count.astype(float); self.sx = np.zeros((na, p)); self.G = np.zeros((na, p, p))
        for k, r in enumerate(folds.rows):
            Xa = X[r]; self.sx[k] = Xa.sum(0); self.G[k] = Xa.T @ Xa
        self.X = X; self._eig = {}; self._cov = {}

    def y_stats(self, y):
        r = self.folds.row_atom; na = len(self.folds.atoms)
        sy = np.bincount(r, y, na); yy = np.bincount(r, y * y, na)
        Xy = np.zeros((na, self.X.shape[1]))
        for k, rows in enumerate(self.folds.rows): Xy[k] = self.X[rows].T @ y[rows]
        return sy, yy, Xy

    def cov(self, key, atoms):
        if key not in self._cov:
            n = self.n[atoms].sum(); sx = self.sx[atoms].sum(0); G = self.G[atoms].sum(0); mx = sx / n
            self._cov[key] = (n, mx, G - n * np.outer(mx, mx))
        return self._cov[key]

    def eig(self, key, atoms):
        if key not in self._eig:
            n, mx, C = self.cov(key, atoms)
            sd = np.sqrt(np.maximum(np.diag(C), 0) / n); sd[sd < 1e-12] = 1.0
            w, V = np.linalg.eigh(C / np.outer(sd, sd))
            self._eig[key] = (sd, np.maximum(w, 0), V)
        return self._eig[key]

    def ridge(self, key, atoms, ys, alphas):
        """coefficients (p x len(alphas)) and intercepts fitted on `atoms`"""
        sy, _, Xy = ys
        n, mx, _ = self.cov(key, atoms); sd, w, V = self.eig(key, atoms)
        my = sy[atoms].sum() / n; c = (Xy[atoms].sum(0) - n * mx * my) / sd
        B = (V @ ((V.T @ c)[:, None] / (w[:, None] + n * np.asarray(alphas)[None, :]))) / sd[:, None]
        return B, my - mx @ B

    def sse(self, atoms, ys, B, b0, G=None):
        """squared error on `atoms` for every column of B"""
        sy, yy, Xy = ys
        n = self.n[atoms].sum(); sx = self.sx[atoms].sum(0); Gm = self.G[atoms].sum(0) if G is None else G
        return yy[atoms].sum() - 2 * b0 * sy[atoms].sum() - 2 * (Xy[atoms].sum(0) @ B) + n * b0 ** 2 + 2 * b0 * (sx @ B) + ((Gm @ B) * B).sum(0)

    def test_G(self, key, atoms):
        k = ('G',) + key
        if k not in self._cov: self._cov[k] = self.G[atoms].sum(0)
        return self._cov[k]

    def ridge_cv(self, y=None, ys=None, pred=None):
        """held-out R2 of the ridge model, and the penalty chosen in every outer fold.  pred (len of y) is filled with the held-out predictions"""
        ys = self.y_stats(y) if ys is None else ys
        sse = sst = 0.0; chosen = []
        for i, (tr, te, inner) in enumerate(self.folds.outer):
            err = np.zeros(len(ALPHAS))
            for j, (itr, ite) in enumerate(inner):
                B, b0 = self.ridge((i, j), itr, ys, ALPHAS); err += self.sse(ite, ys, B, b0, self.test_G((i, j), ite))
            a = ALPHAS[int(np.argmin(err))]; chosen.append(a)
            B, b0 = self.ridge((i,), tr, ys, [a])
            if pred is not None:
                rows = np.concatenate([self.folds.rows[k] for k in te]); pred[rows] = self.X[rows] @ B[:, 0] + b0[0]
            sse += self.sse(te, ys, B, b0, self.test_G((i,), te))[0]
            my = ys[0][tr].sum() / self.n[tr].sum()
            sst += ys[1][te].sum() - 2 * my * ys[0][te].sum() + self.n[te].sum() * my ** 2
        return 1 - sse / sst, np.array(chosen)

    def fit_all(self, y, alpha):
        every = np.arange(len(self.folds.atoms))
        B, b0 = self.ridge(('all',), every, self.y_stats(y), [alpha])
        return self.X @ B[:, 0] + b0[0]

    def subset_cv(self, y, groups, ys=None):
        """held-out R2 when ONE column of every group (one or two groups) is used; the columns are chosen on the training data"""
        ys = self.y_stats(y) if ys is None else ys
        sse = sst = 0.0; picks = []
        for i, (tr, te, _) in enumerate(self.folds.outer):
            n, mx, C = self.cov((i,), tr); my = ys[0][tr].sum() / n; c = ys[2][tr].sum(0) - n * mx * my; v = np.diag(C)
            J = np.asarray(groups[0])
            if len(groups) == 1:
                cols = [J[int(np.argmax(np.where(v[J] > 1e-12, c[J] ** 2 / np.maximum(v[J], 1e-12), 0)))]]
            else:
                K = np.asarray(groups[1]); Cjk = C[np.ix_(J, K)]
                det = np.outer(v[J], v[K]) - Cjk ** 2
                gain = (np.outer(c[J] ** 2, v[K]) - 2 * np.outer(c[J], c[K]) * Cjk + np.outer(v[J], c[K] ** 2)) / np.where(det > 1e-12, det, np.inf)
                a, b = np.unravel_index(int(np.argmax(gain)), gain.shape); cols = [J[a], K[b]]
            beta = np.linalg.lstsq(C[np.ix_(cols, cols)], c[cols], rcond=None)[0]
            B = np.zeros((len(v), 1)); B[cols, 0] = beta; b0 = np.array([my - mx[cols] @ beta])
            sse += self.sse(te, ys, B, b0, self.test_G((i,), te))[0]
            sst += ys[1][te].sum() - 2 * my * ys[0][te].sum() + self.n[te].sum() * my ** 2
            picks.append([int(q) for q in cols])
        return 1 - sse / sst, picks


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


def class_matrix(dil, ebin, lab, idx, targets=(0, 1, 2)):
    """one lagged dilation-rate block per class"""
    cls_of_bin = np.where(ebin >= 0, lab[np.maximum(ebin, 0)] if len(lab) else -1, -1)
    d = np.where(np.isfinite(dil), dil, 0.0)
    return np.concatenate([lagmat(np.where(cls_of_bin == c, d, 0.0), idx) for c in targets], 1)


def shifted_labels(lab, n_shuffle, rng):
    """label vectors with the class labels circularly shifted over the classified dilations (serial structure kept)"""
    m = np.where(lab >= 0)[0]; n = len(m)
    if n < 3: return []
    ks = np.arange(1, n) if n - 1 <= n_shuffle else rng.choice(np.arange(1, n), n_shuffle, replace=False)
    out = []
    for k in ks:
        s = lab.copy(); s[m] = np.roll(lab[m], k); out.append(s)
    return out


def n_events_used(D, delta, lab, idx):
    """classified dilations of every class that have at least one used bin inside their pupil window"""
    ebin = event_bins(D, delta); seen = np.unique(ebin[(idx[:, None] + LAGS[None, :]).ravel()]); seen = seen[seen >= 0]
    return [int((lab[seen] == c).sum()) for c in range(3)]


# ------------------------------------------------------------------ steps 1 and 2
class Problem:
    """one axon series against one pupil series: usable bins, folds, pooled designs"""

    def __init__(self, D, y=None, period_s=HP_S, extra=None, p=None):
        self.D = D; self.period_s = period_s
        self.F = pupil_features(D['p'] if p is None else p, period_s)
        y_raw = D['y'] if y is None else y
        self.y_full = hp(y_raw, period_s)
        self.extra = None if extra is None else np.nan_to_num(hp(extra, period_s))
        self.idx = usable(D['clean'], self.F, self.y_full)
        self.y = self.y_full[self.idx]
        self.folds = Folds(self.idx)
        self.minutes = len(self.idx) * DT / 60
        self._pooled = None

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
        des = Design(np.concatenate([self.block(k) for k in ('size', 'rate', 'dil')], 1), self.folds); ys = des.y_stats(self.y)
        size, rate, dil = (np.arange(NL) + k * NL for k in range(3))
        out = {}
        for nm, groups in (('size', [size]), ('rate of change', [rate]), ('dilation only', [dil]), ('size + dilation', [size, dil])):
            r2, picks = des.subset_cv(self.y, groups, ys)
            lag = [float(np.median([LAGS[q[g] % NL] for q in picks])) * DT for g in range(len(groups))]
            out[nm] = dict(r2=float(r2), lag_s=lag)
        out['full'] = dict(r2=float(self.pooled()[1]), lag_s=[])
        return out

    def split_design(self, lab, delta):
        ebin = event_bins(self.D, delta)
        X = np.concatenate([self.pooled_X(), class_matrix(self.F['dil'], ebin, lab, self.idx)], 1)
        return Design(X, self.folds)

    def split_gain(self, split, delta, n_shuffle, rng):
        """held-out R2 of pooled + class filters, its gain over pooled, and the same with shifted labels"""
        lab = classes(self.D, delta, split); base = float(self.pooled()[1])
        r2 = float(self.split_design(lab, delta).ridge_cv(self.y)[0])
        null = np.array([self.split_design(s, delta).ridge_cv(self.y)[0] for s in shifted_labels(lab, n_shuffle, rng)]) - base
        gain = r2 - base
        p = float((1 + (null >= gain).sum()) / (1 + len(null))) if len(null) else np.nan
        return dict(r2_pooled=base, r2_split=r2, gain=gain, rel=gain / base if base > 0 else np.nan, null=null.astype(np.float32),
                    null95=float(np.percentile(null, 95)) if len(null) else np.nan, p=p, n_events=n_events_used(self.D, delta, lab, self.idx))


def other_recording_r2(P, donors, rng, n_offset=3):
    """full pooled model fitted with the pupil of OTHER recordings (chance level of 'there is a relation at all')"""
    out = []; n = len(P.D['t'])
    for name, p in donors:
        fin = np.isfinite(p)
        if fin.sum() < 600: continue
        q = np.interp(np.arange(len(p)), np.where(fin)[0], p[fin])
        for _ in range(n_offset):
            s = np.resize(np.roll(q, rng.integers(len(q))), n)
            F = pupil_features(s, P.period_s)
            X = np.concatenate([lagmat(F[k], P.idx) for k in ('size', 'dil', 'con')], 1)
            out.append(Design(X, P.folds).ridge_cv(P.y)[0])
    return np.array(out)


def reference_r2(P, series):
    """held-out R2 of the same kind of lagged filter for another behaviour channel (face motion), on the same bins where it exists"""
    x = hp(series, P.period_s); fin = np.isfinite(x)
    if fin[P.idx].mean() < 0.8: return np.nan
    x = np.interp(np.arange(len(x)), np.where(fin)[0], x[fin])
    return float(Design(lagmat(x, P.idx), P.folds).ridge_cv(P.y)[0])


def ceiling(roi, idx, period_s, rng, n_split=20):
    """reliability of the ROI mean from random split halves (Spearman-Brown): rough upper bound of any R2"""
    if len(roi) < 4: return np.nan
    H = np.stack([hp(r, period_s) for r in roi])[:, idx]
    out = []
    for _ in range(n_split):
        o = rng.permutation(len(H)); a = np.nanmean(H[o[:len(H) // 2]], 0); b = np.nanmean(H[o[len(H) // 2:]], 0)
        r = np.corrcoef(a, b)[0, 1]; out.append(2 * r / (1 + r))
    return float(np.median(out))


# ------------------------------------------------------------------ step 3: timescales without events
def band_analytic(x, ok):
    """analytic signal of x per band; the bins outside `ok` are bridged linearly BEFORE filtering so that stimulus stretches do not leak in"""
    n = len(x); y = np.interp(np.arange(n), np.where(ok)[0], x[ok])
    return [hilbert(sosfiltfilt(butter(2, band, 'bandpass', fs=1 / DT, output='sos'), y)) for band in BANDS]


def coherency(za, zp, use):
    return np.sum(za[use] * np.conj(zp[use])) / np.sqrt(np.sum(np.abs(za[use]) ** 2) * np.sum(np.abs(zp[use]) ** 2))


def step3(D, donors, rng, n_offset=3):
    y, p = D['y'], D['p']; use = D['clean'] & np.isfinite(y) & np.isfinite(p); n = len(y)
    Za = band_analytic(y, use); Zp = band_analytic(p, use)
    obs = [coherency(a, b, use) for a, b in zip(Za, Zp)]
    null = []
    for name, q in donors:
        fin = np.isfinite(q)
        if fin.sum() < 600: continue
        q = np.interp(np.arange(len(q)), np.where(fin)[0], q[fin])
        for _ in range(n_offset):
            Zq = band_analytic(np.resize(np.roll(q, rng.integers(len(q))), n), use)
            null.append([abs(coherency(a, b, use)) for a, b in zip(Za, Zq)])
    null95 = np.percentile(np.array(null), 95, axis=0) if null else np.full(len(BANDS), np.nan)
    out = []
    for (lo, hi), c, q in zip(BANDS, obs, null95):
        f = np.sqrt(lo * hi); ph = float(np.angle(c))
        out.append(dict(band=(lo, hi), coh=float(abs(c)), null95=float(q), phase_deg=float(np.degrees(ph)), lead_s=float(ph / (2 * np.pi * f))))
    return out


# ------------------------------------------------------------------ pictures: axon aligned to dilation starts
ALIGN = np.arange(-15, 76)                        # bins: -3 .. +15 s around the dilation start
BASE_WIN, RESP_WIN = (-2.5, -1.5), (-1.0, 1.5)


def aligned_axon(D, delta=5.0, period_s=HP_S):
    """axon around every spontaneous dilation start, baseline-subtracted; bins outside the clean periods are NaN"""
    ev = D['events'][delta]; y = hp(D['y'], period_s); y = np.where(D['clean'], y, np.nan); n = len(y)
    sp = np.where(ev['cls'] == 'spontaneous')[0]
    i0 = np.searchsorted(D['edges'], ev['t'][sp], side='right') - 1
    keep = (i0 >= 0) & (i0 < n); sp, i0 = sp[keep], i0[keep]
    J = i0[:, None] + ALIGN[None, :]
    A = np.where((J >= 0) & (J < n), y[np.clip(J, 0, n - 1)], np.nan)
    rel = ALIGN * DT
    b = A[:, (rel >= BASE_WIN[0]) & (rel < BASE_WIN[1])]
    nb = np.isfinite(b).sum(1); base = np.where(nb >= 3, np.nansum(b, 1) / np.maximum(nb, 1), np.nan)
    return sp, rel, A - base[:, None]


def size_grid(D, delta=5.0):
    """axon response per 10 % of rise for dilations grouped by start third x peak third (descriptive: 'small to big', 'medium to big', ...)"""
    ev = D['events'][delta]; sp, rel, A = aligned_axon(D, delta)
    w = A[:, (rel >= RESP_WIN[0]) & (rel < RESP_WIN[1])]; nw = np.isfinite(w).sum(1)
    R = np.where(nw >= 0.8 * w.shape[1], np.nansum(w, 1) / np.maximum(nw, 1), np.nan)
    pre = ev['pre'][sp]; peak = pre + ev['rise'][sp]; cond = ev['cond'][sp]
    a = np.zeros(len(sp), int); b = np.zeros(len(sp), int)
    for c in np.unique(cond) if len(sp) else []:
        m = cond == c
        edges = np.percentile(pre[m], [100 / 3, 200 / 3])             # the same two diameter limits for start and peak
        a[m] = np.searchsorted(edges, pre[m]); b[m] = np.searchsorted(edges, peak[m])
    val = np.full((3, 3), np.nan); num = np.zeros((3, 3), int)
    for i in range(3):
        for j in range(3):
            m = (a == i) & (b == j) & np.isfinite(R); num[i, j] = m.sum()
            if m.sum() >= 5: val[i, j] = 10 * R[m].mean() / ev['rise'][sp][m].mean()
    return val, num


# ------------------------------------------------------------------ step 4: could a class difference be seen?
def step4(P, split, target, mults=(1.0, 1.25, 1.5, 2.0), n_sim=60, n_shuffle=99, delta=5.0, rng=None):
    """simulated axons = full-model prediction + circularly shifted residual + (mult-1) x the dilation response during the target class"""
    des, _, alphas = P.pooled(); y = P.y
    yhat = des.fit_all(y, float(np.median(alphas))); res = y - yhat
    X1 = P.block('dil'); Xc = X1 - X1.mean(0); v = (Xc ** 2).sum(0); c = Xc.T @ (y - y.mean())
    j = int(np.argmax(np.where(v > 0, c ** 2 / np.maximum(v, 1e-12), 0))); b = max(c[j] / v[j], 0.0)      # best single-lag dilation rule
    lab = classes(P.D, delta, split)
    ebin = event_bins(P.D, delta)
    member = np.where(ebin >= 0, lab[np.maximum(ebin, 0)] == target, False)
    extra = b * (np.nan_to_num(P.F['dil']) * member)[P.idx + LAGS[j]]
    models = [P.split_design(s, delta) for s in [lab] + shifted_labels(lab, n_shuffle, rng)]
    out = {}
    n = len(y)
    shifts = rng.integers(300, n - 300, n_sim) if n > 900 else rng.integers(1, n, n_sim)
    for m in mults:
        rel, found, gains = [], [], []
        for s in shifts:
            ys = yhat + np.roll(res, s) + (m - 1) * extra
            base = des.ridge_cv(ys)[0]
            g = np.array([mod.ridge_cv(ys)[0] for mod in models]) - base
            gains.append(g[0]); rel.append(g[0] / base if base > 0 else np.nan)
            found.append(g[0] > np.percentile(g[1:], 95))
        out[m] = dict(rel=float(np.nanmedian(rel)), gain=float(np.median(gains)), found=float(np.mean(found)))
    return dict(split=split, target=SPLITS[split][target], b=float(b), lag_s=float(LAGS[j] * DT), n_sim=n_sim, res=out)
