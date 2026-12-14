"""Encoding model engine for Figure 6: what explains the axon signal - the stimulus, or the behaviour?  (axon analysis/paper)

Pure numpy; no data loading.  fig6_model.py builds the design and the epochs and calls this.

MODEL     axon(t) = intercept + sum over column groups of  design columns x ridge weights.  One ridge penalty per series, chosen inside the training data;
          columns are standardised on the training rows of every fit.
          Columns are built by lag_cols (a continuous signal at t + lag, boxcar means) and event_cols (a response kernel after each event, boxcar bins).
FOLDS     Time is cut into atoms (5 s) and chunks (60 s).  The chunks are dealt round-robin to the outer folds, so every fold holds a share of every stimulus
          block (pupil_models.Folds cuts contiguous folds, which would put all trials of a stimulus type into one fold and leave nothing to learn its kernel from).
          A held-out chunk is purged from the training set +- gap_s (longer than the lag / kernel edge).  The penalty is chosen by the same scheme one level down.
SCORE     R2 = 1 - SSE / SST over the held-out rows of an epoch;  SST = squared deviation from the RESTING BASELINE = the mean of the training rows inside the
          spontaneous epoch (not the epoch's own mean, so a response above rest counts as something to explain; not the grand mean, which a stimulus response lifts
          and which would credit a stimulus-only model for knowing the resting level).  Predictions of every row come from the fold in which it was held out.
SPEED     Every fit is made from per-atom sufficient statistics (X'X, X'y, sums), so any subset of columns, any number of series (the real signal, every fibre, shifted
          copies for the chance level) and any fold are a sum over atoms plus an eigendecomposition.  Numerics follow pupil_dilation/pupil_models.py (Design).
"""
import numpy as np

DT = 0.2
ALPHAS = np.logspace(-5, 1, 13)           # ridge penalty / number of training rows, on standardised columns


# ------------------------------------------------------------------------------------------------ design columns
def lag_cols(x, edges_s, dt=DT):
    """boxcar means of x over [t + edges[j], t + edges[j+1]) -> N x (len(edges)-1); NaN where any sample of the window is missing or outside the recording"""
    x = np.asarray(x, float); n = len(x); ok = np.isfinite(x)
    cs = np.r_[0.0, np.cumsum(np.where(ok, x, 0.0))]; cn = np.r_[0, np.cumsum(ok)]
    e = np.round(np.asarray(edges_s) / dt).astype(int); i = np.arange(n); out = np.full((n, len(e) - 1), np.nan)
    for j in range(len(e) - 1):
        lo, hi = i + e[j], i + e[j + 1]; v = (lo >= 0) & (hi <= n)
        lo_c, hi_c = np.clip(lo, 0, n), np.clip(hi, 0, n); full = v & (cn[hi_c] - cn[lo_c] == hi - lo)
        out[full, j] = (cs[hi_c] - cs[lo_c])[full] / (hi - lo)[full]
    return out


def event_cols(idx, n, edges_s, dt=DT):
    """response kernel: column j = number of events whose time lies [edges[j], edges[j+1]) before the bin  -> N x (len(edges)-1)"""
    e = np.round(np.asarray(edges_s) / dt).astype(int); out = np.zeros((n, len(e) - 1))
    for o in np.asarray(idx, int):
        for j in range(len(e) - 1):
            a, b = max(o + e[j], 0), min(o + e[j + 1], n)
            if b > a: out[a:b, j] += 1.0
    return out


def standardise(C, use):
    """analog columns: mean 0, SD 1 over the usable rows (numerical stability only; every fit standardises again on its own training rows)"""
    m = np.nanmean(C[use], 0); s = np.nanstd(C[use], 0); s[~(s > 1e-12)] = 1.0
    return (C - m) / s


# ------------------------------------------------------------------------------------------------ folds
class Folds:
    """round-robin chunk folds with a purge.  `use` = usable grid bins.  Atoms and chunks index the full grid (atom a = bins a*A .. (a+1)*A-1)."""

    def __init__(self, use, atom_s=5.0, chunk_s=60.0, gap_s=10.0, n_outer=5, n_inner=4, dt=DT):
        use = np.asarray(use, bool); self.N = len(use); self.A = A = int(round(atom_s / dt)); self.na = int(np.ceil(self.N / A))
        self.rows_use = np.flatnonzero(use)
        self.count = np.bincount(self.rows_use // A, minlength=self.na).astype(float)
        self.apc = int(round(chunk_s / atom_s)); self.gap = int(np.ceil(gap_s / atom_s))
        self.chunk_of_atom = np.arange(self.na) // self.apc
        alive = self.count > 0; self.chunks = np.unique(self.chunk_of_atom[alive])
        if len(self.chunks) < 6: raise ValueError('too short: %d usable chunks of %g s' % (len(self.chunks), chunk_s))
        n_outer = int(min(n_outer, len(self.chunks) // 2)); self.n_outer = n_outer
        self.chunk_of_row = np.full(self.N, -1); self.chunk_of_row[self.rows_use] = self.chunk_of_atom[self.rows_use // A]
        rank = {c: r for r, c in enumerate(self.chunks)}
        self.outer = []
        for f in range(n_outer):
            test_ch = np.array([c for c in self.chunks if rank[c] % n_outer == f]); train_ch = np.array([c for c in self.chunks if rank[c] % n_outer != f])
            train = self._atoms(alive, train_ch, test_ch); test = self._atoms(alive, test_ch, None)
            inner = []; k = min(n_inner, max(len(train_ch) // 2, 2))
            for g in range(k):
                ite_ch = np.array([c for r, c in enumerate(train_ch) if r % k == g]); itr_ch = np.array([c for r, c in enumerate(train_ch) if r % k != g])
                ite = self._atoms(alive, ite_ch, None, within=train); itr = self._atoms(alive, itr_ch, ite_ch, within=train)
                if len(ite) and len(itr): inner.append((itr, ite))
            sel = np.zeros(self.na, bool); sel[test] = True
            self.outer.append(dict(train=train, test=test, inner=inner, rows=self.rows_use[sel[self.rows_use // A]], test_chunks=test_ch))

    def _atoms(self, alive, take_ch, purge_ch, within=None):
        """alive atoms of the chunks `take_ch`, minus those within the gap of the chunks `purge_ch`, restricted to `within` (atom numbers)"""
        ok = alive & np.isin(self.chunk_of_atom, take_ch)
        if purge_ch is not None and len(purge_ch):
            bad = np.zeros(self.na, bool)
            for c in purge_ch: bad[max(c * self.apc - self.gap, 0):(c + 1) * self.apc + self.gap] = True
            ok &= ~bad
        if within is not None:
            w = np.zeros(self.na, bool); w[within] = True; ok &= w
        return np.flatnonzero(ok)


# ------------------------------------------------------------------------------------------------ engine
class Engine:
    def __init__(self, X, use, folds):
        self.folds = folds; N, P = X.shape; A = folds.A; self.P = P; self.N = N
        pad = folds.na * A - N
        Xz = np.where(np.asarray(use, bool)[:, None], X, 0.0); self.Xz = Xz
        Xa = np.concatenate([Xz, np.zeros((pad, P))]).reshape(folds.na, A, P); self.Xa = Xa
        self.cn = folds.count; self.csx = Xa.sum(1); self.cG = np.matmul(Xa.transpose(0, 2, 1), Xa).reshape(folds.na, -1)
        self._tx = {}

    def _w(self, atoms):
        w = np.zeros(self.folds.na); w[atoms] = 1.0; return w

    def _tot_x(self, key, atoms):
        if key not in self._tx:
            w = self._w(atoms); self._tx[key] = (w @ self.cn, w @ self.csx, (w @ self.cG).reshape(self.P, self.P))
        return self._tx[key]

    def _ystats(self, Y):
        N, K = Y.shape; A = self.folds.A; pad = self.folds.na * A - N
        Ya = np.concatenate([Y, np.zeros((pad, K))]).reshape(self.folds.na, A, K)
        sy = Ya.sum(1); syy = (Ya ** 2).sum(1); Xy = np.matmul(self.Xa.transpose(0, 2, 1), Ya).reshape(self.folds.na, -1)
        return dict(sy=sy, syy=syy, Xy=Xy, K=K, cache={})

    def _tot_y(self, key, atoms, ys):
        if key not in ys['cache']:
            w = self._w(atoms); ys['cache'][key] = (w @ ys['sy'], w @ ys['syy'], (w @ ys['Xy']).reshape(self.P, ys['K']))
        return ys['cache'][key]

    def _fit(self, J, key, atoms, ys):
        n, sx, G = self._tot_x(key, atoms); sy, syy, Xy = self._tot_y(key, atoms, ys)
        mx = sx[J] / n; my = sy / n; C = G[np.ix_(J, J)] - n * np.outer(mx, mx)
        sd = np.sqrt(np.maximum(np.diag(C), 0) / n); sd[sd < 1e-9] = 1.0
        w, V = np.linalg.eigh(C / np.outer(sd, sd)); w = np.maximum(w, 0)
        c = (Xy[J] - n * np.outer(mx, my)) / sd[:, None]
        return dict(n=n, mx=mx, my=my, sd=sd, w=w, V=V, Vc=V.T @ c)

    @staticmethod
    def _coefs(fit, alpha):
        B = (fit['V'] @ (fit['Vc'] / (fit['w'][:, None] + fit['n'] * alpha))) / fit['sd'][:, None]
        return B, fit['my'] - fit['mx'] @ B

    def _sse(self, J, key, atoms, ys, B, b0):
        n, sx, G = self._tot_x(key, atoms); sy, syy, Xy = self._tot_y(key, atoms, ys)
        sxJ = sx[J]; GJ = G[np.ix_(J, J)]
        return syy - 2 * b0 * sy - 2 * (Xy[J] * B).sum(0) + n * b0 ** 2 + 2 * b0 * (sxJ @ B) + ((GJ @ B) * B).sum(0)

    def run(self, Y, subsets, epochs, keep_pred=(), parts_for=0, baseline='spont', min_baseline_rows=150):
        """Y = N x K (zero at unusable rows); subsets = {name: column indices}; epochs = {name: bool mask over the grid (already restricted to usable rows)}.
        SST is taken around the RESTING BASELINE of the training rows = their mean inside the epoch `baseline` (the training mean if that has fewer than
        min_baseline_rows rows).  Then a response above rest counts as something to explain in a stimulus epoch, and a model that only knows the stimulus (so predicts
        the resting level wherever no stimulus is on) scores ~0 in spontaneous time; a reference of the grand mean would credit it for the level difference.
        -> {subset: dict(r2 = epochs x K, sse, sst (epochs x K), alpha = outer folds x K, pred = N (series 0, if kept), part = chunks x epochs x (sse, sst, n) for series `parts_for`)}"""
        Y = np.asarray(Y, float); ys = self._ystats(Y); N, K = Y.shape; fo = self.folds; en = list(epochs)
        ref_cache = {}
        chunk_ids = {c: i for i, c in enumerate(fo.chunks)}; out = {}
        for name, J in subsets.items():
            J = np.asarray(J, int); sse = np.zeros((len(en), K)); sst = np.zeros((len(en), K)); alphas = []
            part = np.zeros((len(fo.chunks), len(en), 3)); pred0 = np.full(N, np.nan) if name in keep_pred else None
            for f, o in enumerate(fo.outer):
                if len(o['rows']) == 0: continue
                err = np.zeros((len(ALPHAS), K))
                for g, (itr, ite) in enumerate(o['inner']):
                    fit = self._fit(J, ('i', f, g), itr, ys)
                    for a, al in enumerate(ALPHAS): err[a] += self._sse(J, ('t', f, g), ite, ys, *self._coefs(fit, al))
                best = ALPHAS[np.argmin(err, 0)]; alphas.append(best)
                fit = self._fit(J, ('o', f), o['train'], ys); B, b0 = self._coefs(fit, best)
                rows = o['rows']; pred = self.Xz[rows][:, J] @ B + b0; res = Y[rows] - pred
                if f not in ref_cache:                                   # the resting baseline of this fold's training rows
                    tr = np.zeros(fo.na, bool); tr[o['train']] = True
                    r_tr = fo.rows_use[tr[fo.rows_use // fo.A]]
                    r_b = r_tr[epochs[baseline][r_tr]] if baseline in epochs else r_tr[:0]
                    ref_cache[f] = Y[r_b].mean(0) if len(r_b) >= min_baseline_rows else fit['my']
                dev = Y[rows] - ref_cache[f]
                if pred0 is not None: pred0[rows] = pred[:, 0]
                ch = np.array([chunk_ids[c] for c in fo.chunk_of_row[rows]])
                for i, e in enumerate(en):
                    m = epochs[e][rows]
                    if not m.any(): continue
                    sse[i] += (res[m] ** 2).sum(0); sst[i] += (dev[m] ** 2).sum(0)
                    r0, d0 = res[m, parts_for] ** 2, dev[m, parts_for] ** 2
                    for q, w_ in enumerate((r0, d0, np.ones_like(r0))): part[:, i, q] += np.bincount(ch[m], weights=w_, minlength=len(fo.chunks))
            with np.errstate(invalid='ignore', divide='ignore'): r2 = 1 - sse / sst
            out[name] = dict(r2=r2, sse=sse, sst=sst, alpha=np.array(alphas), part=part, pred=pred0)
        return out


def boot_r2(part, i, n=1000, seed=3):
    """block bootstrap over chunks of the R2 of epoch i from Engine.run()['part']: 2.5 / 97.5 percentiles"""
    p = part[:, i, :]; p = p[p[:, 2] > 0]
    if len(p) < 4: return (np.nan, np.nan)
    rng = np.random.default_rng(seed); k = rng.integers(0, len(p), (n, len(p)))
    s = p[k].sum(1); return tuple(np.percentile(1 - s[:, 0] / s[:, 1], [2.5, 97.5]))
