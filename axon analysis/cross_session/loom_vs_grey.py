"""Is anything left of the expanding-loom response once the axons are compared with GREY-SCREEN moments of the same behaviour?  (2026-11-30)

usage:  miniforge3\\python.exe loom_vs_grey.py [fine]   -> plots/loom_vs_grey/ (results.txt, results.pkl, figures; the summary figure needs both runs)
        fine = robustness run with finer early time bins and grey windows every 0.2 s (outputs *_fine, 100 instead of 500 shifted-onset draws)

Recordings: pool = yes in Recordings_DB/notes.csv with expanding looms.  Inputs: the V4 exports (2P_cache/v4), body video motion (2P_cache/body_motion).
Grey = the spontaneous block and the recorded 120 s grey before / after looming blocks (first 10 s of each left out).  Waits inside loom blocks are NOT used.
Axon change of a window = mean(0..4 s) - mean(-2..0 s) of the mean dF/F of the signal-like ROIs (30 s high-passed), as the V4 stimulus figures.

Behaviour is matched as a TIME COURSE (bins -2..0, 0..1, 1..2, 2..4 s; pupil -2..0, 0..0.8, 0.8..1.6, 1.6..4): whisking, whisker-pad motion, running (motion of
the ball surface and of chest / forelimb in the body video; the ball log is incomplete) and pupil.  Matching only the 0..4 s average was tried first and dropped:
it left the short whisking burst and pupil bump of the loom trials unmatched.
  weights   (main)  non-negative weights over all grey windows, sum 1, so that the weighted mean behaviour time course equals that of the loom trials
  nearest 3 (check) every trial gets its 3 closest grey windows, with a linear correction for what is still different
  regression (check) behaviour (lags -1..+3 s) -> axon, trained on grey only, applied to the loom trials
Both matching designs were chosen on behaviour balance and on behaviour-only simulated axons, not on the axon result.
Chance:  'behaviour only' = the same pipeline on simulated axons that are lagged behaviour + noise (its mean is NOT zero: this is the bar to clear);
         'shifted'        = loom onsets shifted within their own block.
"""
import os, sys, csv, pickle, warnings
import numpy as np

warnings.filterwarnings('ignore', category=RuntimeWarning)
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import xs_common as xc
from xs_common import DT
from matched_behaviour import _cum, _wstat, ridge
from stim_response import fit_ridge, predict, hp, shift_in_blocks
import stim_response

AX = os.path.dirname(HERE)
OUT = os.path.join(AX, 'plots', 'loom_vs_grey')
CACHE = r'C:\Users\rbondarenko\2P_cache'
DB = r'Z:\Group Members\Rima\Recordings_DB'
xc.XS_DIR = os.path.join(CACHE, 'v4')

PRE = (-2.0, 0.0)
OUTCOMES = {'0-4 s': (0.0, 4.0), '0-2 s': (0.0, 2.0)}
MAIN_OUT = '0-4 s'
GREY_SKIP_S, GAP_PRE, GAP_POST = 10.0, 1.0, 2.0
STEP = int(round(1.0 / DT))                       # grey windows start every 1 s
LAM, KNN = 3.0, 3
N_SHIFT, N_SUR = 500, 500

STD_BINS = [(-2, 0), (0, 1), (1, 2), (2, 4)]
PUPIL_BINS = [(-2, 0), (0, 0.8), (0.8, 1.6), (1.6, 4)]
# robustness run `python loom_vs_grey.py fine`: finer early bins (a sharp whisking onset is averaged out in a 1 s bin) and grey windows every 0.2 s
FINE = sys.argv[1:] == ['fine']
if FINE:
    STD_BINS = [(-2, 0), (0, 0.4), (0.4, 0.8), (0.8, 1.4), (1.4, 2.4), (2.4, 4)]
    PUPIL_BINS = [(-2, 0), (0, 0.8), (0.8, 1.2), (1.2, 1.6), (1.6, 4)]
    STEP, N_SHIFT = 1, 100
COLS = {'whisk': STD_BINS, 'face': STD_BINS, 'body': STD_BINS, 'ballvid': STD_BINS, 'shift': STD_BINS, 'pupil': PUPIL_BINS}
BASE = ['whisk', 'face', 'body', 'ballvid']
ALL, ALLP = len(STD_BINS), len(PUPIL_BINS)
LEVELS = [('nothing', []),
          ('whisking + face', [('whisk', ALL), ('face', ALL)]),
          ('+ running', [(b, ALL) for b in BASE]),
          ('+ pupil before', [(b, ALL) for b in BASE] + [('pupil', 1)]),
          ('+ pupil during', [(b, ALL) for b in BASE] + [('pupil', ALLP)]),
          ('+ brain motion', [(b, ALL) for b in BASE] + [('pupil', ALLP), ('shift', ALL)])]
MAIN = '+ pupil during'


def read_csv(name):
    with open(os.path.join(DB, name), encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def recordings():
    yes = {r['session'] for r in read_csv('notes.csv') if r['pool'].strip().lower() == 'yes'}
    has = {r['session'] for r in read_csv('blocks.csv') if r['key'] == 'loom_expand' and r['interrupted'] not in ('1', '1.0')}
    return sorted(yes & has)


def zs(v): return (v - np.nanmean(v)) / np.nanstd(v)


# ------------------------------------------------------------------------------------------------ one recording
class Rec:
    def __init__(self, name):
        self.name = name
        S = xc.Session(name, with_rejected=True, verbose=False); self.S = S; self.e0 = S.edges[0]; self.nb = S.nb
        self.sel = S.sig if S.sig.sum() >= 3 else np.ones(S.nroi, bool)
        self.P = hp(np.nanmean(S.dff[self.sel], 0).astype(float))
        beh = {'whisk': S.beh['whisk'], 'face': S.beh['face'], 'pupil': S.beh['pupil'], 'shift': S.beh['shift']}
        z = np.load(os.path.join(CACHE, 'body_motion', name + '.npz'), allow_pickle=True)
        names = [str(s) for s in z['names']]; tc = np.asarray(S.X['tcam'], float)
        assert len(z['region']) == len(tc), 'body motion and camera differ in length'
        for key, region in (('body', 'chest'), ('ballvid', 'ball')):
            beh[key] = xc.bin_rows(tc, np.log(np.maximum(z['region'][:, names.index(region)].astype(float), 1e-6)), S.edges)[0]
        self.beh = {k: zs(np.asarray(v, float)) for k, v in beh.items()}
        self.cum = {k: _cum(v) for k, v in self.beh.items()}
        self.ball_check = np.nan
        if 'loco_raw' in S.beh and S.loco_ok:
            a, b = S.beh['loco_raw'], self.beh['ballvid']; ok = np.isfinite(a) & np.isfinite(b); self.ball_check = float(np.corrcoef(a[ok], b[ok])[0, 1])
        self._blocks()

    def _blocks(self):
        X = self.S.X
        key = np.atleast_1d(X['blk_key']).astype(str); span = np.atleast_2d(np.asarray(X['blk_span'], float))
        inter = np.atleast_1d(np.asarray(X['blk_interrupted'], float)) > 0
        rows = [r for r in read_csv('blocks.csv') if r['session'] == self.name]
        assert len(rows) == len(key), 'blocks.csv and export disagree on the number of blocks'
        tend = float(self.S.tca[-1]); grey = []; what = []          # what[i] = ('spont' | 'pre' | 'post', key of the block) of grey[i]
        for k in range(len(key)):
            if inter[k]: continue
            if key[k] == 'spont': grey.append((span[k, 0] + GREY_SKIP_S, span[k, 1])); what.append(('spont', 'spont'))
            if not key[k].startswith('loom'): continue
            par = dict(kv.split('=', 1) for kv in rows[k]['params'].split(';') if '=' in kv)
            for side in ('pre', 'post'):
                dur = float(par.get(side + '_grey_t', 0) or 0)
                if dur <= 0: continue
                a, b = (span[k, 0] - dur, span[k, 0] - GAP_PRE) if side == 'pre' else (span[k, 1] + GAP_POST, span[k, 1] + GAP_POST + dur)
                # a declared grey counts only if it was imaged and does not lie on another block (V4 rule)
                others = [j for j in range(len(key)) if j != k and min(span[j, 1], b) - max(span[j, 0], a) > 2]
                if others or a < self.S.tca[0] - 2 or b > tend + 4: continue
                grey.append((a + GREY_SKIP_S, min(b, tend))); what.append((side, key[k]))
        self.grey = grey; self.grey_what = what
        on_t = np.atleast_1d(np.asarray(X['on_t'], float)); on_key = np.atleast_1d(X['on_key']).astype(str); on_blk = np.atleast_1d(np.asarray(X['on_blk'], int)) - 1
        ok = np.isfinite(on_t) & ~inter[on_blk]
        self.on_t, self.on_key, self.on_span = on_t[ok], on_key[ok], span[on_blk[ok]]
        self.grey_bins = np.zeros(self.nb, bool)
        for a, b in grey:
            i, j = self.bins([a, b]); self.grey_bins[max(i, 0):max(j, 0)] = True

    def bins(self, t): return np.floor((np.asarray(t, float) - self.e0) / DT).astype(int)

    def win(self, cum, idx, w): return _wstat(cum, idx + int(round(w[0] / DT)), idx + int(round(w[1] / DT)), 0.6)

    def feats(self, level, idx):
        """behaviour time course of the windows at idx -> len(idx) x features"""
        cols = [self.win(self.cum[b], idx, w) for b, n in level for w in COLS[b][:n]]
        return np.stack(cols, 1) if cols else np.zeros((len(idx), 0))

    def evoked(self, x, idx, w=OUTCOMES[MAIN_OUT]):
        c = _cum(x); return self.win(c, idx, w) - self.win(c, idx, PRE)

    def controls(self):
        """grey windows (-2 .. +4 s) lying entirely inside one grey period and with every feature present"""
        lo, hi = int(round(PRE[0] / DT)), int(round(4.0 / DT)); out = []
        for a, b in self.grey:
            i, j = self.bins([a, b]); out += list(range(max(i - lo, 0), min(j - hi, self.nb - hi), STEP))
        idx = np.unique(np.array(out, int))
        full = LEVELS[-1][1]
        return idx[np.isfinite(self.feats(full, idx)).all(1) & np.isfinite(self.evoked(self.P, idx))]


# ------------------------------------------------------------------------------------------------ matching
def simplex_weights(Z, target, lam=LAM):
    """min |Z'w - target|^2 + lam |w|^2 with w >= 0, sum w = 1 (Newton on the low-dimensional dual)"""
    n, f = Z.shape
    A = np.hstack([-Z, np.ones((n, 1))])
    lin = np.concatenate([-target, [1.0]]); quad = np.concatenate([np.full(f, 0.5), [0.0]])

    def dual(x):
        u = np.maximum(A @ x, 0)
        return lin @ x - 0.5 * (quad * x) @ x - (u @ u) / (4 * lam)

    x = np.zeros(f + 1); x[-1] = 2 * lam / n; g0 = dual(x)
    for _ in range(100):
        u = A @ x; act = u > 0
        grad = lin - quad * x - A[act].T @ u[act] / (2 * lam)
        if np.abs(grad).max() < 1e-9: break
        H = np.diag(quad) + A[act].T @ A[act] / (2 * lam) + 1e-9 * np.eye(f + 1)
        step = np.linalg.solve(H, grad); t = 1.0
        while t > 1e-8:
            g1 = dual(x + t * step)
            if g1 >= g0 + 1e-4 * t * (grad @ step): break
            t *= 0.5
        x = x + t * step; g0 = dual(x)
    w = np.maximum(A @ x, 0) / (2 * lam)
    return w / w.sum()


class Matcher:
    def __init__(self, R, level, pool):
        self.R, self.level, self.pool = R, level, pool
        if level:
            allidx = np.arange(0, R.nb, STEP); A = R.feats(level, allidx); A = A[np.isfinite(A).all(1)]
            self.mu, self.sd = A.mean(0), A.std(0) + 1e-9
            self.Zr = (R.feats(level, pool) - self.mu) / self.sd

    def z(self, idx): return (self.R.feats(self.level, idx) - self.mu) / self.sd

    def weights(self, idx):
        """one weight per grey window for the whole set of trials"""
        if not self.level: return np.full(len(self.pool), 1.0 / len(self.pool))
        Z = self.z(idx); return simplex_weights(self.Zr, np.nanmean(Z, 0))

    def neighbours(self, idx):
        Z = self.z(idx); d = ((Z[:, None, :] - self.Zr[None, :, :]) ** 2).sum(2)
        return Z, np.argsort(d, 1)[:, :KNN]


def p_two(null, obs):
    null = null[np.isfinite(null)]
    if len(null) < 50 or not np.isfinite(obs): return np.nan
    c = null.mean()
    return float((1 + (np.abs(null - c) >= abs(obs - c)).sum()) / (1 + len(null)))


# ------------------------------------------------------------------------------------------------ chance and checks
def lagged_design(R):
    lags = (np.arange(-1.0, 3.01, 0.4) / DT).round().astype(int)
    return np.concatenate([np.stack([np.roll(R.beh[b], -l) for l in lags], 1) for b in BASE + ['pupil']], 1)


def surrogates(R, n, seed):
    """simulated axons that are behaviour only: lagged ridge (trained outside stimulus windows and on grey) + phase-randomised residual"""
    X = lagged_design(R)
    tr = np.isfinite(R.P).copy()
    for i in R.bins(R.on_t): tr[max(i - int(3 / DT), 0):i + int(12 / DT)] = False
    tr |= R.grey_bins & np.isfinite(R.P)
    model = fit_ridge(np.where(tr[:, None], X, np.nan), np.where(tr, R.P, np.nan))
    yhat = predict(model, X); res = R.P - yhat
    r0 = np.where(np.isfinite(res), res, 0.0); f0 = np.fft.rfft(r0 - r0.mean()); sdr = r0.std(); rng = np.random.default_rng(seed)
    for _ in range(n):
        ph = rng.uniform(0, 2 * np.pi, len(f0)); ph[0] = 0
        s = np.fft.irfft(np.abs(f0) * np.exp(1j * ph), R.nb); s *= sdr / (s.std() + 1e-12)
        yield np.where(np.isfinite(yhat), yhat + s, np.nan)


def grey_regression(R):
    """behaviour -> axon trained on grey only; prediction everywhere and the held-out R2 on grey"""
    X = lagged_design(R); use = R.grey_bins & np.isfinite(R.P) & np.isfinite(X).all(1)
    model = fit_ridge(np.where(use[:, None], X, np.nan), np.where(use, R.P, np.nan))
    idx = np.where(use)[0]; sse = sst = 0.0
    for te in np.array_split(idx, 5):
        tr = use.copy(); tr[max(te[0] - int(5 / DT), 0):te[-1] + int(5 / DT)] = False
        m = fit_ridge(np.where(tr[:, None], X, np.nan), np.where(tr, R.P, np.nan))
        if m is None: return predict(model, X), np.nan
        e = predict(m, X[te]) - R.P[te]; sse += (e ** 2).sum(); sst += ((R.P[te] - R.P[idx].mean()) ** 2).sum()
    return predict(model, X), float(1 - sse / sst)


def load_blebs(R):
    import h5py
    pick = os.path.join(AX, 'blebs', R.name + '_blebs.csv'); cache = os.path.join(CACHE, 'v4_blebs', R.name + '.mat')
    if not (os.path.exists(pick) and os.path.exists(cache)): return None
    with open(pick) as f: sel = [(int(float(r['row'])), int(float(r['col']))) for r in csv.DictReader(f) if float(r['selected']) > 0]
    with h5py.File(cache, 'r') as f:
        K = f['K']; row = np.array(K['row']).ravel(); col = np.array(K['col']).ravel(); F = np.array(K['F']); Fn = np.array(K['Fneu'])
    if F.shape[0] != len(row): F, Fn = F.T, Fn.T
    at = {(int(r), int(c)): i for i, (r, c) in enumerate(zip(row, col))}
    idx = [at[s] for s in sel if s in at]
    F, Fn = F[idx].astype(np.float32), Fn[idx].astype(np.float32)
    S = R.S
    G, _, F0 = xc.best_dff_grid(xc.bin_rows(S.tca, F, S.edges), xc.bin_rows(S.tca, Fn, S.edges))
    F0n = np.stack([np.interp(S.tca, S.t, f) for f in F0])
    calcium = xc.signal_like_v3((F - 0.5 * Fn - F0n) / np.maximum(F0n, xc.FLOOR), F - 0.5 * Fn, S.fs)[0]
    return np.stack([hp(g.astype(float)) for g in G[~calcium]])


# ------------------------------------------------------------------------------------------------ run
def run_one(name):
    R = Rec(name); pool = R.controls()
    pred, r2 = grey_regression(R); sur = list(surrogates(R, N_SUR, 7)); blebs = load_blebs(R)
    out = dict(name=name, n_roi=int(R.sel.sum()), grey_s=float(sum(b - a for a, b in R.grey)), n_grey=len(pool), grey_r2=r2, ball_check=R.ball_check, keys={})
    print(name, 'grey windows', len(pool), flush=True)
    for key in ('loom_expand', 'loom_recede'):
        m = R.on_key == key
        if m.sum() < 5: continue
        ons, spans = R.on_t[m], R.on_span[m]; on = R.bins(ons)
        ok = np.isfinite(R.feats(LEVELS[-1][1], on)).all(1) & np.isfinite(R.evoked(R.P, on))      # the same trials at every level
        ons, spans, on = ons[ok], spans[ok], on[ok]
        stim_response.rng = np.random.default_rng(11)
        shifted = [R.bins(shift_in_blocks(ons, spans)) for _ in range(N_SHIFT)]
        K = dict(n=len(on), n_all=int(m.sum()), out={})
        matchers = {label: Matcher(R, level, pool) for label, level in LEVELS}
        W = {label: M.weights(on) for label, M in matchers.items()}
        NB = {label: M.neighbours(on) for label, M in matchers.items() if M.level}
        Ws = {label: [M.weights(o) for o in shifted] for label, M in matchers.items()}      # weights depend on behaviour only: reused by both outcomes
        for oname, ow in OUTCOMES.items():
            y = R.evoked(R.P, on, ow); yr = R.evoked(R.P, pool, ow)
            ysur = np.stack([R.evoked(s, on, ow) for s in sur]); rsur = np.nan_to_num(np.stack([R.evoked(s, pool, ow) for s in sur]))
            yshift = [R.evoked(R.P, o, ow) for o in shifted]
            res = dict(raw=float(np.mean(y)), weights={}, nearest={})
            for label, level in LEVELS:
                M = matchers[label]; w = W[label]
                e = dict(grey=float(w @ yr), left=float(np.mean(y) - w @ yr), n_eff=float(1 / np.sum(w ** 2)))
                e['sur'] = np.nanmean(ysur, 1) - rsur @ w
                e['shift'] = np.array([np.nanmean(ys) - ww @ yr for ys, ww in zip(yshift, Ws[label])])
                if M.level:
                    e['imb'] = float(np.abs(np.nanmean(M.z(on), 0) - w @ M.Zr).max())
                    e['imb_before'] = float(np.abs(np.nanmean(M.z(on), 0) - M.Zr.mean(0)).max())
                res['weights'][label] = e
                if M.level:
                    Z, nb = NB[label]
                    beta, _ = ridge(M.Zr, yr, 0.05)
                    diff = Z - M.Zr[nb].mean(1); corr = diff @ beta
                    d = y - yr[nb].mean(1) - corr
                    res['nearest'][label] = dict(left=float(np.mean(d)), imb=float(np.abs(diff.mean(0)).max()), trial=d,
                                                 sur=np.array([np.nanmean(yy - rr[nb].mean(1) - diff @ ridge(M.Zr, rr, 0.05)[0]) for yy, rr in zip(ysur, rsur)]))
            yp = R.evoked(pred, on, ow); h = np.isfinite(yp)
            res['reg'] = dict(pred=float(np.mean(yp[h])), left=float(np.mean(y[h] - yp[h])),
                              shift=np.array([np.nanmean(R.evoked(R.P, o, ow) - R.evoked(pred, o, ow)) for o in shifted]))
            K['out'][oname] = res
        # time courses at the main level
        w = W[MAIN]; rel = np.arange(int(-3 / DT), int(7 / DT) + 1); base = (rel * DT >= PRE[0]) & (rel * DT < PRE[1])

        def trace(x, anchors, subtract):
            ii = anchors[:, None] + rel[None, :]; o = np.full(ii.shape, np.nan); v = (ii >= 0) & (ii < R.nb); o[v] = x[ii[v]]
            if subtract: o = o - np.nanmean(o[:, base], 1, keepdims=True)
            return o

        K['rel'] = rel * DT; K['traces'] = {}
        for nm, x in [('axons', R.P)] + [(b, R.beh[b]) for b in ('whisk', 'face', 'ballvid', 'pupil')]:
            foc = trace(x, on, nm == 'axons'); ref = trace(x, pool, nm == 'axons'); fin = np.isfinite(ref)
            mean_ref = (w @ np.where(fin, ref, 0)) / (w @ fin.astype(float))
            K['traces'][nm] = (np.nanmean(foc, 0), np.nanstd(foc, 0) / np.sqrt(len(foc)), mean_ref)
        # same weights on signals that should show nothing if the left-over is axonal
        ctl = {}
        for nm, D in (('ROIs', R.S.dff[R.sel]), ('blebs', blebs), ('rejected ROIs', None if R.S.rej is None else R.S.rej['dff'])):
            if D is None: continue
            D = [x if nm == 'blebs' else hp(x.astype(float)) for x in D]
            ctl[nm] = np.array([np.nanmean(R.evoked(x, on)) - w @ np.nan_to_num(R.evoked(x, pool)) for x in D])
        K['controls'] = ctl
        out['keys'][key] = K
        print('  ', key, 'done', flush=True)
    return out


# ------------------------------------------------------------------------------------------------ report
def pool_over(res, key, get):
    """mean over recordings; get(K) -> (observed, null array)"""
    obs, nul = [], []
    for r in res:
        if key not in r['keys']: continue
        o, n = get(r['keys'][key]); obs.append(o); nul.append(n)
    N = np.nanmean(np.stack(nul), 0)
    return float(np.mean(obs)), N, len(obs)


def report(res):
    L = []
    for key in ('loom_expand', 'loom_recede'):
        L.append('\n=================== %s ===================' % key)
        have = [r for r in res if key in r['keys']]
        for oname in OUTCOMES:
            L.append('\n######## axon change %s minus -2..0 s' % oname)
            for r in have:
                K = r['keys'][key]; o = K['out'][oname]
                L.append('\n%s: %d of %d trials, %d ROIs, grey %.0f s, raw loom change %+.3f' % (r['name'], K['n'], K['n_all'], r['n_roi'], r['grey_s'], o['raw']))
                L.append('   %-17s | WEIGHTS left  behaviour-only gives (mean, 95%%)    p    p shift  imbalance      n_eff | NEAREST-3 left  beh-only    p   imb' % 'matched on')
                for label, _ in LEVELS:
                    e = o['weights'][label]; q = np.percentile(e['sur'], [2.5, 97.5])
                    s = '   %-17s | %+8.3f      %+.3f [%+.3f %+.3f]  %5.3f  %5.3f   %s  %5.0f |' % (label, e['left'], e['sur'].mean(), q[0], q[1], p_two(e['sur'], e['left']), p_two(e['shift'], e['left']),
                                                                                       '%.2f->%.2f' % (e['imb_before'], e['imb']) if 'imb' in e else '    -     ', e['n_eff'])
                    if label in o['nearest']:
                        nn = o['nearest'][label]; s += ' %+8.3f     %+.3f  %5.3f  %.2f' % (nn['left'], nn['sur'].mean(), p_two(nn['sur'], nn['left']), nn['imb'])
                    L.append(s)
                g = o['reg']
                L.append('   grey regression   | left %+.3f (predicted from behaviour %+.3f)  p shift %.3f   [held-out R2 on grey %.2f]' % (g['left'], g['pred'], p_two(g['shift'], g['left']), r['grey_r2']))
            L.append('\nMEAN OVER %d RECORDINGS (%s)' % (len(have), oname))
            raw = np.mean([r['keys'][key]['out'][oname]['raw'] for r in have])
            L.append('   raw loom change %+.3f' % raw)
            for label, _ in LEVELS:
                v, N, _ = pool_over(res, key, lambda K: (K['out'][oname]['weights'][label]['left'], K['out'][oname]['weights'][label]['sur']))
                _, Ns, _ = pool_over(res, key, lambda K: (K['out'][oname]['weights'][label]['left'], K['out'][oname]['weights'][label]['shift']))
                s = '   %-17s weights: left %+.3f | behaviour only %+.3f [%+.3f %+.3f] p %.3f | excess %+.3f | p shift %.3f' % (
                    label, v, N.mean(), *np.percentile(N, [2.5, 97.5]), p_two(N, v), v - N.mean(), p_two(Ns, v))
                if label != 'nothing':
                    vn, Nn, _ = pool_over(res, key, lambda K: (K['out'][oname]['nearest'][label]['left'], K['out'][oname]['nearest'][label]['sur']))
                    s += ' || nearest-3: left %+.3f, behaviour only %+.3f, p %.3f' % (vn, Nn.mean(), p_two(Nn, vn))
                L.append(s)
            v, N, _ = pool_over(res, key, lambda K: (K['out'][oname]['reg']['left'], K['out'][oname]['reg']['shift']))
            L.append('   grey regression   left %+.3f | p shift %.3f' % (v, p_two(N, v)))
        L.append('\nsame weights, every trace by itself (0-4 s, %s):' % MAIN)
        for r in have:
            c = r['keys'][key]['controls']
            L.append('   %s: ' % r['name'] + ' | '.join('%s median %+.3f, %d/%d > 0, median |value| %.3f' % (nm, np.median(v), (v > 0).sum(), len(v), np.median(np.abs(v))) for nm, v in c.items()))
    return '\n'.join(L)


# ------------------------------------------------------------------------------------------------ figures
BLUE, GREY = '#1f6fb2', '#8a8f98'


def fig_traces(res, path):
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    res = [r for r in res if 'loom_expand' in r['keys']]
    fig, ax = plt.subplots(len(res), 5, figsize=(17, 2.7 * len(res)), squeeze=False)
    for i, r in enumerate(res):
        K = r['keys']['loom_expand']; t = K['rel']; e = K['out'][MAIN_OUT]['weights'][MAIN]; q = np.percentile(e['sur'], [2.5, 97.5])
        for j, (nm, lab) in enumerate((('axons', None), ('whisk', 'whisking (z)'), ('face', 'whisker-pad motion (z)'), ('ballvid', 'running: ball-surface motion (z)'), ('pupil', 'pupil (z)'))):
            a = ax[i, j]; mu, se, ref = K['traces'][nm]
            a.axvspan(0, 1, color='k', alpha=0.06, lw=0); a.axvline(0, color='k', lw=0.6, ls=':')
            a.plot(t, ref, color=GREY, lw=2, label='grey screen, same behaviour')
            a.fill_between(t, mu - se, mu + se, color=BLUE, alpha=0.2, lw=0); a.plot(t, mu, color=BLUE, lw=1.5, label='expanding loom (mean +- SEM)')
            a.spines[['top', 'right']].set_visible(False)
            if nm == 'axons':
                a.set_title('%s: left over %+.3f dF/F\nbehaviour alone gives %+.3f to %+.3f' % (r['name'][6:], e['left'], q[0], q[1]), fontsize=9)
                a.set_ylabel('axon dF/F (change)', fontsize=8)
            else: a.set_title(lab, fontsize=9)
            if i == len(res) - 1: a.set_xlabel('s from loom onset')
            if i == 0 and j == 0: a.legend(fontsize=7, frameon=False)
    fig.suptitle('Axons at the expanding loom vs grey-screen moments with the same behaviour time course (shaded 0-1 s: disc on screen)', fontsize=11)
    fig.tight_layout(); fig.savefig(path, dpi=150); plt.close(fig)


def fig_summary(path):
    """both time windows; per recording and mean from the fine-bin run, black bar = range of the mean over 2 binnings x 2 matching methods"""
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    runs = [pickle.load(open(os.path.join(OUT, f), 'rb')) for f in ('results.pkl', 'results_fine.pkl')]
    res = runs[1]; have = [r for r in res if 'loom_expand' in r['keys']]
    labels = [l for l, _ in LEVELS if l != '+ brain motion']; markers = ['o', 's', '^', 'D', 'v']
    names = ['nothing\n(plain grey)', 'whisking\n+ face', '+ running', '+ pupil\nbefore onset', '+ pupil\nduring loom']
    fig, axs = plt.subplots(1, 2, figsize=(13, 5.2), sharey=True)
    for a, oname, what in zip(axs, ('0-2 s', '0-4 s'), ('First 2 s', 'Whole 0-4 s')):
        spread = {}
        for x, label in enumerate(labels):
            v, N, _ = pool_over(res, 'loom_expand', lambda K: (K['out'][oname]['weights'][label]['left'], K['out'][oname]['weights'][label]['sur']))
            vals = []
            for run in runs:
                for method in ('weights', 'nearest'):
                    got = [r['keys']['loom_expand']['out'][oname][method][label]['left'] for r in run
                           if 'loom_expand' in r['keys'] and label in r['keys']['loom_expand']['out'][oname][method]]
                    if got: vals.append(np.mean(got))
            spread[label] = (min(vals), max(vals))
            q = np.percentile(N, [2.5, 97.5])
            a.fill_between([x - 0.36, x + 0.36], q[0], q[1], color=GREY, alpha=0.35, lw=0, label='behaviour alone would give (95 %)' if x == 0 else None)
            a.plot([x - 0.28, x + 0.18], [v, v], color=BLUE, lw=3, label='mean of recordings' if x == 0 else None)
            a.plot([x + 0.27, x + 0.27], spread[label], color='k', lw=2, label='mean, range over 4 method variants' if x == 0 else None)
            for i, r in enumerate(have):
                a.plot(x - 0.2 + 0.11 * i, r['keys']['loom_expand']['out'][oname]['weights'][label]['left'], markers[i % 5], color=BLUE, mfc='white', ms=6,
                       label=r['name'][6:] if x == 0 else None)
        a.axhline(0, color='k', lw=0.6); a.set_xticks(range(len(labels))); a.set_xticklabels(names, fontsize=8)
        a.set_xlabel('behaviour matched (cumulative)'); a.spines[['top', 'right']].set_visible(False)
        raw = spread['nothing'][1]
        a.set_title('%s: loom %+.2f; %+.2f to %+.2f left with whisking, running, pupil before\n(%+.2f to %+.2f if pupil during is matched too)' % (
            what, raw, *spread['+ pupil before'], *spread['+ pupil during']), fontsize=9.5)
    axs[0].set_ylabel('expanding loom minus matched grey screen, dF/F'); axs[1].legend(fontsize=7, frameon=False, ncol=2)
    fig.tight_layout(); fig.savefig(path, dpi=150); plt.close(fig)


def early_controls():
    """the same grey weights applied to single ROIs, blebs and rejected ROIs, for the early (0-2 s) left-over"""
    lines = []
    for name in recordings():
        R = Rec(name); pool = R.controls(); blebs = load_blebs(R)
        on = R.bins(R.on_t[R.on_key == 'loom_expand'])
        on = on[np.isfinite(R.feats(LEVELS[-1][1], on)).all(1) & np.isfinite(R.evoked(R.P, on))]
        for label in ('+ pupil before', '+ pupil during'):
            w = Matcher(R, dict(LEVELS)[label], pool).weights(on)
            line = '%s %-15s' % (name[6:], label)
            for nm, D in (('ROIs', R.S.dff[R.sel]), ('blebs', blebs), ('rejected', None if R.S.rej is None else R.S.rej['dff'])):
                if D is None: continue
                v = []
                for x in D:
                    x = x if nm == 'blebs' else hp(x.astype(float))
                    v.append(np.nanmean(R.evoked(x, on, OUTCOMES['0-2 s'])) - w @ np.nan_to_num(R.evoked(x, pool, OUTCOMES['0-2 s'])))
                v = np.array(v)
                line += ' | %s median %+.3f, %d/%d > 0' % (nm, np.median(v), (v > 0).sum(), len(v))
            lines.append(line); print(line, flush=True)
    open(os.path.join(OUT, 'controls_early.txt'), 'w').write('\n'.join(lines))


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    if sys.argv[1:] == ['controls']:
        early_controls(); sys.exit()
    tag = '_fine' if FINE else ''
    pk = os.path.join(OUT, 'results%s.pkl' % tag)
    if sys.argv[1:] == ['figures'] and os.path.exists(pk):
        res = pickle.load(open(pk, 'rb'))
    else:
        res = [run_one(n) for n in recordings()]
        pickle.dump(res, open(pk, 'wb'))
    txt = report(res); print(txt)
    open(os.path.join(OUT, 'results%s.txt' % tag), 'w').write(txt)
    fig_traces(res, os.path.join(OUT, 'loom_vs_grey_traces%s.png' % tag))
    if all(os.path.exists(os.path.join(OUT, f)) for f in ('results.pkl', 'results_fine.pkl')):
        fig_summary(os.path.join(OUT, 'loom_vs_grey_summary.png'))
    print('\nsaved to', OUT)
