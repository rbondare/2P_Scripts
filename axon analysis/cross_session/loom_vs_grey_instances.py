"""Expanding loom vs REAL grey-screen instances: every loom trial gets its own grey moments with a pupil change like its own (same size, same timing),
and the same whisking, face motion, running, eye movements, eyelid and jaw.  (2026-11-30, follow-up of loom_vs_grey.py)
Grey periods: the spontaneous block at the start; in recordings without one, the 2 min grey before the expanding loom (see GREY_CHOICES).

usage:  miniforge3\\python.exe loom_vs_grey_instances.py [design|figures]
        design  = compare the matching rules on behaviour balance only (the axon trace is not used) -> design_check.txt
        (none)  = run -> instances.txt, instances.pkl, loom_vs_grey_instances.png, loom_vs_grey_instances_all_signals.png
        figures = redraw from instances.pkl

Matching (main rule), per loom trial: grey windows (any start time, 0.2 s steps) are ranked mainly on the pupil change curve (every 0.2 s up to 2.4 s,
same units at every time) together with the whole behaviour time course; of the m closest, KNN at least MIN_SEP s apart are taken, adjusted so that
the AVERAGE over trials agrees too.  The trial's grey counterpart is their mean, so blue and grey have the same number of trials and their shading is
built the same way (SEM over trials).  Chance: the same matching applied to simulated axons that are behaviour only (its mean is not zero).
"""
import os, sys, pickle, warnings
import numpy as np
from scipy.ndimage import median_filter

warnings.filterwarnings('ignore', category=RuntimeWarning)
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'paper_figures'))
import loom_vs_grey as L
from loom_vs_grey import xc, DT, OUTCOMES, p_two
from matched_behaviour import _cum, ridge
from stim_response import fit_ridge, predict
from event_triggered import detect_saccades

OUT = L.OUT
L.STEP = 1                      # grey windows may start at every 0.2 s bin: a grey dilation must be able to line up exactly with the loom's
BINS = [(-2, 0), (0, 0.4), (0.4, 0.8), (0.8, 1.4), (1.4, 2.4), (2.4, 4)]          # level of whisking etc. in time bins
PUP_BINS = [(k * 0.2, k * 0.2 + 0.2) for k in range(12)] + [(2.4, 3.2), (3.2, 4.0)]   # pupil: CHANGE from -1..0 s, every 0.2 s
PUP_BASE, PUP_PEAK = (-1.0, 0.0), (0.4, 2.0)
KNN, MIN_SEP, N_SUR = 3, 4.0, 500
MOVE = ['whisk', 'face', 'body', 'ballvid']
LEVELS = [('whisking, running, pupil', MOVE),
          ('+ eye movements', MOVE + ['eyespeed', 'sacc']),
          ('+ eyelid, jaw', MOVE + ['eyespeed', 'sacc', 'eyelid', 'jaw'])]
MAIN = '+ eyelid, jaw'
# w_cand / w = weight of the pupil change when ranking candidates / when balancing the average (a movement signal counts 1, or sig); rise = a candidate must
# have a pupil rise >= rise x the trial's, at the time of the trial's own peak; m = candidates per trial; gamma = price of a candidate far from its trial
FACE4 = dict(whisk=4.0, face=4.0)
# main = what was asked for (every instance has a rise at least as big as its trial's), with whisking and face motion weighted up so that they stay matched
RULES = {'main': dict(w_cand=64, w=64, rise=1.0, m=150, gamma=0.0, knn=KNN, sig=FACE4),
         'as big, all signals equal': dict(w_cand=200, w=200, rise=1.0, m=150, gamma=0.0, knn=KNN),
         'as big, whisking tightest': dict(w_cand=64, w=64, rise=1.0, m=150, gamma=0.0, knn=KNN, sig=dict(whisk=12.0, face=12.0)),
         'as big, 1 instance per trial': dict(w_cand=64, w=64, rise=1.0, m=150, gamma=0.0, knn=1, sig=FACE4),
         'curve matched, no threshold': dict(w_cand=200, w=200, rise=None, m=150, gamma=0.0, knn=KNN),
         'curve matched loosely': dict(w_cand=200, w=64, rise=None, m=60, gamma=0.1, knn=KNN),
         'pupil rise NOT matched': dict(w_cand=0, w=0, rise=None, m=60, gamma=0.1, knn=KNN, sig=FACE4)}
W_PUPIL_WEIGHTS = 3000          # check with another method: one set of weights over all grey windows, pupil change first (whisking / face x4)
WEIGHTS = 'weighted grey, pupil first'


def signal_weights(names, sig=None):
    '''weight of every movement feature (a signal counts the same whatever its number of bins) and of the pupil level before'''
    return np.r_[np.concatenate([np.full(len(BINS), (sig or {}).get(nm, 1.0) / len(BINS)) for nm in names]), 1.0]


# ------------------------------------------------------------------------------------------------ signals and features
def add_eye(R):
    """eye speed, saccades, eyelid opening, jaw motion on the 5 Hz grid, z-scored like the other behaviour"""
    X = R.S.X; tc = np.asarray(X['tcam'], float)
    ae = np.atleast_2d(np.asarray(X['PupilAzElRaw'], float)); ae = ae if ae.shape[0] == 2 else ae.T
    bad = np.asarray(X['PupilBad'], float) > 0
    ts, _ = detect_saccades(tc, ae[0], ae[1], bad)
    a, e = (median_filter(np.where(np.isfinite(v), v, np.nanmedian(v)), 5) for v in ae)
    speed = np.r_[0.0, np.hypot(np.diff(a), np.diff(e))] / np.r_[1.0, np.diff(tc)]
    speed[np.convolve(bad.astype(float), np.ones(25), 'same') > 0] = np.nan          # blink / bad-pupil frames and 0.25 s around them
    new = dict(eyespeed=np.log1p(xc.bin_rows(tc, speed, R.S.edges)[0]),
               sacc=np.histogram(ts, R.S.edges)[0].astype(float),
               eyelid=xc.bin_rows(tc, np.asarray(X['EyeLidOpening'], float), R.S.edges)[0],
               jaw=xc.bin_rows(tc, np.log(np.maximum(np.asarray(X['JawME'], float), 1e-6)), R.S.edges)[0])
    for k, v in new.items():
        R.beh[k] = L.zs(np.asarray(v, float)); R.cum[k] = _cum(R.beh[k])
    R.n_sacc = len(ts)


def move_feats(R, names, idx):
    return np.stack([R.win(R.cum[b], idx, w) for b in names for w in BINS], 1)


def pupil_feats(R, idx):
    """change of the pupil from its level just before, in time bins"""
    base = R.win(R.cum['pupil'], idx, PUP_BASE)
    return np.stack([R.win(R.cum['pupil'], idx, w) - base for w in PUP_BINS], 1)


def pupil_at(R, idx, lag_s):
    """pupil change (from -1..0 s) around lag_s after each start (0.6 s mean)"""
    return R.win(R.cum['pupil'], idx, (lag_s - 0.2, lag_s + 0.4)) - R.win(R.cum['pupil'], idx, PUP_BASE)


def pupil_peak(R, idx):
    """per window: size of the highest pupil change 0.4..2 s after the start, and when it is"""
    lags = np.arange(PUP_PEAK[0], PUP_PEAK[1] + 1e-6, DT)
    V = np.stack([pupil_at(R, idx, l) for l in lags], 1)
    j = np.nanargmax(np.where(np.isfinite(V), V, -1e9), 1)
    return V[np.arange(len(idx)), j], lags[j]


def all_feats(R, names, idx):
    """columns: movement signals, pupil level before, pupil change"""
    return np.concatenate([move_feats(R, names, idx), R.win(R.cum['pupil'], idx, (-2.0, 0.0))[:, None], pupil_feats(R, idx)], 1)


# which grey-screen periods may be used.  MAIN_GREY (asked for): the spontaneous block; only where there is none, the 2 min grey before the expanding loom.
# Never the waits between trials.  The other choices are kept as a comparison.
MAIN_GREY = 'spont, else before expanding loom'
GREY_CHOICES = {MAIN_GREY: lambda spont, w: w == 'spont' if spont else w == ('pre', 'loom_expand'),
                'spont, else before any loom block': lambda spont, w: w == 'spont' if spont else w[0] == 'pre',
                'spont, else before + after expanding': lambda spont, w: w == 'spont' if spont else w[1] == 'loom_expand',
                'all grey periods': lambda spont, w: True}


def grey_periods(R, choice):
    spont = any(w[0] == 'spont' for w in R.grey_what)
    keep = GREY_CHOICES[choice]
    return [(p, w) for p, w in zip(R.grey, R.grey_what) if keep(spont, 'spont' if w[0] == 'spont' else w)]


class Pool:
    """grey candidates of one recording"""
    def __init__(self, R, choice=MAIN_GREY):
        self.periods = grey_periods(R, choice)
        full = R.grey; R.grey = [p for p, _ in self.periods]; base = R.controls(); R.grey = full
        ok = np.isfinite(all_feats(R, LEVELS[-1][1], base)).all(1) & np.isfinite(pupil_peak(R, base)[0])
        self.idx = base[ok]


def trials(R):
    """expanding-loom onsets with every signal present"""
    on = R.bins(R.on_t[R.on_key == 'loom_expand'])
    ok = np.isfinite(all_feats(R, LEVELS[-1][1], on)).all(1) & np.isfinite(R.evoked(R.P, on)) & np.isfinite(pupil_peak(R, on)[0])
    return on[ok], int(len(on))


# ------------------------------------------------------------------------------------------------ matching
def match(R, pool, on, names, w_cand, w, rise, m, gamma, knn, sig=None):
    """for every trial: indices into pool.idx of its grey instances; also the standardised features of trials and pool.
    Every trial keeps its own m closest candidates; which knn of them are taken is then adjusted so that the AVERAGE time course over trials agrees too.
    Behaviour only."""
    A = all_feats(R, names, np.arange(R.nb)); A = A[np.isfinite(A).all(1)]
    mu, sd = A.mean(0), A.std(0) + 1e-9
    k = len(PUP_BINS); sd[-k:] = sd[-k + 6]        # one common scale (that of the change 1.2 s after) for the pupil change: a mismatch counts the same at every time
    Zr, Zf = (all_feats(R, names, pool.idx) - mu) / sd, (all_feats(R, names, on) - mu) / sd
    # every signal counts the same, whatever its number of bins; the pupil change counts w (balancing) or w_cand (ranking) times
    base_w = signal_weights(names, sig)
    wc = np.r_[base_w, np.full(k, w_cand / k)]
    wb = np.r_[base_w, np.full(k, w / k)]
    r_on, t_on = pupil_peak(R, on); sep = int(round(MIN_SEP / DT)); n = len(on); cands, dists, picks, short = [], [], [], 0

    def apart(j, others): return all(abs(pool.idx[j] - pool.idx[g]) >= sep for g in others)

    for i in range(n):
        d = ((Zr - Zf[i]) ** 2) @ wc
        if rise is not None:                                # as big a rise AT THE SAME TIME as this trial's own peak
            v = pupil_at(R, pool.idx, t_on[i]); ok = v >= rise * r_on[i]
            if ok.sum() < 10 * knn:                        # hardly any grey rise that big: take the biggest there are
                ok = v >= np.sort(v)[-10 * knn]; short += 1
            d = np.where(ok, d, np.inf)
        c = []                                             # candidates: closest first, start times at least 1 s apart
        for j in np.argsort(d):
            if not np.isfinite(d[j]) or len(c) == m: break
            if all(abs(pool.idx[j] - pool.idx[g]) >= int(round(1.0 / DT)) for g in c): c.append(int(j))
        got = []
        for j in c:
            if apart(j, got): got.append(j)
            if len(got) == knn: break
        cands.append(np.array(c)); dists.append((((Zr - Zf[i]) ** 2) @ wb)[c]); picks.append(got)
    res = np.mean([Zf[i] - Zr[picks[i]].mean(0) for i in range(n)], 0)
    for _ in range(30):
        changed = False
        for i in range(n):
            c, dc = cands[i], dists[i]
            for slot in range(len(picks[i])):
                cur = picks[i][slot]; others = picks[i][:slot] + picks[i][slot + 1:]
                new_res = res[None, :] + (Zr[cur][None, :] - Zr[c]) / (len(picks[i]) * n)
                cost = (new_res ** 2) @ wb + gamma * dc / n ** 2
                cost[[not apart(j, others) for j in c]] = np.inf
                best = int(np.argmin(cost))
                now = (res ** 2) @ wb + gamma * dc[np.flatnonzero(c == cur)[0]] / n ** 2
                if cost[best] < now - 1e-12:
                    res = new_res[best]; picks[i][slot] = int(c[best]); changed = True
        if not changed: break
    return picks, Zf, Zr, short


def counterpart(values, picks):
    """values at the pool windows -> one number (or row) per trial: mean over the trial's grey instances"""
    return np.stack([np.nanmean(values[p], 0) for p in picks])


def pupil_weights(R, pool, on, Zr, Zf):
    """non-negative weights over all grey windows (sum 1) so that their mean pupil change and behaviour equal the loom trials' mean, pupil change first"""
    k = len(PUP_BINS)
    sw = np.sqrt(np.r_[signal_weights(LEVELS[-1][1], FACE4), np.full(k, W_PUPIL_WEIGHTS / k)])
    return L.simplex_weights(Zr * sw, np.mean(Zf * sw, 0), 0.3)


def pupil_curves(R, pool, on, picks=None, wgt=None):
    """mean pupil change -1..4 s: loom trials, the grey comparison"""
    rel = np.arange(int(-1 / DT), int(4 / DT) + 1); b = rel * DT < -1e-6
    f = np.nanmean(traces_at(R, R.beh['pupil'], on, rel, b), 0); M = traces_at(R, R.beh['pupil'], pool.idx, rel, b)
    if picks is not None: g = np.nanmean(counterpart(M, picks), 0)
    else: fin = np.isfinite(M); g = (wgt @ np.where(fin, M, 0)) / (wgt @ fin.astype(float))
    return f, g


def peak_share(curves):
    """peak of the mean grey pupil change as a share of the loom's (curves = list of (loom, grey) per recording)"""
    f, g = (np.mean([c[i] for c in curves], 0) for i in (0, 1))
    t = np.arange(int(-1 / DT), int(4 / DT) + 1) * DT; s = (t > 0.3) & (t < 2.1)
    return float(g[s].max() / f[s].max())


def traces_at(R, x, idx, rel, base=None):
    ii = idx[:, None] + rel[None, :]; o = np.full(ii.shape, np.nan); v = (ii >= 0) & (ii < R.nb); o[v] = x[ii[v]]
    if base is not None: o = o - np.nanmean(o[:, base], 1, keepdims=True)
    return o


def sem(M): return np.nanstd(M, 0, ddof=1) / np.sqrt(np.isfinite(M).sum(0))


# ------------------------------------------------------------------------------------------------ compare the rules (no axon data)
def design():
    names = LEVELS[-1][1]
    recs = []
    for n in L.recordings():
        R = L.Rec(n); add_eye(R); recs.append((R, Pool(R), trials(R)[0]))
    rel = np.arange(int(-1 / DT), int(4 / DT) + 1); t = rel * DT
    T = ['matching rules compared on behaviour only (the axon trace is not used).  Units: those of the plots (z of each signal in its recording).',
         'mean (loom - grey) in 0.2..2 s after onset of the mean time course over recordings, per signal (+ = the loom has more); pupil: peak of the change', '',
         '%-34s' % 'rule' + ''.join('%9s' % x for x in names) + '   pupil peak loom/grey: all, then per recording']
    early = (t >= 0.2 - 1e-6) & (t <= 2.0 + 1e-6); s = (t > 0.3) & (t < 2.1)
    for label, rule in list(RULES.items()) + [(WEIGHTS, None)]:
        curves = {nm: [] for nm in names + ['pupil']}
        for R, pool, on in recs:
            if rule is None:
                _, Zf, Zr, _ = match(R, pool, on, names, **RULES['main']); wgt = pupil_weights(R, pool, on, Zr, Zf)
            else: picks = match(R, pool, on, names, **rule)[0]
            for nm in curves:
                b = (t >= PUP_BASE[0] - 1e-6) & (t < -1e-6) if nm == 'pupil' else None
                f = np.nanmean(traces_at(R, R.beh[nm], on, rel, b), 0); M = traces_at(R, R.beh[nm], pool.idx, rel, b)
                if rule is None: fin = np.isfinite(M); g = (wgt @ np.where(fin, M, 0)) / (wgt @ fin.astype(float))
                else: g = np.nanmean(counterpart(M, picks), 0)
                curves[nm].append((f, g))
        mm = {k: (np.mean([c[0] for c in v], 0), np.mean([c[1] for c in v], 0)) for k, v in curves.items()}
        T.append('%-34s' % label + ''.join('%+9.3f' % (mm[nm][0] - mm[nm][1])[early].mean() for nm in names)
                 + '   %.2f/%.2f  ' % (mm['pupil'][0][s].max(), mm['pupil'][1][s].max())
                 + ' '.join('%.2f/%.2f' % (f[s].max(), g[s].max()) for f, g in curves['pupil']))
    txt = '\n'.join(T); print(txt)
    open(os.path.join(OUT, 'design_check.txt'), 'w').write(txt)


# ------------------------------------------------------------------------------------------------ run
def surrogates(R, n, seed):
    """simulated axons that are behaviour only (as in loom_vs_grey, now including the eye, eyelid and jaw signals)"""
    lags = (np.arange(-1.0, 3.01, 0.4) / DT).round().astype(int)
    X = np.concatenate([np.stack([np.roll(R.beh[b], -l) for l in lags], 1) for b in LEVELS[-1][1] + ['pupil']], 1)
    X = np.where(np.isfinite(X), X, 0.0)
    tr = np.isfinite(R.P).copy()
    for i in R.bins(R.on_t): tr[max(i - int(3 / DT), 0):i + int(12 / DT)] = False
    tr |= R.grey_bins & np.isfinite(R.P)
    yhat = predict(fit_ridge(np.where(tr[:, None], X, np.nan), np.where(tr, R.P, np.nan)), X)
    res = R.P - yhat; r0 = np.where(np.isfinite(res), res, 0.0); f0 = np.fft.rfft(r0 - r0.mean()); sdr = r0.std(); rng = np.random.default_rng(seed)
    for _ in range(n):
        s = np.fft.irfft(np.abs(f0) * np.exp(1j * rng.uniform(0, 2 * np.pi, len(f0))), R.nb); s *= sdr / (s.std() + 1e-12)
        yield np.where(np.isfinite(yhat), yhat + s, np.nan)


SHOW = ['axons', 'pupil', 'whisk', 'face', 'body', 'ballvid', 'eyespeed', 'sacc', 'eyelid', 'jaw']


def run_one(name):
    R = L.Rec(name); add_eye(R); pool = Pool(R); on, n_all = trials(R)
    sur = list(surrogates(R, N_SUR, 7)); blebs = L.load_blebs(R)
    out = dict(name=name, n=len(on), n_all=n_all, grey_s=float(sum(b - a for (a, b), _ in pool.periods)), n_sacc=R.n_sacc, levels={},
               periods=[(float(a - R.S.tca[0]) / 60, float(b - R.S.tca[0]) / 60, '%s %s' % w) for (a, b), w in pool.periods], loom_min=[float(v) / 60 for v in (on.min() * DT + R.e0 - R.S.tca[0], on.max() * DT + R.e0 - R.S.tca[0])])
    rel = np.arange(int(-3 / DT), int(6 / DT) + 1); t = rel * DT
    y = {o: R.evoked(R.P, on, w) for o, w in OUTCOMES.items()}
    yr = {o: R.evoked(R.P, pool.idx, w) for o, w in OUTCOMES.items()}
    ys = {o: np.stack([R.evoked(s, on, w) for s in sur]) for o, w in OUTCOMES.items()}
    rs = {o: np.stack([R.evoked(s, pool.idx, w) for s in sur]) for o, w in OUTCOMES.items()}
    out['plain'] = {o: float(np.mean(y[o]) - np.nanmean(yr[o])) for o in OUTCOMES}
    jobs = [(label, names, RULES['main']) for label, names in LEVELS]
    jobs += [(label, LEVELS[-1][1], rule) for label, rule in RULES.items() if label != 'main']
    for label, names, rule in jobs:
        picks, Zf, Zr, short = match(R, pool, on, names, **rule)
        e = dict(short=short, n_unique=len({j for p in picks for j in p}), out={}, pupil=pupil_curves(R, pool, on, picks=picks))
        diffZ = Zf - counterpart(Zr, picks)
        for o in OUTCOMES:
            g = counterpart(yr[o], picks); beta, _ = ridge(Zr, yr[o], 0.05)
            null = np.array([np.nanmean(a - counterpart(r, picks)) for a, r in zip(ys[o], rs[o])])
            null_c = null - np.array([np.nanmean(diffZ @ ridge(Zr, r, 0.05)[0]) for r in rs[o]])
            e['out'][o] = dict(loom=float(np.mean(y[o])), grey=float(np.nanmean(g)), left=float(np.nanmean(y[o] - g)), trial=y[o] - g, null=null,
                               left_c=float(np.nanmean(y[o] - g - diffZ @ beta)), null_c=null_c, y=y[o], g=g)
            if label == MAIN:                                   # per trial, for the regression: also the same two numbers for every behaviour-only axon
                e['out'][o]['sur_y'] = ys[o]; e['out'][o]['sur_g'] = np.stack([counterpart(r, picks) for r in rs[o]])
        if label == MAIN:
            # time courses: loom trials, their grey counterparts and the paired difference
            base = (t >= -2 - 1e-6) & (t < -1e-6); pbase = (t >= PUP_BASE[0] - 1e-6) & (t < -1e-6); tr = {}
            for nm in SHOW:
                x = R.P if nm == 'axons' else R.beh[nm]; bb = base if nm == 'axons' else pbase if nm == 'pupil' else None
                foc = traces_at(R, x, on, rel, bb); ref = counterpart(traces_at(R, x, pool.idx, rel, bb), picks)
                tr[nm] = (np.nanmean(foc, 0), sem(foc), np.nanmean(ref, 0), sem(ref))
                if nm == 'axons': tr['diff'] = (np.nanmean(foc - ref, 0), sem(foc - ref))
                if nm == 'axons': e['axon_trials'] = (foc, ref)        # every trial: loom trace and the mean trace of its grey instances
                if nm == 'pupil':                                       # per trial: highest pupil change of the loom trial and of its grey instances
                    s_ = (t >= PUP_PEAK[0] - 1e-6) & (t <= PUP_PEAK[1] + 1e-6); every = traces_at(R, x, pool.idx, rel, bb)
                    e['trial_peak'] = (np.nanmax(foc[:, s_], 1), np.array([np.nanmean(np.nanmax(every[np.array(p_)][:, s_], 1)) for p_ in picks]))
            e['traces'] = tr
            # the same instances applied to every ROI, bleb and rejected ROI by itself (0-2 s)
            ctl = {}
            for nm, D in (('ROIs', R.S.dff[R.sel]), ('blebs', blebs), ('rejected ROIs', None if R.S.rej is None else R.S.rej['dff'])):
                if D is None: continue
                v = []
                for x in D:
                    x = x if nm == 'blebs' else L.hp(x.astype(float))
                    v.append(np.nanmean(R.evoked(x, on, OUTCOMES['0-2 s']) - counterpart(R.evoked(x, pool.idx, OUTCOMES['0-2 s']), picks)))
                ctl[nm] = np.array(v)
            e['controls'] = ctl
        out['levels'][label] = e
    # check with a different method: weights over all grey windows (as loom_vs_grey.py), same features as the main rule
    _, Zf, Zr, _ = match(R, pool, on, LEVELS[-1][1], **RULES['main'])
    wgt = pupil_weights(R, pool, on, Zr, Zf)
    e = dict(out={}, n_eff=float(1 / np.sum(wgt ** 2)), pupil=pupil_curves(R, pool, on, wgt=wgt))
    for o in OUTCOMES:
        left = float(np.mean(y[o]) - wgt @ np.nan_to_num(yr[o]))
        null = ys[o].mean(1) - np.nan_to_num(rs[o]) @ wgt
        e['out'][o] = dict(loom=float(np.mean(y[o])), grey=float(wgt @ np.nan_to_num(yr[o])), left=left, null=null, left_c=left, null_c=null)
    out['levels'][WEIGHTS] = e
    out['t'] = t
    # the same main rule with the other choices of grey periods
    out['grey_choice'] = {}
    for choice in GREY_CHOICES:
        P2 = Pool(R, choice); picks = match(R, P2, on, LEVELS[-1][1], **RULES['main'])[0]
        e = dict(grey_s=float(sum(b - a for (a, b), _ in P2.periods)), pupil=pupil_curves(R, P2, on, picks=picks), out={})
        for o, w in OUTCOMES.items():
            yr2 = R.evoked(R.P, P2.idx, w); g = counterpart(yr2, picks)
            null = np.array([np.nanmean(a - counterpart(R.evoked(s, P2.idx, w), picks)) for a, s in zip(ys[o], sur)])
            e['out'][o] = dict(left=float(np.nanmean(y[o] - g)), median=float(np.nanmedian(y[o] - g)), above=int((y[o] > g).sum()), null=null, trial=y[o] - g)
        out['grey_choice'][choice] = e
    print(name, 'done', flush=True)
    return out


def pooled(res, label, oname, key, nkey):
    obs = float(np.mean([r['levels'][label]['out'][oname][key] for r in res]))
    null = np.mean(np.stack([r['levels'][label]['out'][oname][nkey] for r in res]), 0)
    return obs, null


def report(res):
    T = ['main rule: %s, %d grey instances per loom trial, at least %g s apart' % (RULES['main'], KNN, MIN_SEP)]
    for r in res:
        T.append('\n%s: %d of %d loom trials, grey %.0f s, %d saccades in the recording' % (r['name'], r['n'], r['n_all'], r['grey_s'], r['n_sacc']))
        for label, e in r['levels'].items():
            T.append('   %-33s' % label + (' %d different grey moments, %d trials with too few big enough rises' % (e['n_unique'], e['short']) if 'n_unique' in e else ' effective n %.0f' % e['n_eff'])
                     + ' | grey pupil peak %.0f %% of loom' % (100 * peak_share([e['pupil']])))
            for oname in OUTCOMES:
                o = e['out'][oname]
                T.append('      %s: loom %+.3f, grey %+.3f, left %+.3f (behaviour only %+.3f, p %.3f) | with linear correction %+.3f (p %.3f)' % (
                    oname, o['loom'], o['grey'], o['left'], o['null'].mean(), p_two(o['null'], o['left']), o['left_c'], p_two(o['null_c'], o['left_c'])))
        a, g = r['levels'][MAIN]['trial_peak']
        T.append('   per trial pupil peak, loom vs its grey instances: r = %.2f, mean %.2f / %.2f' % (np.corrcoef(a, g)[0, 1], a.mean(), g.mean()))
        c = r['levels'][MAIN]['controls']
        T.append('   0-2 s, every trace by itself: ' + ' | '.join('%s median %+.3f, %d/%d > 0' % (nm, np.median(v), (v > 0).sum(), len(v)) for nm, v in c.items()))
    T.append('\nGREY PERIODS USED (%s), minutes into the session' % MAIN_GREY)
    for r in res:
        T.append('   %s: %s | loom trials %.1f-%.1f' % (r['name'][6:], ', '.join('%s %.1f-%.1f' % (w.replace('loom_', '').replace('spont spont', 'spontaneous'), a, b) for a, b, w in r['periods']), *r['loom_min']))
    T.append('\nCHOICE OF GREY PERIODS (main matching rule)')
    for choice in res[0]['grey_choice']:
        E = [r['grey_choice'][choice] for r in res]
        for oname in OUTCOMES:
            v = float(np.mean([e['out'][oname]['left'] for e in E])); N = np.mean(np.stack([e['out'][oname]['null'] for e in E]), 0)
            d = np.concatenate([e['out'][oname]['trial'] for e in E])
            T.append('   %-37s %s: left %+.3f (behaviour only %+.3f, p %.3f) | per rec %s | median trial %+.3f, above %d of %d | grey pupil peak %.0f %% | grey s %s' % (
                choice, oname, v, N.mean(), p_two(N, v), ' '.join('%+.3f' % e['out'][oname]['left'] for e in E), np.nanmedian(d), (d > 0).sum(), len(d),
                100 * peak_share([e['pupil'] for e in E]), ' '.join('%.0f' % e['grey_s'] for e in E)))
    T.append('\nMEAN OVER %d RECORDINGS' % len(res))
    for oname in OUTCOMES:
        T.append('   %s: loom against the grey periods used, nothing matched: %+.3f' % (oname, np.mean([r['plain'][oname] for r in res])))
    for label in res[0]['levels']:
        T.append('   %s: grey pupil peak %.0f %% of the loom\'s' % (label, 100 * peak_share([r['levels'][label]['pupil'] for r in res])))
        for oname in OUTCOMES:
            v, N = pooled(res, label, oname, 'left', 'null'); vc, Nc = pooled(res, label, oname, 'left_c', 'null_c')
            loom = np.mean([r['levels'][label]['out'][oname]['loom'] for r in res])
            per = ' '.join('%+.3f' % r['levels'][label]['out'][oname]['left'] for r in res)
            T.append('   %-33s %s: loom %+.3f, left %+.3f | behaviour only %+.3f [%+.3f %+.3f] p %.3f | corrected %+.3f p %.3f | per rec %s' % (
                label, oname, loom, v, N.mean(), *np.percentile(N, [2.5, 97.5]), p_two(N, v), vc, p_two(Nc, vc), per))
    return '\n'.join(T)


# ------------------------------------------------------------------------------------------------ figures
BLUE, GREY, RED = '#1f6fb2', '#6e737a', '#b8442c'
NAMES = dict(axons='axons', diff='loom minus its grey', pupil='pupil change (z)', whisk='whisking (z)', face='whisker-pad motion (z)',
             body='chest motion (z)', ballvid='ball-surface motion (z)', eyespeed='eye speed (z)', sacc='saccades (z)', eyelid='eyelid opening (z)', jaw='jaw motion (z)')


def rows_for(res):
    """first row: mean over recordings (shading = trial-to-trial SEM of the recordings combined), then every recording"""
    tr = {}
    for nm in SHOW + ['diff']:
        parts = [r['levels'][MAIN]['traces'][nm] for r in res]
        tr[nm] = tuple(np.mean([p[k] for p in parts], 0) if k % 2 == 0 else np.sqrt(np.sum([p[k] ** 2 for p in parts], 0)) / len(parts) for k in range(len(parts[0])))
    out = [('mean of %d recordings' % len(res), tr, {o: np.mean([r['levels'][MAIN]['out'][o]['left'] for r in res]) for o in OUTCOMES})]
    for r in res:
        out.append(('%s (%d trials)' % (r['name'][6:], r['n']), r['levels'][MAIN]['traces'], {o: r['levels'][MAIN]['out'][o]['left'] for o in OUTCOMES}))
    return out


def panel(a, t, tr, nm):
    a.axvspan(0, 1, color='k', alpha=0.06, lw=0); a.axvline(0, color='k', lw=0.6, ls=':')
    if nm == 'diff':
        mu, se = tr[nm]; a.axhline(0, color='k', lw=0.6)
        a.fill_between(t, mu - se, mu + se, color=RED, alpha=0.22, lw=0); a.plot(t, mu, color=RED, lw=1.5)
    else:
        mu, se, ref, rse = tr[nm]
        a.fill_between(t, ref - rse, ref + rse, color=GREY, alpha=0.28, lw=0); a.plot(t, ref, color=GREY, lw=1.6, label='its grey-screen instances')
        a.fill_between(t, mu - se, mu + se, color=BLUE, alpha=0.2, lw=0); a.plot(t, mu, color=BLUE, lw=1.4, label='expanding loom')
    a.spines[['top', 'right']].set_visible(False); a.tick_params(labelsize=8)


def figures(res):
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    t = res[0]['t']; rows = rows_for(res); cols = ['axons', 'diff', 'pupil', 'whisk', 'eyespeed']
    fig, ax = plt.subplots(len(rows), len(cols), figsize=(17, 2.6 * len(rows)), squeeze=False)
    for i, (title, tr, left) in enumerate(rows):
        for j, nm in enumerate(cols):
            a = ax[i, j]; panel(a, t, tr, nm)
            if j == 0: a.set_title('%s\naxons' % title, fontsize=9.5, fontweight='bold' if i == 0 else 'normal')
            elif j == 1: a.set_title('left over: %+.2f in 0-2 s, %+.2f in 0-4 s' % (left['0-2 s'], left['0-4 s']), fontsize=9.5)
            else: a.set_title(NAMES[nm], fontsize=9)
            if j < 2: a.set_ylabel('dF/F change', fontsize=8)
            if i == len(rows) - 1: a.set_xlabel('s from loom onset', fontsize=9)
        lo = min(ax[i, 0].get_ylim()[0], ax[i, 1].get_ylim()[0]); hi = max(ax[i, 0].get_ylim()[1], ax[i, 1].get_ylim()[1])
        ax[i, 0].set_ylim(lo, hi); ax[i, 1].set_ylim(lo, hi)
    ax[0, 0].legend(fontsize=7.5, frameon=False)
    v, N = pooled(res, MAIN, '0-2 s', 'left', 'null')
    loom2 = np.mean([r['levels'][MAIN]['out']['0-2 s']['loom'] for r in res])
    fig.suptitle('Expanding loom vs grey-screen instances with a pupil rise as big and the same behaviour: first 2 s, loom %+.2f, left over %+.2f dF/F '
                 '(behaviour alone would give %+.2f)\nshading = SEM over trials, blue and grey alike; grey vertical band = disc on screen' % (loom2, v, N.mean()), fontsize=11)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, 'loom_vs_grey_instances.png'), dpi=140); plt.close(fig)
    sig = ['pupil', 'whisk', 'face', 'body', 'ballvid', 'eyespeed', 'sacc', 'eyelid', 'jaw']
    fig, ax = plt.subplots(2, 5, figsize=(17, 6.2), squeeze=False)
    for a, nm in zip(ax.ravel(), sig):
        panel(a, t, rows[0][1], nm); a.set_title(NAMES[nm], fontsize=9.5)
    for a in ax[1][:-1]: a.set_xlabel('s from loom onset', fontsize=9)
    ax[0, 0].legend(fontsize=7.5, frameon=False)
    a = ax.ravel()[-1]
    for mk, r in zip('os^Dv', res):
        x, y = r['levels'][MAIN]['trial_peak']; a.plot(y, x, mk, color=BLUE, mfc='white', ms=5, label=r['name'][6:])
    lim = [min(a.get_xlim()[0], a.get_ylim()[0]), max(a.get_xlim()[1], a.get_ylim()[1])]
    a.plot(lim, lim, color='k', lw=0.8, ls=':'); a.set_xlim(lim); a.set_ylim(lim); a.legend(fontsize=6.5, frameon=False)
    a.set_title('pupil peak, one dot per loom trial', fontsize=9.5); a.set_xlabel('its grey instances (z)', fontsize=9); a.set_ylabel('loom trial (z)', fontsize=9)
    a.spines[['top', 'right']].set_visible(False); a.tick_params(labelsize=8)
    fig.suptitle('How well every matched signal agrees: expanding loom vs its grey instances, mean of %d recordings' % len(res), fontsize=11)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, 'loom_vs_grey_instances_all_signals.png'), dpi=140); plt.close(fig)
    fig_pupil_share(res, plt)
    fig_regression(res, plt)


# ------------------------------------------------------------------------------------------------ regression loom vs grey, trial by trial
def line_fit(x, y):
    """slope, intercept, r of y = loom trial on x = its grey instances (ordinary least squares)"""
    ok = np.isfinite(x) & np.isfinite(y); x, y = x[ok], y[ok]
    dx, dy = x - x.mean(), y - y.mean()
    sxx = (dx ** 2).sum()
    b = (dx * dy).sum() / sxx
    return b, y.mean() - b * x.mean(), (dx * dy).sum() / np.sqrt(sxx * (dy ** 2).sum())


def within(parts):
    """remove every recording's own mean before pooling, so that differences between recordings cannot make a relation"""
    return np.concatenate([p - np.nanmean(p) for p in parts])


def regression_stats(xs, ys, sur_x=None, sur_y=None, seed=5, n_perm=5000):
    """xs / ys: one array per recording.  One recording -> plain fit; several -> line through all trials plus the within-recording r and slope.
    p: grey values dealt out to other loom trials of the same recording.  behaviour only: the same fit on simulated axons."""
    x, y = np.concatenate(xs), np.concatenate(ys)
    b, a, r = line_fit(x, y)
    bw, _, rw = line_fit(within(xs), within(ys))
    rng = np.random.default_rng(seed)
    perm = np.array([line_fit(within([v[rng.permutation(len(v))] for v in xs]), within(ys))[2] for _ in range(n_perm)])
    out = dict(n=len(x), slope=b, icpt=a, r=r, slope_w=bw, r_w=rw, p=float((1 + (perm >= rw).sum()) / (1 + n_perm)), above=int((y > x).sum()))
    if sur_x is not None:                                        # list per recording of (draws x trials)
        fits = np.array([line_fit(np.concatenate([s[k] for s in sur_x]), np.concatenate([s[k] for s in sur_y])) for k in range(len(sur_x[0]))])
        rws = np.array([line_fit(within([s[k] for s in sur_x]), within([s[k] for s in sur_y]))[2] for k in range(len(sur_x[0]))])
        out.update(sur_slope=float(fits[:, 0].mean()), sur_icpt=float(fits[:, 1].mean()), sur_r=float(rws.mean()), sur_r_lo=float(np.percentile(rws, 2.5)), sur_r_hi=float(np.percentile(rws, 97.5)))
    return out


def regression_data(res, row):
    """row = 'pupil', '0-2 s' or '0-4 s' -> per recording: x (grey instances), y (loom trial), and the same for behaviour-only axons"""
    if row == 'pupil':
        return [r['levels'][MAIN]['trial_peak'][1] for r in res], [r['levels'][MAIN]['trial_peak'][0] for r in res], None, None
    o = [r['levels'][MAIN]['out'][row] for r in res]
    return [e['g'] for e in o], [e['y'] for e in o], [e['sur_g'] for e in o], [e['sur_y'] for e in o]


ROWS = [('pupil', 'pupil peak (z)'), ('0-2 s', 'axons, first 2 s (dF/F)'), ('0-4 s', 'axons, 0-4 s (dF/F)')]


INK, MUTED, AXIS, DOT = '#0b0b0b', '#898781', '#c3c2b7', '#2a78d6'
MARKS = 'os^D'


def boot_mean(parts, rng, n=5000):
    """95 % interval of the mean over all trials; trials are resampled within their recording"""
    draws = sum(v[rng.integers(0, len(v), (n, len(v)))].sum(1) for v in parts) / sum(len(v) for v in parts)
    return np.percentile(draws, [2.5, 97.5])


def boot_band(xs, ys, grid, rng, n=3000):
    """95 % band of the regression line through all trials, trials resampled within their recording"""
    lines = []
    for _ in range(n):
        pick = [rng.integers(0, len(x), len(x)) for x in xs]
        slope, icpt, _ = line_fit(np.concatenate([x[k] for x, k in zip(xs, pick)]), np.concatenate([y[k] for y, k in zip(ys, pick)]))
        lines.append(icpt + slope * grid)
    return np.percentile(lines, [2.5, 97.5], axis=0)


def regression_text(res):
    """per recording and pooled numbers of the trial-by-trial regression (pupil too) -> regression.txt"""
    lines = ['loom trial (y) regressed on its grey-screen instances (x), one point per loom trial; matching = main rule; grey = %s' % MAIN_GREY,
             'r within = every recording\'s own mean removed first; p = grey values dealt out to other trials of the same recording; behaviour only = same fit on simulated axons', '']
    pooled_st = {}
    for row, _ in ROWS:
        xs, ys, sx, sy = regression_data(res, row)
        for j in range(len(res) + 1):
            take = list(range(len(res))) if j == 0 else [j - 1]
            st = regression_stats([xs[k] for k in take], [ys[k] for k in take], None if sx is None else [sx[k] for k in take], None if sy is None else [sy[k] for k in take])
            if j == 0: pooled_st[row] = st
            lines.append('%-6s %-20s n %2d | slope %5.2f intercept %+.3f r %.2f | within: slope %5.2f r %.2f p %.4f | loom above grey %d/%d%s' % (
                row, 'all recordings' if j == 0 else res[j - 1]['name'][6:], st['n'], st['slope'], st['icpt'], st['r'], st['slope_w'], st['r_w'], st['p'], st['above'], st['n'],
                '' if sx is None else ' | behaviour only: slope %.2f intercept %+.3f r within %.2f [%.2f %.2f]' % (st['sur_slope'], st['sur_icpt'], st['sur_r'], st['sur_r_lo'], st['sur_r_hi'])))
    return lines, pooled_st


def fig_regression(res, plt):
    """average response over all trials; then per time window: do trials follow their grey (regression) and is anything left (difference per trial)"""
    lines, st_all = regression_text(res)
    rng = np.random.default_rng(3); t = res[0]['t']; names = [r['name'][6:] for r in res]
    loom = np.concatenate([r['levels'][MAIN]['axon_trials'][0] for r in res]); grey = np.concatenate([r['levels'][MAIN]['axon_trials'][1] for r in res])
    ntr = len(loom)
    fig = plt.figure(figsize=(13, 14))
    gs = fig.add_gridspec(3, 2, width_ratios=[1, 1.2], height_ratios=[0.82, 1, 1], hspace=0.42, wspace=0.24, left=0.075, right=0.975, top=0.928, bottom=0.075)

    def clean(a):
        a.spines[['top', 'right']].set_visible(False); a.spines[['left', 'bottom']].set_color(AXIS); a.tick_params(labelsize=9, color=AXIS, labelcolor=INK)

    def title(a, question, answer):
        a.set_title(question, fontsize=12, fontweight='bold', color=INK, loc='left', pad=24)
        a.text(0, 1.022, answer, transform=a.transAxes, fontsize=10, color='#52514e', ha='left', va='bottom')

    # ---- average over all trials
    a = fig.add_subplot(gs[0, 0]); clean(a)
    for M, c, lab in ((grey, GREY, 'its grey-screen instances'), (loom, DOT, 'expanding loom')):
        mu, se = np.nanmean(M, 0), sem(M); a.fill_between(t, mu - se, mu + se, color=c, alpha=0.2, lw=0); a.plot(t, mu, color=c, lw=2, label=lab)
    a.axvspan(0, 1, color=INK, alpha=0.05, lw=0); a.axvline(0, color=INK, lw=0.7, ls=':'); a.set_xlim(-3, 6)
    a.legend(fontsize=9, frameon=False, loc='upper right'); a.set_xlabel('s from loom onset', fontsize=9.5); a.set_ylabel('axon dF/F change', fontsize=9.5)
    s = (t >= 0) & (t <= 4)
    title(a, 'Average response, all %d trials' % ntr, 'peak %.2f at the loom, %.2f in grey  (shading: SEM over trials)' % (np.nanmean(loom, 0)[s].max(), np.nanmean(grey, 0)[s].max()))
    d_ax = fig.add_subplot(gs[0, 1]); clean(d_ax)
    D = loom - grey; mu, se = np.nanmean(D, 0), sem(D)
    d_ax.fill_between(t, mu - se, mu + se, color=RED, alpha=0.2, lw=0); d_ax.plot(t, mu, color=RED, lw=2); d_ax.axhline(0, color=MUTED, lw=1)
    d_ax.axvspan(0, 1, color=INK, alpha=0.05, lw=0); d_ax.axvline(0, color=INK, lw=0.7, ls=':'); d_ax.set_xlim(-3, 6)
    d_ax.set_ylim(a.get_ylim()[0] - 0.06, a.get_ylim()[1] - 0.06); d_ax.set_xlabel('s from loom onset', fontsize=9.5); d_ax.set_ylabel('loom minus grey, dF/F', fontsize=9.5)
    title(d_ax, 'Loom minus its grey, over time', 'mean of %d trial differences (SEM); dips at 0 because grey already rises before it' % ntr)

    handles = []
    for row, (okey, what) in enumerate((('0-2 s', 'first 2 s'), ('0-4 s', '0-4 s')), start=1):
        xs, ys, _, _ = regression_data(res, okey); st = st_all[okey]
        x, y = np.concatenate(xs), np.concatenate(ys)
        lim = [min(x.min(), y.min()) - 0.06, max(x.max(), y.max()) + 0.06]
        # ---- regression
        a = fig.add_subplot(gs[row, 0]); clean(a)
        a.plot(lim, lim, color=MUTED, lw=1.2, ls=':', label='loom = grey')
        grid = np.linspace(x.min(), x.max(), 100); band = boot_band(xs, ys, grid, rng)
        a.fill_between(grid, band[0], band[1], color=INK, alpha=0.11, lw=0, label='95 % band of the line')
        a.plot(grid, st['icpt'] + st['slope'] * grid, color=INK, lw=2, label='regression')
        for k in range(len(res)): a.plot(xs[k], ys[k], MARKS[k], color=DOT, mec='white', mew=0.9, ms=8.5, ls='none', label=names[k])
        a.set_xlim(lim); a.set_ylim(lim); a.set_box_aspect(1); a.set_anchor('W')
        a.set_xlabel('its grey instances, %s (dF/F)' % what, fontsize=9.5); a.set_ylabel('loom trial, %s (dF/F)' % what, fontsize=9.5)
        title(a, 'Do trials follow their grey?  (%s)' % what, '%s: r = %.2f within recordings, p %s; slope %.2f' % (
            'Yes' if st['p'] < 0.05 else 'Not clearly', st['r_w'], '< 0.001' if st['p'] < 0.001 else '= %.3f' % st['p'], st['slope']))
        if row == 1: handles = a.get_legend_handles_labels()
        # ---- difference per trial
        b = fig.add_subplot(gs[row, 1]); clean(b)
        diffs = [yy - xx for xx, yy in zip(xs, ys)]; pos = list(range(len(res))) + [len(res) + 0.6]
        b.axhline(0, color=MUTED, lw=1.2)
        for j, at in enumerate(pos):
            take = list(range(len(res))) if j == len(res) else [j]
            for k in take:
                spread = 0.3 if j == len(res) else 0.17
                b.plot(at - 0.12 + rng.uniform(-spread, spread, len(diffs[k])), diffs[k], MARKS[k], color=DOT, mec='white', mew=0.8, ms=7.5, alpha=0.85, ls='none')
            v = np.concatenate([diffs[k] for k in take]); lo, hi = boot_mean([diffs[k] for k in take], rng)
            b.errorbar(at + 0.3, v.mean(), yerr=[[v.mean() - lo], [hi - v.mean()]], fmt='_', color=INK, ms=15, mew=2.5, elinewidth=2, capsize=0, zorder=5)
            if j == len(res): total, tlo, thi, above, n = v.mean(), lo, hi, int((v > 0).sum()), len(v)
        b.axvline(len(res) - 0.2, color=AXIS, lw=1)
        b.set_xticks(pos); b.set_xticklabels(['%s\n%d trials' % (nm.replace('_26', '\n26'), len(dv)) for nm, dv in zip(names, diffs)] + ['all\n\n%d trials' % n], fontsize=8.5)
        b.set_xlim(-0.55, pos[-1] + 0.55); b.set_ylabel('loom minus its grey, %s (dF/F)' % what, fontsize=9.5)
        lo_y, hi_y = b.get_ylim(); b.set_ylim(lo_y, hi_y + 0.16 * (hi_y - lo_y))          # room for the note above the points
        b.text(0.008, 0.99, 'above 0: loom bigger than grey\nblack: mean with 95 % interval', transform=b.transAxes, ha='left', va='top', fontsize=8.5, color='#52514e')
        verdict = 'Not clearly' if tlo <= 0 <= thi else ('Yes' if total > 0 else 'Grey is bigger')
        title(b, 'Is anything left?  (%s)' % what, '%s: %+.3f dF/F on average [%+.3f, %+.3f]; loom above its grey in %d of %d trials' % (verdict, total, tlo, thi, above, n))
        lines.append('%s all trials counted once: loom - grey %+.4f, 95 %% interval [%+.4f, %+.4f], above %d of %d; mean of the recording means %+.4f' % (
            okey, total, tlo, thi, above, n, np.mean([d.mean() for d in diffs])))
    fig.legend(*handles, loc='lower center', ncol=len(handles[0]), fontsize=9.5, frameon=False)
    fig.suptitle('Expanding loom vs grey-screen moments with the same pupil rise and behaviour (grey: %s)' % MAIN_GREY.replace('spont, else', 'spontaneous block, else'),
                 fontsize=12.5, color=INK, y=0.992)
    fig.savefig(os.path.join(OUT, 'loom_vs_grey_instances_regression.png'), dpi=140); plt.close(fig)
    txt = '\n'.join(lines); print(txt); open(os.path.join(OUT, 'regression.txt'), 'w').write(txt)


def fig_pupil_share(res, plt):
    """how the left-over depends on how the grey comparison was picked and how much of the loom's pupil bump it has"""
    rules = [('pupil rise NOT matched', 'pupil rise\nnot matched'), ('curve matched loosely', 'curve,\nloosely'), ('curve matched, no threshold', 'curve'),
             ('as big, all signals equal', 'as big,\nsignals equal'), (MAIN, 'as big\n(main figure)'), ('as big, whisking tightest', 'as big,\nwhisking tight'),
             ('as big, 1 instance per trial', 'as big,\n1 instance'), (WEIGHTS, 'weighted\ngrey')]
    share = [100 * peak_share([r['levels'][k]['pupil'] for r in res]) for k, _ in rules]
    fig, axs = plt.subplots(1, 2, figsize=(15, 4.9), sharey=True)
    for a, oname, what in zip(axs, ('0-2 s', '0-4 s'), ('First 2 s', 'Whole 0-4 s')):
        vals = []
        for x, (key, _) in enumerate(rules):
            v, N = pooled(res, key, oname, 'left', 'null'); q = np.percentile(N, [2.5, 97.5]); vals.append(v)
            a.fill_between([x - 0.36, x + 0.36], q[0], q[1], color=GREY, alpha=0.3, lw=0, label='behaviour alone would give (95 %)' if x == 0 else None)
            a.plot([x - 0.36, x + 0.36], [N.mean()] * 2, color=GREY, lw=1, ls='--')
            a.plot([x - 0.26, x + 0.26], [v, v], color=RED, lw=3, label='left over, mean of recordings' if x == 0 else None)
            for j, (mk, r) in enumerate(zip('os^Dv', res)):
                a.plot(x - 0.21 + 0.14 * j, r['levels'][key]['out'][oname]['left'], mk, color=RED, mfc='white', ms=5, label=r['name'][6:] if x == 0 else None)
        a.axhline(0, color='k', lw=0.6); a.axvline(0.5, color='k', lw=0.8, ls=':'); a.set_xticks(range(len(rules)))
        a.set_xticklabels(['%s\n%.0f %%' % (lab, sh) for (_, lab), sh in zip(rules, share)], fontsize=7.5); a.spines[['top', 'right']].set_visible(False)
        a.set_title('%s: %+.2f left without the pupil rise matched, %+.2f to %+.2f with it' % (what, vals[0], min(vals[1:]), max(vals[1:])), fontsize=10)
        a.set_xlabel("how the grey comparison was picked  (%: grey pupil peak as a share of the loom's)", fontsize=8.5)
    axs[0].set_ylabel('expanding loom minus matched grey screen, dF/F'); axs[1].legend(fontsize=7, frameon=False, ncol=2)
    fig.suptitle('Left over after matching, for every way of picking the grey comparison', fontsize=11)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, 'loom_vs_grey_instances_pupil_share.png'), dpi=150); plt.close(fig)


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    if sys.argv[1:] == ['design']: design(); sys.exit()
    pk = os.path.join(OUT, 'instances.pkl')
    if sys.argv[1:] == ['figures']: res = pickle.load(open(pk, 'rb'))
    else:
        res = [run_one(n) for n in L.recordings()]
        pickle.dump(res, open(pk, 'wb'))
    txt = report(res); print(txt); open(os.path.join(OUT, 'instances.txt'), 'w').write(txt)
    figures(res)
