"""Does running change the axon signal INSIDE one recording?  (axon analysis/state_by_field)

    miniforge3\\python.exe -B paw_motion.py all        (once: motion at the forepaws in every body video)
    miniforge3\\python.exe -B running.py              running per camera frame, checked against the ball (no axon data)
    miniforge3\\python.exe -B within.py               the two tests below, then figure and tables
No field matching and no comparison of brightness between days: every number is a contrast inside one recording.

TWO QUESTIONS
  LEVEL        does the axon signal go up or down when the mouse starts (stops) running?  Change of F - 0.5 Fneu from the 8..2 s before the switch, in % of
               local brightness, mean over fibres, minus the same measured at random times (that is the bleaching drift).  The step = mean over 2..8 s after it.  Same for the face starting to move while the mouse does not run.
  FLUCTUATION  is the fluctuation shared between fibres (the measure of sbf.py) different in running windows?  running = >= 80 % of a 20 s window,
               moving in place = runs <= 20 % and face moves >= 70 %, still = runs <= 20 % and face moves < 70 %.

READING RULE (written before any axon number of this test was computed)
  A change is called general when the 95 % interval of the mean over recordings excludes "no change" AND at least 3 of 4 recordings point the same way.
  For the level, the control spots must also move less than one third as much as the axons.
  Level up and fluctuation down while running = the axons are steadily active, a flat trace is not silence.
  Level not up and fluctuation down = running goes with a quieter signal.
  Recordings whose running cannot be read (running.excluded: lost camera frames, or video and ball disagree) are left out, decided without axon data.
  Primary set = recordings marked pool = yes in the recordings database.  One mouse: recordings are not independent animals.
ADDED AFTER SEEING THE PLANNED TEST (leads, not part of the rule): brief pauses (the only switches that days of nearly constant running have), whether the
  face was already moving before a running start, the neuropil as a control, and windows that hold no switch.
    miniforge3\\python.exe -B within.py figure        redraws the figure from the saved results
Z: is only read.
"""
import os, sys, csv, math, itertools, pickle
import numpy as np
from scipy import ndimage as ndi
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sbf
import sets as SS
import brightness_qc as bq
import match as mt
import signal_drift as sd
import running as RUN
import stage_a as sa

OUT = os.path.join(sbf.OUT, 'within'); os.makedirs(OUT, exist_ok=True)
PRE, POST = (-8.0, -2.0), (2.0, 8.0)          # s around a switch: baseline, step
P_PRE, P_POST = (-4.0, -1.5), (0.5, 3.0)      # the same for a brief pause (>= 4 s running, then >= 2 s not): added after the planned test
SUST = (20.0, 40.0)                           # s: does the level stay?  (only switches followed by >= 40 s of the same state)
HOLD = 8.0                                    # s the state must have held before and after a switch
TGRID = np.arange(-10.0, 20.0, 0.5) + 0.25
MIN_EV, MIN_FIB = 4, 5
N_NULL, N_BOOT = 500, 2000
KINDS = [('face', 'face starts moving, no running'), ('start', 'starts running'), ('stop', 'stops running')]
STATES = [('still', 'still'), ('inplace', 'moving,\nnot running'), ('run', 'running')]


# ------------------------------------------------------------------------------------------------ one recording
def fibre_ids(rec):
    """accepted ROIs (off the bright blob) grouped as in match.py: touching dilated masks = one fibre"""
    masks = rec.masks(); blob = mt.blob_in_ref(rec)
    masks = [m for m in masks if blob is None or np.hypot(*(mt.centroid(m) - blob)) >= mt.BLOB_R]
    par = list(range(len(masks)))

    def find(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x

    for a, b in itertools.combinations(range(len(masks)), 2):
        if mt.iou_cells(masks[a], masks[b]) > 0: par[find(a)] = find(b)
    roots = {}
    for k in range(len(masks)): roots.setdefault(find(k), len(roots))
    return np.array([m[0] for m in masks]), np.array([roots[find(k)] for k in range(len(masks))])


def load(name):
    info = SS.info(name); fs = info['fs']; dark = sbf.dark_level(name); d = bq.s2p_dir(name)
    rec = mt.Rec(name); rois, fib = fibre_ids(rec)
    F = np.load(os.path.join(d, 'F.npy'), mmap_mode='r'); Fn = np.load(os.path.join(d, 'Fneu.npy'), mmap_mode='r')
    tca = np.asarray(sbf.xs_vars(name, ['tca'])['tca'], float)
    n = min(F.shape[1], len(tca))
    note = '' if F.shape[1] == len(tca) else 'suite2p has %d frames, the time base %d: first %d used' % (F.shape[1], len(tca), n)
    f = np.array(F[rois, :n], np.float32); fn = np.array(Fn[rois, :n], np.float32); t = tca[:n] - tca[0]
    bright = np.array([np.maximum(bq.running_pct(x, fs, sbf.BASE_S, 50) - dark, 1.0) for x in f], np.float32)
    nf = int(fib.max()) + 1
    X = np.zeros((nf, n)); count = np.bincount(fib, minlength=nf)
    for i in range(len(rois)): X[fib[i]] += sbf.trace(f[i], fn[i], fs, dark)
    X /= count[:, None]
    drift = sd.drift(None, {name: rec}, name)
    ops = np.load(os.path.join(d, 'ops.npy'), allow_pickle=True).item()
    shift = np.stack([np.asarray(ops['yoff'], float)[:n] * rec.S.py, np.asarray(ops['xoff'], float)[:n] * rec.S.px])
    return dict(name=name, fs=fs, t=t, t0=tca[0], f=f, fn=fn, bright=bright, fib=fib, nf=nf, n_roi=len(rois), rois=rois, X=X, bad5=sa.excluded_5min(drift), shift=shift, note=note)


def spot_load(R):
    """control spots of this recording in the same form as the axons (None when none are picked)"""
    raw = sa.load_blebs(R['name'])
    if raw is None: return None
    F, Fn = raw; n = len(R['t']); F, Fn = np.array(F[:, :n], np.float32), np.array(Fn[:, :n], np.float32)
    dark = sbf.dark_level(R['name'])
    bright = np.array([np.maximum(bq.running_pct(x, R['fs'], sbf.BASE_S, 50) - dark, 1.0) for x in F], np.float32)
    X = np.array([sbf.trace(a, b, R['fs'], dark) for a, b in zip(F, Fn)])
    return dict(R, f=F, fn=Fn, bright=bright, fib=np.arange(len(F)), nf=len(F), X=X, n_roi=len(F))


# ------------------------------------------------------------------------------------------------ level around a switch
def switches(B, bad5, rec_end, kind, run):
    """times (s from the first imaging frame) at which `kind` happens.  run / move = per camera frame booleans on the clock tc"""
    tc, move = B['tc'], B['moving'].astype(bool); fps = 1.0 / np.median(np.diff(tc)); k = int(round(HOLD * fps))
    cr = np.r_[0.0, np.cumsum(run)]; cm = np.r_[0.0, np.cumsum(move)]
    share = lambda c, a, b: (c[b] - c[a]) / max(b - a, 1)
    sig = move if kind == 'face' else run
    edge = np.flatnonzero(sig[1:] != sig[:-1]) + 1
    edge = edge[sig[edge] == (kind != 'stop')]
    out, last = [], -1e9
    for i in edge:
        if i - k < 0 or i + k > len(tc): continue
        t = tc[i]
        if t < 60.0 or t > rec_end - 21.0 or t - last < 2 * HOLD: continue
        if bad5[min(int(t // 300), len(bad5) - 1)]: continue
        if np.any((B['stim'] > t - HOLD) & (B['stim'] < t + HOLD)): continue          # flash / loom / bar near the switch
        before_r, after_r = share(cr, i - k, i), share(cr, i, i + k)
        if kind == 'start' and not (before_r <= 0.1 and after_r >= 0.8): continue
        if kind == 'stop' and not (before_r >= 0.8 and after_r <= 0.1): continue
        if kind == 'face' and not (share(cm, i - k, i) <= 0.2 and share(cm, i, i + k) >= 0.8 and before_r <= 0.1 and after_r <= 0.1): continue
        out.append(t); last = t
    return np.array(out)


def lasting(B, t_ev, kind, run):
    """is the state after the switch still there until SUST[1]?"""
    tc = B['tc']; sig = run if kind != 'face' else B['moving'].astype(bool)
    out = []
    for t in t_ev:
        a, b = np.searchsorted(tc, [t + HOLD, t + SUST[1]])
        v = sig[a:b].mean() if b - a > 10 else np.nan
        out.append(bool(np.isfinite(v) and (v <= 0.2 if kind == 'stop' else v >= 0.8)))
    return np.array(out, bool)


def around(R, t_ev, neuropil=bq.NEUROPIL, pre=PRE):
    """events x fibres x TGRID bins: change from the window `pre`, % of local brightness"""
    t, fib, nf = R['t'], R['fib'], R['nf']
    count = np.bincount(fib, minlength=nf).astype(float)
    M = np.zeros((nf, len(fib))); M[fib, np.arange(len(fib))] = 1.0; M /= count[:, None]
    out = np.full((len(t_ev), nf, len(TGRID)), np.nan)
    for e, te in enumerate(t_ev):
        i0, i1, ib0, ib1 = np.searchsorted(t, [te - 10.0, te + SUST[1], te + pre[0], te + pre[1]])
        j = min(np.searchsorted(t, te), len(t) - 1)
        seg = R['f'][:, i0:i1] - neuropil * R['fn'][:, i0:i1]
        base = (R['f'][:, ib0:ib1] - neuropil * R['fn'][:, ib0:ib1]).mean(1)
        d = M @ (100.0 * (seg - base[:, None]) / R['bright'][:, j][:, None])
        rel = t[i0:i1] - te
        edges = np.searchsorted(rel, np.r_[TGRID - 0.25, TGRID[-1] + 0.25])
        for b in range(len(TGRID)):
            if edges[b + 1] > edges[b]: out[e, :, b] = d[:, edges[b]:edges[b + 1]].mean(1)
    return out


def steps(R, t_ev, window, neuropil=bq.NEUROPIL, pre=PRE):
    """events x fibres: mean change in `window` (s after the switch) from the window `pre`"""
    t, fib, nf = R['t'], R['fib'], R['nf']
    M = np.zeros((nf, len(fib))); M[fib, np.arange(len(fib))] = 1.0; M /= M.sum(1, keepdims=True)
    out = np.full((len(t_ev), nf), np.nan)
    for e, te in enumerate(t_ev):
        ib0, ib1, ia0, ia1 = np.searchsorted(t, [te + pre[0], te + pre[1], te + window[0], te + window[1]])
        if ia1 <= ia0 or ib1 <= ib0 or te + window[1] > t[-1]: continue
        j = min(np.searchsorted(t, te), len(t) - 1)
        base = (R['f'][:, ib0:ib1] - neuropil * R['fn'][:, ib0:ib1]).mean(1); after = (R['f'][:, ia0:ia1] - neuropil * R['fn'][:, ia0:ia1]).mean(1)
        out[e] = M @ (100.0 * (after - base) / R['bright'][:, j])
    return out


def chance_steps(R, t_ev, rng, window=POST, neuropil=bq.NEUROPIL, n=N_NULL, pre=PRE):
    """the same step at times that have nothing to do with the behaviour: every switch moved by 60-600 s.  The mean of these is the drift by bleaching alone;
    it is subtracted from every measured step, and their spread around it is the chance range"""
    lo, hi = 60.0, R['t'][-1] - window[1] - 1.0
    out = []
    for _ in range(n):
        d = rng.uniform(60.0, 600.0, len(t_ev)) * rng.choice([-1.0, 1.0], len(t_ev))
        t = lo + np.mod(t_ev + d - lo, hi - lo)
        out.append(np.nanmean(steps(R, t, window, neuropil, pre)))
    return np.array(out)


def corrected(R, t_ev, rng, window=POST, neuropil=bq.NEUROPIL, n=N_NULL, pre=PRE):
    """-> (events x fibres steps with the drift removed, chance steps around 0, drift)"""
    null = chance_steps(R, t_ev, rng, window, neuropil, n, pre); drift = float(np.mean(null))
    return steps(R, t_ev, window, neuropil, pre) - drift, null - drift, drift


def course(R, t_ev, drift):
    """mean time course around the switches with the drift (POST minus PRE centres are 10 s apart) removed"""
    return np.nanmean(around(R, t_ev), (0, 1)) - drift * (TGRID - np.mean(PRE)) / (np.mean(POST) - np.mean(PRE))


def event_boot(S, rng, n=N_BOOT):
    """bootstrap of the mean over events and fibres of S (events x fibres)"""
    ne, nf = S.shape
    return np.array([np.nanmean(S[rng.integers(0, ne, ne)][:, rng.integers(0, nf, nf)]) for _ in range(n)])


def pauses(B, bad5, rec_end, run):
    """times at which a running mouse pauses briefly: >= 4 s running, then >= 2 s not"""
    tc = B['tc']; fps = 1.0 / np.median(np.diff(tc)); out = []
    for i in np.flatnonzero(run[:-1] & ~run[1:]) + 1:
        t = tc[i]
        if t < 60.0 or t > rec_end - 30.0 or bad5[min(int(t // 300), len(bad5) - 1)] or np.any(np.abs(B['stim'] - t) < 6.0): continue
        if run[i - int(4 * fps):i].mean() >= 0.95 and run[i:i + int(2 * fps)].mean() <= 0.05 and (not out or t - out[-1] > 8.0): out.append(t)
    return np.array(out)


def motion_step(R, t_ev):
    """how far the field sits (um) from its place before the switch"""
    out = []
    for te in t_ev:
        ib0, ib1, ia0, ia1 = np.searchsorted(R['t'], [te + PRE[0], te + PRE[1], te + POST[0], te + POST[1]])
        out.append(float(np.hypot(*(R['shift'][:, ia0:ia1].mean(1) - R['shift'][:, ib0:ib1].mean(1)))))
    return float(np.mean(out)) if out else np.nan


# ------------------------------------------------------------------------------------------------ fluctuation by state
def windows(R, B, run, win_s=sbf.WIN_S):
    C = sbf.window_cov(R['X'], R['t'], R['fs'], win_s); tc = B['tc']; fps = 1.0 / np.median(np.diff(tc))
    nwin = len(C); r = np.full(nwin, np.nan); m = np.full(nwin, np.nan)
    for w in range(nwin):
        i0, i1 = np.searchsorted(tc, [w * win_s, (w + 1) * win_s])
        if i1 - i0 >= 0.8 * win_s * fps: r[w] = run[i0:i1].mean(); m[w] = B['moving'][i0:i1].mean()
    w5 = np.minimum((np.arange(nwin) * win_s // 300).astype(int), len(R['bad5']) - 1)
    good = np.isfinite(r) & np.isfinite(C[:, 0, 0]) & ~R['bad5'][w5]
    flash = np.zeros(nwin, bool)
    for t in B['stim']: flash[max(0, int(t // win_s)):max(0, min(nwin, int((t + 5.0) // win_s) + 1))] = True
    sel = dict(run=good & (r >= 0.8), inplace=good & (r <= 0.2) & (m >= 0.7), still=good & (r <= 0.2) & (m < 0.7), norun=good & (r <= 0.2))
    return C, {k: v.astype(float) for k, v in sel.items()}, flash


def time_matched(sa_, sb_, win_s):
    """weights so that every 5-min block counts the same in both states (blocks holding only one state drop out)"""
    block = (np.arange(len(sa_)) * win_s // 300).astype(int); a, b = np.zeros(len(sa_)), np.zeros(len(sa_))
    for k in np.unique(block):
        m = block == k; na, nb = sa_[m].sum(), sb_[m].sum()
        if na and nb:
            w = min(na, nb); a[m] = sa_[m] * w / na; b[m] = sb_[m] * w / nb
    return a, b


def ratio(C, a, b, win_s, rng, n_boot=N_BOOT):
    """activity in the windows a / in the windows b; same fibre draw for both.  -> (ratio, bootstrap draws) or None"""
    if min((a > 0).sum(), (b > 0).sum()) < sbf.MIN_WIN: return None
    nf = C.shape[1]; one = np.ones(nf)
    x, y = sbf.activity(C, a, one), sbf.activity(C, b, one)
    if not (x > 0 and y > 0): return None
    boot = []
    for _ in range(n_boot):
        fw = np.bincount(rng.integers(0, nf, nf), minlength=nf).astype(float)
        p, q = sbf.activity(C, sbf.block_weights(a, win_s, rng), fw), sbf.activity(C, sbf.block_weights(b, win_s, rng), fw)
        boot.append(p / q if p > 0 and q > 0 else np.nan)
    return x / y, np.array(boot)


# ------------------------------------------------------------------------------------------------ over recordings
def pooled(values, draws, rng, log=False, n=N_BOOT):
    """mean over recordings (geometric for ratios) with an interval that resamples recordings and, inside each, its own bootstrap"""
    v = np.log(values) if log else np.asarray(values, float)
    D = [np.log(d[np.isfinite(d)]) if log else d[np.isfinite(d)] for d in draws]
    boot = []
    for _ in range(n):
        pick = rng.integers(0, len(v), len(v))
        boot.append(np.mean([D[i][rng.integers(0, len(D[i]))] for i in pick]))
    out = [np.mean(v)] + list(np.percentile(boot, [2.5, 97.5]))
    return tuple(math.exp(x) for x in out) if log else tuple(out)


def verdict(p, values, null):
    """the reading rule: interval excludes `null` and >= 3/4 of the recordings are on that side"""
    v = np.asarray(values, float); mean, lo, hi = p
    if lo > null and np.mean(v > null) >= 0.75: return 'up'
    if hi < null and np.mean(v < null) >= 0.75: return 'down'
    return 'no clear change'


def analyse(name, log):
    t0 = float(np.atleast_1d(sbf.xs_vars(name, ['tca'])['tca'])[0]); B = RUN.behaviour(name, t0); run = B['run']
    why = RUN.excluded(name, B)
    if why: log('  %s: LEFT OUT - %s' % (sbf.label(name), why)); return None
    R = load(name)
    rng = np.random.default_rng(int(name[-4:]) + int(name[-11:-5]))
    out = dict(name=name, n_roi=R['n_roi'], nf=R['nf'], run_pct=100 * float(run.mean()), note=R['note'], level={}, fluct={}, spots={})
    if R['nf'] < MIN_FIB: log('  %s: only %d fibres, left out' % (sbf.label(name), R['nf'])); return None
    S = spot_load(R)
    # level
    for kind, _ in KINDS:
        t_ev = switches(B, R['bad5'], R['t'][-1], kind, run)
        d = dict(n=len(t_ev), t=t_ev)
        if len(t_ev) >= MIN_EV:
            St, null, drift = corrected(R, t_ev, rng); d['step'] = float(np.nanmean(St)); d['draws'] = event_boot(St, rng); d['drift'] = drift
            d['lo'], d['hi'] = np.percentile(d['draws'], [2.5, 97.5]); d['chance'] = np.percentile(null, [2.5, 97.5])
            d['course'] = course(R, t_ev, drift); d['motion'] = motion_step(R, t_ev)
            d['raw'] = float(np.nanmean(corrected(R, t_ev, rng, neuropil=0.0, n=200)[0]))
            keep = t_ev[lasting(B, t_ev, kind, run)]
            d['n_sust'] = len(keep); d['sust'] = float(np.nanmean(corrected(R, keep, rng, SUST, n=200)[0])) if len(keep) >= MIN_EV else np.nan
            if S is not None:
                Ss, _, sdrift = corrected(S, t_ev, rng); d['spot'] = float(np.nanmean(Ss)); d['spot_course'] = course(S, t_ev, sdrift)
            Rn = dict(R, f=R['fn'], fn=np.zeros_like(R['fn']))                      # the surroundings alone: a control every recording has
            Sn, _, ndrift = corrected(Rn, t_ev, rng, neuropil=0.0, n=200); d['neuropil'] = float(np.nanmean(Sn))
            d['np_course'] = np.nanmean(around(Rn, t_ev, neuropil=0.0), (0, 1)) - ndrift * (TGRID - np.mean(PRE)) / (np.mean(POST) - np.mean(PRE))
            d['fib_up'] = float(np.mean(np.nanmean(St, 0) > 0))
            if kind == 'start':                                                     # was the face already moving before it ran?
                before = np.array([B['moving'][np.searchsorted(B['tc'], t - 8.0):np.searchsorted(B['tc'], t - 1.5)].mean() for t in t_ev])
                for key, m in (('from_still', before < 0.3), ('from_moving', before >= 0.7)):
                    d[key] = float(np.nanmean(St[m])) if m.sum() >= 3 else np.nan; d['n_' + key] = int(m.sum())
        out['level'][kind] = d
    # brief pauses
    t_ev = pauses(B, R['bad5'], R['t'][-1], run); out['pause'] = dict(n=len(t_ev))
    if len(t_ev) >= MIN_EV:
        St, null, _ = corrected(R, t_ev, rng, window=P_POST, pre=P_PRE)
        d = out['pause']; d['step'] = float(np.nanmean(St)); d['draws'] = event_boot(St, rng); d['lo'], d['hi'] = np.percentile(d['draws'], [2.5, 97.5])
        d['chance'] = np.percentile(null, [2.5, 97.5]); d['fib_down'] = float(np.mean(np.nanmean(St, 0) < 0))
    # fluctuation, windows that hold no switch at all (running 100 % or 0 %), 10 s long
    C, sel, _ = windows(R, B, run, 10.0)
    e = np.searchsorted(B['tc'], 10.0 * np.arange(len(C) + 1))
    share = np.array([run[e[w]:e[w + 1]].mean() if e[w + 1] > e[w] else np.nan for w in range(len(C))])
    got = ratio(C, sel['run'] * (share >= 0.999), sel['norun'] * (share <= 0.001), 10.0, rng, 500)
    if got: out['fluct']['no switch inside window', 'run/norun'] = got
    # fluctuation
    for tag, win_s in (('main', sbf.WIN_S), ('10 s windows', 10.0)):
        C, sel, flash = windows(R, B, run, win_s)
        if tag == 'main':
            out['n_win'] = {k: int(v.sum()) for k, v in sel.items()}
            out['value'] = {k: sbf.activity(C, v, np.ones(C.shape[1])) if v.sum() >= sbf.MIN_WIN else np.nan for k, v in sel.items()}
            if S is not None:
                Cs = sbf.window_cov(S['X'], S['t'], S['fs'], win_s)
                out['spot_value'] = {k: sbf.activity(Cs, v, np.ones(Cs.shape[1])) if v.sum() >= sbf.MIN_WIN else np.nan for k, v in sel.items()}
        for key, a, b in (('run/inplace', 'run', 'inplace'), ('run/norun', 'run', 'norun'), ('inplace/still', 'inplace', 'still'), ('run/still', 'run', 'still')):
            got = ratio(C, sel[a], sel[b], win_s, rng, N_BOOT if tag == 'main' else 500)
            if got: out['fluct'][tag, key] = got
        if tag == 'main':
            for key, a, b in (('run/inplace', 'run', 'inplace'), ('run/norun', 'run', 'norun')):
                for variant, x, y in (('no flash / loom windows', sel[a] * ~flash, sel[b] * ~flash), ('time matched (5-min blocks)',) + time_matched(sel[a], sel[b], win_s)):
                    got = ratio(C, x, y, win_s, rng, 500)
                    if got: out['fluct'][variant, key] = got
    # the same level steps with the ball instead of the video
    if B['ball_run'] is not None:
        for kind in ('start', 'stop'):
            t_ev = switches(B, R['bad5'], R['t'][-1], kind, B['ball_run'])
            if len(t_ev) >= MIN_EV: out['level'][kind]['ball_step'] = float(np.nanmean(corrected(R, t_ev, rng, n=200)[0])); out['level'][kind]['ball_n'] = len(t_ev)
    return out


# ------------------------------------------------------------------------------------------------ figure and tables
INK, INK2, GRID_C = sa.INK, sa.INK2, sa.GRID_C
KIND_C = {'face': '#c9871a', 'start': '#2f6f9f', 'stop': '#8a4f9e'}


def primary_names(res): return [n for n in res if RUN.pool(n) == 'yes']


def level_summary(res, names, kind, rng):
    use = [n for n in names if 'step' in res[n]['level'][kind]]
    if len(use) < 2: return None
    v = [res[n]['level'][kind]['step'] for n in use]
    p = pooled(v, [res[n]['level'][kind]['draws'] for n in use], rng)
    spots = [(res[n]['level'][kind]['spot'], res[n]['level'][kind]['step']) for n in use if 'spot' in res[n]['level'][kind]]
    return dict(names=use, values=v, p=p, verdict=verdict(p, v, 0.0), n_up=int(np.sum(np.array(v) > 0)), spots=spots, events=int(sum(res[n]['level'][kind]['n'] for n in use)))


def fluct_summary(res, names, key, rng, tag='main'):
    use = [n for n in names if (tag, key) in res[n]['fluct']]
    if len(use) < 2: return None
    v = [res[n]['fluct'][tag, key][0] for n in use]
    p = pooled(v, [res[n]['fluct'][tag, key][1] for n in use], rng, log=True)
    return dict(names=use, values=v, p=p, verdict=verdict(p, v, 1.0), n_up=int(np.sum(np.array(v) > 1)))


def write_tables(res, log):
    with open(os.path.join(OUT, 'level.csv'), 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['recording', 'pool', 'switch', 'events', 'step_pct', 'lo', 'hi', 'chance_lo', 'chance_hi', 'step_no_neuropil_corr', 'events_lasting_40s', 'step_20_40s', 'control_spot_step', 'ball_events', 'ball_step', 'field_shift_um'])
        for n, r in res.items():
            for kind, _ in KINDS:
                d = r['level'][kind]
                g = lambda k, s='%.3f': (s % d[k]) if k in d and np.isfinite(d[k]) else ''
                ch = d.get('chance', (np.nan, np.nan))
                w.writerow([sbf.label(n), RUN.pool(n), kind, d['n'], g('step'), g('lo'), g('hi'), '' if not np.isfinite(ch[0]) else '%.3f' % ch[0], '' if not np.isfinite(ch[1]) else '%.3f' % ch[1],
                            g('raw'), d.get('n_sust', ''), g('sust'), g('spot'), d.get('ball_n', ''), g('ball_step'), g('motion', '%.2f')])
    with open(os.path.join(OUT, 'fluctuation.csv'), 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['recording', 'pool', 'rois', 'fibres', 'running_pct_of_time', 'windows_still', 'windows_inplace', 'windows_running', 'still_pct', 'inplace_pct', 'running_pct', 'variant', 'comparison', 'ratio', 'lo', 'hi'])
        for n, r in res.items():
            head = [sbf.label(n), RUN.pool(n), r['n_roi'], r['nf'], '%.0f' % r['run_pct']] + [r['n_win'][k] for k in ('still', 'inplace', 'run')] + ['' if not np.isfinite(r['value'][k]) else '%.3f' % r['value'][k] for k in ('still', 'inplace', 'run')]
            if not r['fluct']: w.writerow(head + [''] * 5)
            for (tag, key), (v, boot) in r['fluct'].items():
                lo, hi = np.nanpercentile(boot, [2.5, 97.5]); w.writerow(head + [tag, key, '%.3f' % v, '%.3f' % lo, '%.3f' % hi])


def report(res, log, rng):
    prim = primary_names(res); everything = list(res)
    S = {}
    log('\nLEVEL: change 2-8 s after the switch, % of brightness (mean over recordings [95 %]; primary = pool yes)')
    for kind, text in KINDS:
        for tag, names in (('primary', prim), ('all recordings', everything)):
            s = level_summary(res, names, kind, rng)
            if s is None: log('  %-32s %-15s too few recordings' % (text, tag)); continue
            if tag == 'primary': S[kind] = s
            spot = ''
            if s['spots']: spot = ';  control spots %.2f against %.2f in the same %d recordings' % (np.mean([a for a, _ in s['spots']]), np.mean([b for _, b in s['spots']]), len(s['spots']))
            log('  %-32s %-15s %+.2f [%+.2f, %+.2f]  up in %d of %d recordings, %d switches -> %s%s' % (text, tag, *s['p'], s['n_up'], len(s['names']), s['events'], s['verdict'], spot))
        for key, label_ in (('sust', '20-40 s after (state still on)'), ('raw', 'without neuropil subtraction'), ('ball_step', 'switches taken from the ball'), ('motion', 'field shift (um)')):
            v = [res[n]['level'][kind][key] for n in prim if key in res[n]['level'][kind] and np.isfinite(res[n]['level'][kind][key])]
            if v: log('       %-32s mean %+.2f over %d recordings (%d above 0)' % (label_, np.mean(v), len(v), int(np.sum(np.array(v) > 0))))
    log('\nFLUCTUATION: ratio of shared fluctuation (geometric mean over recordings [95 %])')
    for key in ('run/inplace', 'run/norun', 'inplace/still', 'run/still'):
        for tag, names in (('primary', prim), ('all recordings', everything)):
            s = fluct_summary(res, names, key, rng)
            if s is None: log('  %-16s %-15s too few recordings' % (key, tag)); continue
            if tag == 'primary': S[key] = s
            log('  %-16s %-15s %.2f [%.2f, %.2f]  above 1 in %d of %d -> %s' % (key, tag, *s['p'], s['n_up'], len(s['names']), s['verdict']))
        for variant in ('10 s windows', 'no flash / loom windows', 'time matched (5-min blocks)', 'no switch inside window'):
            s = fluct_summary(res, prim, key, rng, variant)
            if s: log('       %-32s %.2f [%.2f, %.2f]  above 1 in %d of %d -> %s' % (variant, *s['p'], s['n_up'], len(s['names']), s['verdict']))
    for kind in ('start', 'stop'):
        log('\nCONTROLS at "%s running" (pool yes):' % kind)
        have = [res[n]['level'][kind] for n in prim if 'step' in res[n]['level'][kind]]
        log('   surroundings (neuropil) move %+.2f;  share of fibres that rise %.0f %% (median)' % (np.mean([d['neuropil'] for d in have]), 100 * np.median([d['fib_up'] for d in have])))
    log('\nWAS THE FACE ALREADY MOVING when it started to run?  (>= 3 switches of the kind)')
    for n in everything:
        d = res[n]['level']['start']
        if 'step' in d and (np.isfinite(d['from_still']) or np.isfinite(d['from_moving'])):
            log('   %s  from still %s (n %d)   face already moving %s (n %d)' % (sbf.label(n), '%+.1f' % d['from_still'] if np.isfinite(d['from_still']) else '-', d['n_from_still'],
                                                                           '%+.1f' % d['from_moving'] if np.isfinite(d['from_moving']) else '-', d['n_from_moving']))
    log('\nBRIEF PAUSES (added after the planned test): change 0.5-3 s after the stop, % of brightness')
    for n in everything:
        d = res[n]['pause']
        if 'step' in d: log('   %s  pool %-3s  %+.1f [%+.1f, %+.1f]  chance %+.1f..%+.1f  %2d pauses  fibres down %.0f %%  (running %.0f %% of the time)' % (
            sbf.label(n), RUN.pool(n) or '-', d['step'], d['lo'], d['hi'], *d['chance'], d['n'], 100 * d['fib_down'], res[n]['run_pct']))
    use = [n for n in prim if 'step' in res[n]['pause']]
    S['pause'] = dict(names=use, values=[res[n]['pause']['step'] for n in use])
    S['pause']['p'] = pooled(S['pause']['values'], [res[n]['pause']['draws'] for n in use], rng)
    log('   mean over %d recordings (pool yes) %+.1f [%+.1f, %+.1f], down in %d' % (len(use), *S['pause']['p'], int(np.sum(np.array(S['pause']['values']) < 0))))
    v = [(res[n]['spot_value'], res[n]['value']) for n in res if 'spot_value' in res[n]]
    log('\ncontrol spots, shared fluctuation (still / moving in place / running): ' + ';  '.join('%s %s' % (sbf.label(n), ' / '.join('-' if not np.isfinite(res[n]['spot_value'][k]) else '%.2f' % res[n]['spot_value'][k] for k in ('still', 'inplace', 'run'))) for n in res if 'spot_value' in res[n]))
    return S


def figure(res, S, path):
    prim = primary_names(res); names = sorted(res, key=lambda n: n.split('_')[-2:])
    rows = [n for n in names if 'step' in res[n]['level']['start'] or 'step' in res[n]['pause'] or ('main', 'run/norun') in res[n]['fluct']]
    H = 6.0 + 0.34 * len(rows) + 1.6
    fig = plt.figure(figsize=(16, H))
    gs = fig.add_gridspec(2, 1, height_ratios=[3.7, 0.34 * len(rows)], left=0.098, right=0.985, top=1 - 1.55 / H, bottom=0.62 / H, hspace=1.75 / ((3.7 + 0.34 * len(rows)) / 2))

    def head(ax, title, sub_):
        ax.set_title(title, fontsize=11, fontweight='bold', loc='left', pad=22)
        ax.annotate(sub_, xy=(0, 1), xycoords='axes fraction', xytext=(0, 6), textcoords='offset points', fontsize=8.5, color=INK2)

    top = gs[0].subgridspec(1, 2, wspace=0.07); axs = [fig.add_subplot(top[0])]; axs.append(fig.add_subplot(top[1], sharey=axs[0]))
    for ax, (kind, text) in zip(axs, KINDS[1:]):
        s = S[kind]
        ax.axvline(0, color=INK2, lw=0.8); ax.axhline(0, color=INK2, lw=0.8); ax.axvspan(*POST, color='#efefef', lw=0, zorder=0)
        M = np.array([res[n]['level'][kind]['course'] for n in s['names']])
        for row in M: ax.plot(TGRID, row, color=KIND_C[kind], lw=0.6, alpha=0.3)
        ax.plot(TGRID, np.nanmean(M, 0), color=KIND_C[kind], lw=2.6, label='axons (mean of recordings)')
        ax.plot(TGRID, np.nanmean([res[n]['level'][kind]['np_course'] for n in s['names']], 0), color=INK, lw=1.3, label='their surroundings (neuropil)')
        sp = [res[n]['level'][kind]['spot_course'] for n in s['names'] if 'spot_course' in res[n]['level'][kind]]
        if sp: ax.plot(TGRID, np.nanmean(sp, 0), color=INK, lw=1.3, ls=(0, (2, 2)), label='control spots (%d recordings)' % len(sp))
        word = {'up': 'the axon signal goes up', 'down': 'the axon signal goes down', 'no clear change': 'no clear change'}[s['verdict']]
        head(ax, '%s: %s' % (text.capitalize(), word), '%+.1f %% [%+.1f, %+.1f]  ·  same direction in %d of %d recordings  ·  %d times' % (
            *s['p'], s['n_up'] if kind == 'start' else len(s['names']) - s['n_up'], len(s['names']), s['events']))
        ax.set_xlabel('seconds from the switch', fontsize=9, color=INK2); ax.set_xlim(-10, 20)
    axs[0].set_ylabel('change (% of brightness)', fontsize=9); axs[0].legend(loc='upper left', fontsize=8, frameon=False)
    lim = np.nanmax(np.abs(np.concatenate([res[n]['level'][k]['course'] for n in prim for k in ('start', 'stop') if 'course' in res[n]['level'][k]])))
    axs[0].set_ylim(-1.1 * lim, 1.1 * lim); plt.setp(axs[1].get_yticklabels(), visible=False)

    bot = gs[1].subgridspec(1, 3, wspace=0.07)
    a = fig.add_subplot(bot[0]); b = fig.add_subplot(bot[1], sharey=a); c = fig.add_subplot(bot[2], sharey=a)
    y = {n: i for i, n in enumerate(rows)}; k = len(rows) + 0.3

    def point(ax, n, v, lo, hi, colour):
        ax.plot([lo, hi], [y[n]] * 2, color=colour, lw=1.4, zorder=2)
        ax.plot(v, y[n], 'o', ms=7, mfc=colour if RUN.pool(n) == 'yes' else 'white', mec=colour, mew=1.4, zorder=3)

    for n in rows:
        r = res[n]
        for ax, d, colour in ((a, r['level']['start'], KIND_C['start']), (b, r['pause'], KIND_C['stop'])):
            if 'step' in d:
                ax.fill_betweenx([y[n] - 0.34, y[n] + 0.34], *d['chance'], color='#dddddd', lw=0, zorder=0); point(ax, n, d['step'], d['lo'], d['hi'], colour)
            else: ax.annotate('too few (%d)' % d['n'], xy=(0.99, y[n]), xycoords=('axes fraction', 'data'), ha='right', va='center', fontsize=7.5, color='#999999')
        if 'spot' in r['level']['start']: a.plot(r['level']['start']['spot'], y[n], 'x', color=INK, ms=7, mew=1.3, zorder=4)
        if ('main', 'run/norun') in r['fluct']:
            v, boot = r['fluct']['main', 'run/norun']; point(c, n, v, *np.nanpercentile(boot, [2.5, 97.5]), INK2)
        else: c.annotate('not enough of both', xy=(0.99, y[n]), xycoords=('axes fraction', 'data'), ha='right', va='center', fontsize=7.5, color='#999999')
    for ax, key, null in ((a, 'start', 0.0), (b, 'pause', 0.0), (c, 'run/norun', 1.0)):
        ax.axvline(null, color=INK, lw=0.8); ax.axhline(len(rows) - 0.35, color=GRID_C, lw=0.8)
        if key in S:
            m, lo, hi = S[key]['p']; ax.plot([lo, hi], [k] * 2, color=INK, lw=2.4); ax.plot(m, k, 'D', color=INK, ms=8)
        ax.xaxis.grid(True, color=GRID_C, lw=0.7); ax.set_axisbelow(True)
    a.set_yticks(list(y.values()) + [k]); a.set_yticklabels(['%s  (ran %.0f %%)' % (sbf.label(n), res[n]['run_pct']) for n in rows] + ['mean, pool = yes'], fontsize=8.5); a.set_ylim(k + 0.7, -0.7)
    for ax in (b, c): plt.setp(ax.get_yticklabels(), visible=False)
    c.set_xscale('log'); c.set_xlim(0.15, 3.2); c.set_xticks([0.25, 0.5, 1.0, 2.0]); c.set_xticklabels(['0.25', '0.5', '1', '2']); c.minorticks_off()
    a.set_xlabel('step when it starts running (% of brightness)', fontsize=9); b.set_xlabel('change in a brief pause (% of brightness)', fontsize=9)
    c.set_xlabel('up-and-down activity: running / not running', fontsize=9)
    head(a, 'Starting to run raises it on most days', 'grey = what random times give   x = control spots   hollow = not pool = yes')
    flat = [sbf.label(n)[:5] for n in rows if 'step' in res[n]['pause'] and res[n]['pause']['chance'][0] < res[n]['pause']['step'] < res[n]['pause']['chance'][1] and res[n]['run_pct'] > 85]
    head(b, 'A short pause lowers it, but not on %s' % ' or '.join(sorted(set(flat))) if flat else 'A short pause lowers it', 'a second test, usable on days when it nearly always ran')
    if 'run/norun' in S: head(c, 'While running it goes up and down less: %.2fx' % S['run/norun']['p'][0], '[%.2f, %.2f]  ·  below 1 in %d of %d recordings with enough of both' % (
        S['run/norun']['p'][1], S['run/norun']['p'][2], len(S['run/norun']['names']) - S['run/norun']['n_up'], len(S['run/norun']['names'])))
    for ax in axs + [a, b, c]:
        [ax.spines[q].set_visible(False) for q in ('top', 'right')]; ax.tick_params(labelsize=8.5, colors=INK2)
    fig.suptitle('RB24, inside each recording: what happens to the axons when the mouse runs?', fontsize=14, fontweight='bold', color=INK, x=0.012, ha='left', y=1 - 0.15 / H)
    fig.text(0.012, 1 - 0.62 / H, 'Running is read from the paws in the body camera.  In this mouse the face seldom moves for long without running, so "running" also stands for "active".  '
             'One mouse; each row is one recording.', fontsize=9.5, color=INK2)
    fig.savefig(path, dpi=115); plt.close(fig); print('written', path)


def selftest():
    """made-up recording: running in known bouts, a +3 % level step while running, bleaching and noise.  The switches, the step and the chance range must come out"""
    rng = np.random.default_rng(2); fs, fps, T, dark = 30.0, 50.0, 1200.0, 100.0
    t = np.arange(int(T * fs)) / fs; tc = np.arange(int(T * fps)) / fps
    starts = np.arange(100.0, 1100.0, 100.0); on = lambda x: np.any([(x >= s) & (x < s + 50.0) for s in starts], axis=0)
    run = on(tc)
    n_roi = 8; level = (60.0 * np.exp(-t / 3000.0)) * (1.0 + 0.03 * on(t))
    f = dark + level + rng.standard_normal((n_roi, len(t))) * 8.0; fn = np.full_like(f, dark)
    R = dict(fs=fs, t=t, f=f, fn=fn + 0.0, bright=np.array([bq.running_pct(x, fs, sbf.BASE_S, 50) - dark for x in f]), fib=np.arange(n_roi), nf=n_roi)
    B = dict(tc=tc, moving=run.copy(), stim=np.array([]))
    got = switches(B, np.zeros(5, bool), t[-1], 'start', run); off = switches(B, np.zeros(5, bool), t[-1], 'stop', run)
    assert np.allclose(got, starts, atol=0.05) and np.allclose(off, starts + 50.0, atol=0.05), 'switch times wrong: %s %s' % (got, off)
    S1, null, drift = corrected(R, got, rng, neuropil=0.0); up = np.nanmean(S1); down = np.nanmean(corrected(R, off, rng, neuropil=0.0)[0])
    lo, hi = np.percentile(null, [2.5, 97.5]); c = course(R, got, drift)
    print('self-test: drift by bleaching %+.2f %%; step at start %+.2f %% (truth +3), at stop %+.2f %% (truth -3), chance %+.2f..%+.2f, course before %+.2f after %+.2f' % (drift, up, down, lo, hi, c[:16].mean(), c[24:36].mean()))
    assert abs(up - 3) < 0.5 and abs(down + 3) < 0.5 and -1.5 < lo < 0 < hi < 1.5 and abs(c[:16].mean()) < 0.4 and abs(c[24:36].mean() - 3) < 0.5, 'step not recovered'
    stim = dict(B, stim=got + 1.0)
    assert len(switches(stim, np.zeros(5, bool), t[-1], 'start', run)) == 0, 'switches next to a flash are not removed'
    print('self-test passed')


def main():
    saved = os.path.join(sbf.CACHE, 'within_results.pkl'); png = os.path.join(OUT, 'running_within.png')
    if sys.argv[1:] == ['figure']:
        res, S = pickle.load(open(saved, 'rb')); figure(res, S, png); return
    selftest()
    lines = []

    def log(s): print(s, flush=True); lines.append(s)

    res = {}
    for name in RUN.recordings():
        r = analyse(name, log)
        if r is None: continue
        res[name] = r
        log('  %s  pool %-3s  %3d ROIs on %2d fibres  running %3.0f %%  switches face/start/stop %d/%d/%d  windows still/in place/running %d/%d/%d  %s' % (
            sbf.label(name), RUN.pool(name) or '-', r['n_roi'], r['nf'], r['run_pct'], *[r['level'][k]['n'] for k, _ in KINDS], *[r['n_win'][k] for k in ('still', 'inplace', 'run')], r['note']))
    rng = np.random.default_rng(7)
    write_tables(res, log)
    S = report(res, log, rng)
    open(os.path.join(OUT, 'results.txt'), 'w').write('\n'.join(lines) + '\n')
    pickle.dump((res, S), open(saved, 'wb'))
    figure(res, S, png)


if __name__ == '__main__':
    main()
