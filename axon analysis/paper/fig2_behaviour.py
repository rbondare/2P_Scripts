"""Figure 2: which behaviours does the axon signal follow, and who comes first?  Spontaneous time only.

PANEL a  drawn the way Figure 1 draws its example: 5 stimulus-free minutes, the signal in % of brightness (every fibre at its own amplitude), whisker-pad motion and pupil
  diameter as in Figure 1, grey bands = running.  EXAMPLES: recordings with 5 stimulus-free minutes in a row; the stretch is the one with most running switches (picked from
  the behaviour alone), mean of all axons + the N_AXONS fibres of best signal-to-noise, at least AXON_GAP_UM apart.

    miniforge3\\python.exe -B fig2_behaviour.py            compute, then figure, numbers, legend
    miniforge3\\python.exe -B fig2_behaviour.py figure     redraw from the saved results (panel d's events are computed once and saved too)

CORRELATION  axon mean (fibres) against each behaviour at lags -5..+5 s, on the 0.2 s grid; both with slow drift removed (+-150 s) and smoothed 0.5 s.
  Peak = the highest r over the lags; a positive lag means the behaviour comes after the axons.  Chance = the behaviour shifted in time by >= 120 s
  (a quarter of the recording if shorter), 1000 times, with the same search over lags.  A recording needs >= 120 s of usable time.

EVENTS (panel d)  the mean axon signal (panel a's trace: mean over fibres, drift removed, smoothed 0.5 s, % of brightness) averaged around the start and the end of
  whisker-pad movement and of running.  Change from the mean of -2..-0.5 s; the "change" of one recording = mean of 0..2 s after the event.  Pad events: the pad is
  moving (share of frames >= 0.5 in a 0.2 s bin) for >= 80 % of the 2 s after and <= 20 % of the 2 s before (reverse for stops); running events = the running starts /
  stops of Figure 1 (4 s rule).  Events >= 6 s apart, not in the first 60 s, the whole -2..+4 s without stimulus; a recording needs EV_MIN events.
  Chance = the same number of events at random stimulus-free times (>= 6 s apart), 1000 times, averaged over the RB24 recordings.
"""
import os, sys, csv, pickle
import numpy as np
from scipy.ndimage import percentile_filter, uniform_filter1d, gaussian_filter1d
import paper_common as pc
from paper_common import plt, INK, INK2, BAND_C, MOUSE_C, MICE
import bundle as bd

DT = bd.DT
LAGS = np.arange(-25, 26)                      # bins
N_SHIFT, MIN_SHIFT_S, MIN_S = 1000, 120.0, 120.0
MIN_PAIRS = 150                                 # samples (30 s) that a shifted comparison must overlap by
BEH = [('pad', 'whisker-pad motion'), ('whisk', 'whisking index'), ('pupil', 'pupil'), ('run', 'running')]
EXAMPLES = ['AnimalRB24_261023_1453', 'AnimalRB22_261023_1314']
EXAMPLE_S = 300.0                         # the timeline of Figure 1
N_AXONS, AXON_GAP_UM = 3, 20.0
SAVED = os.path.join(pc.CACHE, 'fig2_results.pkl')
SAVED_EV = os.path.join(pc.CACHE, 'fig2_events.pkl')
EV_KINDS = [('pad_on', 'Whisker pad starts moving', 'onset'), ('pad_off', 'Whisker pad stops moving', 'offset'),
            ('run_start', 'Running starts', 'onset'), ('run_stop', 'Running stops', 'offset')]
EV_PRE, EV_POST, EV_HOLD, EV_GAP, EV_FIRST_S, EV_MIN = 10, 20, 10, 30, 60.0, 8       # bins of DT (2 s before, 4 s after, 2 s held, 6 s apart); s; events needed
EV_T = (np.arange(-EV_PRE, EV_POST) + 0.5) * DT                                      # s from the event, centre of each bin
EV_BASE, EV_RESP = (EV_T >= -2.0) & (EV_T < -0.5), (EV_T >= 0.0) & (EV_T < 2.0)


def prepare(x, kind='median'):
    """the filtering of the axon trace, for a behaviour: slow drift removed (+-150 s), smoothed 0.5 s; gaps stay gaps"""
    ok = np.isfinite(x)
    if ok.sum() < 100: return np.full(len(x), np.nan)
    i = np.arange(len(x)); y = np.interp(i, i[ok], x[ok]); w = int(2 * 150 / DT) + 1
    y = y - (percentile_filter(y, 50, size=w, mode='reflect') if kind == 'median' else uniform_filter1d(y, w, mode='reflect'))
    y = gaussian_filter1d(y, 0.5 / DT)
    return np.where(ok, y, np.nan)


def xcorr_all(a, b, use):
    """r between a[t] and b[t + k] for every circular shift k at once (FFT), over the samples where both are usable; also the number of samples"""
    ma = (use & np.isfinite(a)).astype(float); mb = (use & np.isfinite(b)).astype(float)
    x = np.where(ma > 0, np.nan_to_num(a), 0.0); y = np.where(mb > 0, np.nan_to_num(b), 0.0)
    F = np.fft.rfft
    c = lambda u, v: np.fft.irfft(np.conj(F(u)) * F(v), len(u))
    n = c(ma, mb); sab = c(x, y); sa = c(x, mb); sb = c(ma, y); saa = c(x * x, mb); sbb = c(ma, y * y)
    n = np.round(n); m = np.maximum(n, 1.0)
    va = saa - sa * sa / m; vb = sbb - sb * sb / m
    usable = (n >= MIN_PAIRS) & (va > 1e-6 * m) & (vb > 1e-6 * m)          # too little overlap or a flat stretch: no correlation, not a huge one
    r = np.where(usable, (sab - sa * sb / m) / np.sqrt(np.where(usable, va * vb, 1.0)), np.nan)
    return r, n


def correlate(a, b, use, rng):
    r, n = xcorr_all(a, b, use); N = len(r)
    obs = r[LAGS % N]
    if n[0] * DT < MIN_S: return None
    lo = int(min(MIN_SHIFT_S / DT, N // 4))
    # only shifts that still compare at least a quarter as many samples as the unshifted trace, at every lag
    ks = np.arange(lo, N - lo); idx = (ks[:, None] + LAGS[None, :]) % N
    good = ks[(n[idx] >= max(MIN_PAIRS, 0.25 * n[0])).all(1) & np.isfinite(r[idx]).all(1)]
    if len(good) < 100 or not np.isfinite(obs).all(): return None
    shifts = good[rng.integers(0, len(good), N_SHIFT)]
    null = r[(shifts[:, None] + LAGS[None, :]) % N]
    assert np.abs(null).max() <= 1.000001
    peak = int(np.argmax(obs))
    return dict(curve=obs.astype(np.float32), peak=float(obs[peak]), lag=float(LAGS[peak] * DT), p=float((1 + (null.max(1) >= obs[peak]).sum()) / (1 + N_SHIFT)),
                chance95=float(np.percentile(null.max(1), 95)), null=null.astype(np.float32), seconds=float(n[0] * DT))


def analyse(name):
    D = bd.load(name); rng = np.random.default_rng(int(name[-4:]) + int(name[-11:-5]))
    P = np.nanmean(D['fib_det'], 0); use = D['spont'] & np.isfinite(P)
    out = dict(name=name, mouse=D['mouse'], beh={}, controls={})
    sig = {}
    for key, _ in BEH:
        if D.get(key) is None or (key == 'run' and D['run_why_not']): continue
        sig[key] = prepare(D[key], 'mean' if key == 'run' else 'median')
        got = correlate(P, sig[key], use, rng)
        if got: out['beh'][key] = got
    for who, trace in (('surroundings', D['np_det']), ('control spots', D['spot_det'])):
        if trace is None: continue
        for key, _ in BEH:
            if key in sig:
                got = correlate(trace, sig[key], use & np.isfinite(trace), rng)
                if got: out['controls'][who, key] = got['peak']
    return out


# ------------------------------------------------------------------------------------------------ panel d: the mean axon around movement starts and stops
def window_valid(D, P):
    """bins i whose window i-EV_PRE .. i+EV_POST-1 is stimulus-free (and usable) with the signal complete, and that are not in the first EV_FIRST_S"""
    good = D['spont'] & np.isfinite(P); c = np.r_[0, np.cumsum(good)]; i = np.arange(EV_PRE, len(P) - EV_POST + 1)
    return i[(c[i + EV_POST] - c[i - EV_PRE] == EV_PRE + EV_POST) & (i * DT >= EV_FIRST_S)]


def pad_events(D, kind, valid, no_run=False):
    """first bin of the new state.  no_run: the mouse runs <= 10 % of the window (only where running is measured)"""
    mv = np.asarray(D['moving'], float); act = np.nan_to_num(mv, nan=-1.0) >= 0.5; n = len(mv)
    run = None if D['run_why_not'] else np.nan_to_num(np.asarray(D['run'], float))
    if no_run and run is None: return np.array([], int)
    vm = np.zeros(n, bool); vm[valid] = True
    edge = np.flatnonzero(act[1:] != act[:-1]) + 1
    out, last = [], -10 ** 9
    for i in edge[act[edge] == (kind == 'pad_on')]:
        if i < EV_HOLD or i + EV_HOLD > n or i - last < EV_GAP or not vm[i]: continue
        before, after = act[i - EV_HOLD:i].mean(), act[i:i + EV_HOLD].mean()
        if kind == 'pad_on' and not (before <= 0.2 and after >= 0.8): continue
        if kind == 'pad_off' and not (before >= 0.8 and after <= 0.2): continue
        if no_run and run[i - EV_PRE:i + EV_POST].mean() > 0.1: continue
        out.append(i); last = i
    return np.array(out, int)


def run_events(D, kind, valid):
    """the running starts / stops of Figure 1 (bundle 'switch'), on the 0.2 s grid"""
    if D['run_why_not']: return np.array([], int)
    i = np.floor(np.asarray(D['switch']['start' if kind == 'run_start' else 'stop'][0], float) / DT).astype(int)
    return i[np.isin(i, valid)]


def random_times(valid, k, rng):
    """k bins of `valid`, >= EV_GAP apart (None when they do not fit)"""
    out = []
    for i in rng.permutation(valid):
        if all(abs(i - j) >= EV_GAP for j in out): out.append(int(i))
        if len(out) == k: return np.array(sorted(out), int)
    return None


def average_around(P, ev):
    """mean over events of P around each event, minus its own -2..-0.5 s"""
    W = P[ev[:, None] + np.arange(-EV_PRE, EV_POST)[None, :]]
    return (W - W[:, EV_BASE].mean(1, keepdims=True)).mean(0)


def triggered(name, rng):
    D = bd.load(name); P = np.nanmean(D['fib_det'], 0); valid = window_valid(D, P); rows = {}
    for kind, _, _ in EV_KINDS:
        ev = pad_events(D, kind, valid) if kind.startswith('pad') else run_events(D, kind, valid)
        if len(ev) < EV_MIN: continue
        null = []
        while len(null) < N_SHIFT:
            r = random_times(valid, len(ev), rng)
            if r is None: break
            null.append(average_around(P, r))
        if len(null) < N_SHIFT: continue
        rows[kind] = dict(name=name, mouse=D['mouse'], n=len(ev), avg=average_around(P, ev), null=np.array(null, np.float32))
        if kind.startswith('pad'):                                      # the same without running, where it is measured (a check, not drawn)
            e2 = pad_events(D, kind, valid, no_run=True)
            if len(e2) >= EV_MIN: rows[kind + '_norun'] = dict(name=name, mouse=D['mouse'], n=len(e2), avg=average_around(P, e2))
    return rows


def triggered_all():
    out = {}
    for n in bd.ensure():
        for kind, row in triggered(n, np.random.default_rng(int(n[-4:]) + int(n[-11:-5]))).items(): out.setdefault(kind, []).append(row)
    return out


def ev_summary(ev):
    """-> {kind: dict(by = mouse means of the change, chance = 95 % range of the RB24 mean at random times, p)}"""
    S = {}
    for kind in [k for k, _, _ in EV_KINDS] + ['pad_on_norun', 'pad_off_norun']:
        rows = ev.get(kind, [])
        S[kind] = dict(by=pc.by_mouse([(r['mouse'], float(r['avg'][EV_RESP].mean())) for r in rows]), chance=None, p=np.nan, events=[r['n'] for r in rows])
        rb = [r for r in rows if r['mouse'] == 'RB24' and 'null' in r]
        if rb:
            null = np.mean([r['null'][:, EV_RESP].mean(1) for r in rb], 0)            # each draw: mean over the RB24 recordings
            obs = S[kind]['by']['RB24']['mean']
            S[kind].update(chance=tuple(np.percentile(null, [2.5, 97.5])), p=float((1 + (np.abs(null) >= abs(obs)).sum()) / (1 + len(null))))
    return S


# ------------------------------------------------------------------------------------------------ summaries
def have(res, key, mouse=None): return [r for r in res if key in r['beh'] and (mouse is None or r['mouse'] == mouse)]


def summary(res):
    S = {}
    for key, _ in BEH:
        rs = have(res, key)
        S[key] = dict(peak=pc.by_mouse([(r['mouse'], r['beh'][key]['peak']) for r in rs]),
                      lag=pc.by_mouse([(r['mouse'], r['beh'][key]['lag']) for r in rs if r['beh'][key]['p'] < 0.01]),
                      n=len(rs), above=sum(r['beh'][key]['p'] < 0.01 for r in rs),
                      lag_median=float(np.median([r['beh'][key]['lag'] for r in rs if r['beh'][key]['p'] < 0.01] or [np.nan])))
    return S


def d_legend(ev, SE):
    """the paragraph on panel d, with its numbers"""
    def one(kind):
        s = SE[kind]; b = s['by'].get('RB24')
        if b is None: return None
        txt = '%+.1f %%' % b['mean'] + (' [%+.1f, %+.1f]' % (b['lo'], b['hi']) if np.isfinite(b['lo']) else '')
        ch = ' (chance %+.1f to %+.1f)' % s['chance'] if s['chance'] else ''
        return txt + ch + ', %d recordings' % b['n']
    main = '; '.join('%s %s' % (w.lower(), one(k)) for k, w, _ in EV_KINDS if one(k))
    norun = '; '.join('%s %s' % (w.lower(), one(k + '_norun')) for k, w in (('pad_on', 'pad starts'), ('pad_off', 'pad stops')) if one(k + '_norun'))
    other = '; '.join('%s %s %+.1f %% (%d rec.)' % (m, w.lower(), SE[k]['by'][m]['mean'], SE[k]['by'][m]['n']) for k, w, _ in EV_KINDS for m in ('RB22', 'RB23') if m in SE[k]['by'])
    return ("**d**, The mean axon signal around the start and the end of whisker-pad movement (left two) and of running (right two): time 0 is the event, the signal is the change from the "
            "2 s before it (-2 to -0.5 s), in %% of brightness, spontaneous time only. Lines: mean over the recordings of each mouse (RB22 is one recording); blue band: 95 %% interval over the "
            "RB24 recordings; grey: 95 %% range of the RB24 average at random stimulus-free times, with the same number of events per recording. A recording needs at least %d events. "
            "Pad events: the pad moves in at least 80 %% of the 2 s after and in at most 20 %% of the 2 s before (the reverse for stops), at least 6 s apart; running events as in Figure 1. "
            "The signal is smoothed over 0.5 s, so a change can begin before time 0.\n\nMean change 0 to 2 s after the event, RB24 (mean [95 %% interval], chance range of the mean): %s. "
            "With the pad events limited to times when the mouse does not run (recordings with running measured): %s. Other mice: %s." % (EV_MIN, main, norun or 'too few events', other or 'none'))


def write_d(ev, SE):
    with open(os.path.join(pc.OUT, 'Figure2d_numbers.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['mouse', 'recording', 'event', 'events_used', 'change_pct_of_brightness_0_to_2s'])
        for kind in [k for k, _, _ in EV_KINDS] + ['pad_on_norun', 'pad_off_norun']:
            for r in ev.get(kind, []): w.writerow([r['mouse'], pc.label(r['name']), kind, r['n'], '%.2f' % r['avg'][EV_RESP].mean()])
        for kind, s in SE.items():
            for m, b in s['by'].items():
                w.writerow([m + ' mean', '%d recordings' % b['n'], kind, '', '%.2f' % b['mean'], '%.2f' % b['lo'] if np.isfinite(b['lo']) else '', '%.2f' % b['hi'] if np.isfinite(b['hi']) else '',
                            ('chance %.2f to %.2f, p %.4f' % (*s['chance'], s['p'])) if (m == 'RB24' and s['chance']) else ''])


def write(res, S, exs, ev, SE):
    write_d(ev, SE)
    with open(os.path.join(pc.OUT, 'Figure2_numbers.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['mouse', 'recording', 'behaviour', 'usable_s', 'peak_r', 'lag_s_behaviour_after_axons', 'p_shift', 'chance_95'])
        for r in res:
            for key, _ in BEH:
                if key in r['beh']:
                    b = r['beh'][key]; w.writerow([r['mouse'], pc.label(r['name']), key, '%.0f' % b['seconds'], '%.3f' % b['peak'], '%.1f' % b['lag'], '%.4f' % b['p'], '%.3f' % b['chance95']])
            for (who, key), v in r['controls'].items(): w.writerow([r['mouse'], pc.label(r['name']), '%s vs %s' % (who, key), '', '%.3f' % v])
    lines = []
    for key, word in BEH:
        s = S[key]
        lines.append('- %s: %s; above chance (p < 0.01) in %d of %d recordings; median lag %+.1f s.' % (
            word.capitalize(), '; '.join('%s mean peak r %.2f (%d rec.)' % (m, v['mean'], v['n']) for m, v in s['peak'].items()), s['above'], s['n'], s['lag_median']))
    text = """# Figure 2. The axon signal follows whisking, running and pupil; the pupil comes later

Spontaneous time only (no stimulus, nor the 10 s after one). Axon mean over fibres; axon and behaviour with slow drift removed and smoothed alike.

**a**, Two recordings (%s), 5 min each without stimuli, drawn as in Figure 1: mean of all axons and the three single fibres of best signal-to-noise (at least 20 um
apart), in %% of brightness with the scale bar at the right; whisker-pad motion (log scale, as in the correlations) and pupil diameter; grey bands, running. The 5 min are the stretch with most running
switches in each recording, picked from the behaviour alone. Right of each name, the highest correlation (panel b measure) of the mean axon with each behaviour over the
whole recording.

**b**, One column per behaviour: correlation against lag, averaged over the recordings of each mouse; grey, the 95 %% range of the same average with the
behaviour shifted in time.  A positive lag means the behaviour comes after the axons.  Dots under the curves, the lag of the peak in each recording above chance.

**c**, Highest correlation of each recording with the axons, with the surrounding neuropil (around) and with control spots that are not axons (spots; picked in
some recordings only; the number of recordings is under each).  Diamonds, mouse means with 95 %% interval; dashed, median chance level for the axons.

%s

%s

Whisking index and running are not used for RB23. Lags include the rise time of the calcium indicator, so they do not say which neurons fire first.
""" % (', '.join(pc.label(E['name']) for E in exs), '\n'.join(lines), d_legend(ev, SE))
    open(os.path.join(pc.OUT, 'Figure2_legend.md'), 'w', encoding='utf-8').write(text)


# ------------------------------------------------------------------------------------------------ figure
COLUMN = {'pad': 'Whisker-pad motion', 'whisk': 'Whisking index', 'pupil': 'Pupil diameter', 'run': 'Running'}
LEFT, WIDTH, GAP = 0.085, 0.2062, 0.025




W_IN = 7.2
X0, XW = 0.78, 5.95                                      # left edge and width of the traces (in); the 20 % bar sits to the right


def at(fig, x0, ytop, w, h, **kw):
    """axes from inches: left edge, top edge measured from the top of the figure, width, height"""
    W, H = fig.get_size_inches()
    return fig.add_axes([x0 / W, 1 - (ytop + h) / H, w / W, h / H], **kw)


def pick_axons(D):
    """the N_AXONS fibres of best signal-to-noise (99th percentile - median over the noise of one step), at least AXON_GAP_UM apart.  The behaviour plays no part"""
    X = np.asarray(D['fib_det'], float); snr = []
    for x in X:
        v = x[np.isfinite(x)]; noise = 1.4826 * np.median(np.abs(np.diff(v))) / np.sqrt(2)
        snr.append((np.percentile(v, 99) - np.median(v)) / max(noise, 1e-9))
    cen = []
    for k in range(X.shape[0]):
        idx = np.flatnonzero(np.asarray(D['fib']) == k)
        cen.append(np.array([np.mean(np.concatenate([D['pix'][i][0] for i in idx])) * D['py'], np.mean(np.concatenate([D['pix'][i][1] for i in idx])) * D['px']]))
    top = []
    for k in np.argsort(snr)[::-1]:
        if all(np.hypot(*(cen[k] - cen[j])) >= AXON_GAP_UM for j in top): top.append(int(k))
        if len(top) == N_AXONS: break
    return top


def example_data(name):
    """EXAMPLE_S of stimulus-free time, the way Figure 1 picks it: the stretch with most running switches (share running close to 0.4).  Where running is not
    measured: most whisker-pad + pupil change.  The axons play no part.  Signals as Figure 1: % of brightness; whisker-pad motion on a log scale (as in the
    correlations: the linear trace is ruled by a few spikes); pupil diameter in % of its 99.5th percentile.  The stretch needs the pad trace complete and 90 % of the pupil"""
    D = bd.load(name); P = np.nanmean(D['fib_det'], 0); n, L = len(P), int(EXAMPLE_S / DT)
    run = None if D['run_why_not'] else np.nan_to_num(D['run']) > 0.5
    ok = D['spont'] & np.isfinite(P) & np.isfinite(D['pad'])
    best, score = None, -1e9
    for i0 in range(0, n - L, int(5 / DT)):
        if not ok[i0:i0 + L].all() or np.isfinite(D['pupil'][i0:i0 + L]).mean() < 0.9: continue
        if run is not None: r = run[i0:i0 + L]; sc = np.sum(r[1:] != r[:-1]) - 20 * abs(r.mean() - 0.4)
        else: sc = np.nanstd(D['pad'][i0:i0 + L]) / np.nanstd(D['pad']) + np.nanstd(D['pupil'][i0:i0 + L]) / np.nanstd(D['pupil'])
        if sc > score: best, score = i0, sc
    if best is None: raise RuntimeError('%s: no %.0f s stimulus-free stretch' % (name, EXAMPLE_S))
    sl = slice(best, best + L)
    ids = pick_axons(D)
    return dict(name=name, mouse=D['mouse'], start_s=best * DT, t=np.arange(L) * DT, pop=P[sl], fibres=[np.asarray(D['fib_det'][k], float)[sl] for k in ids], axon_ids=ids,
                face=np.asarray(D['pad'], float)[sl], pupil=np.asarray(D['pupil'], float)[sl], run=None if run is None else run[sl])


def panel_example(fig, ytop, E, row):
    """one recording drawn as Figure 1 a: axons (mean + single fibres, stacked), whisker-pad motion, pupil; grey = running.  Returns the y of its bottom (in)"""
    t, run = E['t'], E['run']; col = MOUSE_C[E['mouse']]
    H_AX, H_ROW, SEP = 1.2, 0.36, 0.07
    y_ax = ytop + 0.25; y_pad = y_ax + H_AX + SEP; y_pup = y_pad + H_ROW + SEP
    axes = [at(fig, X0, y_ax, XW, H_AX), at(fig, X0, y_pad, XW, H_ROW), at(fig, X0, y_pup, XW, H_ROW)]
    edges = None if run is None else np.flatnonzero(np.diff(np.r_[0, run.astype(int), 0]))
    for ax in axes:
        if edges is not None:
            for a, b in zip(edges[::2], edges[1::2]): ax.axvspan(t[a] - DT / 2, t[min(b, len(t) - 1)] + DT / 2, color='#e3e3e3', lw=0, zorder=0)
        ax.set_xlim(0, EXAMPLE_S); ax.set_xticks([]); ax.set_yticks([]); ax.patch.set_alpha(0); [sp.set_visible(False) for sp in ax.spines.values()]
    ax = axes[0]
    traces = [E['pop']] + E['fibres']; names = ['all axons'] + ['axon %d' % (i + 1) for i in range(len(E['fibres']))]
    spread = [np.nanpercentile(x, 99.5) - np.nanpercentile(x, 0.5) for x in traces]
    offs = [0.0]
    for i in range(1, len(traces)): offs.append(offs[-1] - 0.75 * max(spread[i], spread[i - 1]))
    for i, (x, o, nm) in enumerate(zip(traces, offs, names)):
        ax.plot(t, x + o, color=col if i == 0 else INK, lw=0.9 if i == 0 else 0.5)
        ax.annotate(nm, xy=(0, o + np.nanmedian(x)), xytext=(-3, 0), textcoords='offset points', ha='right', va='center', fontsize=6)
    bar = 20 if spread[0] > 30 else 10
    y0 = offs[0] + np.nanpercentile(traces[0], 99.5) - bar
    ax.plot([EXAMPLE_S * 1.008] * 2, [y0, y0 + bar], color=INK, lw=1.2, clip_on=False)
    ax.annotate('%d %%' % bar, xy=(EXAMPLE_S * 1.008, y0 + bar / 2), xytext=(3, 0), textcoords='offset points', va='center', fontsize=6, annotation_clip=False)
    for ax, key, nm in ((axes[1], 'face', 'whisker-pad\nmotion (log)'), (axes[2], 'pupil', 'pupil')):
        ax.plot(t, E[key], color=INK2, lw=0.6)
        ax.annotate(nm, xy=(0, 0.5), xycoords='axes fraction', xytext=(-3, 0), textcoords='offset points', ha='right', va='center', fontsize=6)
    ax = axes[2]
    ax.plot([EXAMPLE_S - 60, EXAMPLE_S], [-0.12, -0.12], color=INK, lw=1.2, transform=ax.get_xaxis_transform(), clip_on=False)
    ax.annotate('1 min', xy=(EXAMPLE_S - 30, -0.16), xycoords=ax.get_xaxis_transform(), xytext=(0, -2), textcoords='offset points', ha='center', va='top', fontsize=6, annotation_clip=False)
    if run is not None: ax.annotate('grey = running', xy=(0, -0.16), xycoords=ax.get_xaxis_transform(), xytext=(0, -2), textcoords='offset points', ha='left', va='top', fontsize=6, color=INK2, annotation_clip=False)
    W, H = fig.get_size_inches()
    fig.text(X0 / W, 1 - (ytop + 0.12) / H, pc.label(E['name']), fontsize=7.5, fontweight='bold', va='baseline')
    if row is not None:
        txt = ', '.join('%s %.2f' % (wd, row['beh'][k]['peak']) for k, wd in (('pad', 'pad'), ('whisk', 'whisking'), ('pupil', 'pupil'), ('run', 'running')) if k in row['beh'])
        fig.text((X0 + XW) / W, 1 - (ytop + 0.12) / H, 'whole recording, highest r of the mean axon with  %s' % txt, fontsize=6, color=INK2, ha='right', va='baseline')
    return y_pup + H_ROW + 0.3


def panel_timing(ax, res, key, rng):
    lag_s = LAGS * DT
    ax.axvline(0, color=INK2, lw=0.6); ax.axhline(0, color=INK2, lw=0.6)
    for m in MICE:
        rs = have(res, key, m)
        if not rs: continue
        if m == 'RB24':                                    # chance of the average: one independent shift per recording, 1000 times
            null = np.mean([r['beh'][key]['null'][rng.permutation(N_SHIFT)] for r in rs], 0)
            ax.fill_between(lag_s, np.percentile(null, 2.5, 0), np.percentile(null, 97.5, 0), color='#d9d9d9', lw=0, zorder=0)
        ax.plot(lag_s, np.mean([r['beh'][key]['curve'] for r in rs], 0), color=MOUSE_C[m], lw=1.4)
    for r in have(res, key):                               # each recording's own peak lag, under the curves
        b = r['beh'][key]
        if b['p'] < 0.01: ax.plot(b['lag'] + rng.uniform(-0.07, 0.07), -0.16 + rng.uniform(-0.04, 0.04), 'o', ms=2.4, color=MOUSE_C[r['mouse']], alpha=0.6, mew=0)
    ax.set_xlim(-5, 5); ax.set_xticks([-4, -2, 0, 2, 4]); ax.set_ylim(-0.23, 0.65); ax.set_yticks([0, 0.2, 0.4, 0.6])


def panel_strength(ax, res, key, rng):
    """-> RB24 mean on the axons, around them, on non-axon spots"""
    vals = [[], [], []]
    for r in have(res, key):
        v = [r['beh'][key]['peak'], r['controls'].get(('surroundings', key), np.nan), r['controls'].get(('control spots', key), np.nan)]
        ax.plot(np.arange(3) - 0.12 + rng.uniform(-0.07, 0.07), v, color=MOUSE_C[r['mouse']], lw=0.5, alpha=0.35, marker='o', ms=2.2, mew=0)
        for k, x in enumerate(v):
            if np.isfinite(x): vals[k].append((r['mouse'], x))
    means = []
    for k in range(3):
        s_ = pc.by_mouse(vals[k]); means.append(s_['RB24']['mean'] if 'RB24' in s_ else np.nan)
        for i, (m, s) in enumerate(s_.items()):
            at = k + 0.14 + 0.11 * i
            if np.isfinite(s['lo']): ax.plot([at, at], [s['lo'], s['hi']], color=MOUSE_C[m], lw=1.2)
            ax.plot(at, s['mean'], 'D', ms=3.6, color=MOUSE_C[m], mec='white', mew=0.5, zorder=4)
    ax.axhline(0, color=INK2, lw=0.6)
    ax.plot([-0.4, 0.45], [np.median([r['beh'][key]['chance95'] for r in have(res, key)])] * 2, color=INK, lw=0.9, ls=(0, (3, 2)))
    ax.set_xlim(-0.45, 2.55); ax.set_xticks(range(3)); ax.set_xticklabels(['%s\n(%d)' % (w, len(v)) for w, v in zip(('axons', 'around', 'spots'), vals)])
    ax.set_yticks([0, 0.4, 0.8])
    return means


def panel_events(ax, ev, kind, ylim, rng):
    """the mean axon around one kind of event: mouse means; blue band = 95 % interval over the RB24 recordings; grey = chance (RB24 average at random times)"""
    ax.axvline(0, color=INK2, lw=0.6, ls=(0, (2, 2))); ax.axhline(0, color=INK2, lw=0.6)
    for m in MICE:
        rs = [r for r in ev.get(kind, []) if r['mouse'] == m]
        if not rs: continue
        M = np.array([r['avg'] for r in rs])
        if m == 'RB24':
            null = np.mean([r['null'] for r in rs], 0)                      # draws x bins, the RB24 average at random times
            ax.fill_between(EV_T, np.percentile(null, 2.5, 0), np.percentile(null, 97.5, 0), color='#d9d9d9', lw=0, zorder=0)
            if len(M) > 1:
                d = M[rng.integers(0, len(M), (2000, len(M)))].mean(1)
                ax.fill_between(EV_T, *np.percentile(d, [2.5, 97.5], 0), color=MOUSE_C[m], alpha=0.2, lw=0)
        ax.plot(EV_T, M.mean(0), color=MOUSE_C[m], lw=1.4)
    ax.set_xlim(-2, 4); ax.set_xticks([-2, 0, 2, 4]); ax.set_ylim(*ylim)


def figure(res, names=None, stem='Figure2_behaviour', full=True, ev=None):
    if ev is None:
        if not os.path.isfile(SAVED_EV): pickle.dump(triggered_all(), open(SAVED_EV, 'wb'))
        ev = pickle.load(open(SAVED_EV, 'rb'))
    SE = ev_summary(ev)
    S = summary(res); pc.style(); exs = [example_data(n) for n in (names or EXAMPLES)]
    Y_A = 0.1; y = Y_A + 0.3
    heights = []
    for _ in exs: heights.append(y); y += 0.25 + 1.2 + 0.07 + 0.36 + 0.07 + 0.36 + 0.3
    Y_B = y + 0.05; AX_B = Y_B + 0.5; H_B = 0.85
    Y_C = AX_B + H_B + 0.55; AX_C = Y_C + 0.38; H_C = 0.9
    Y_D = AX_C + H_C + 0.75; AX_D = Y_D + 0.5; H_D = 1.0; Y_LEG = AX_D + H_D + 0.6; H = Y_LEG + 0.2
    fig = plt.figure(figsize=(W_IN, H)); rng = np.random.default_rng(3); fy = lambda v: 1 - v / H
    for E, y0 in zip(exs, heights): panel_example(fig, y0, E, next((r for r in res if r['name'] == E['name']), None))
    means = {}
    low = min([v for r in res for v in r['controls'].values()] + [b['peak'] for r in res for b in r['beh'].values()])
    for c, (key, _) in enumerate(BEH):
        axt = at(fig, (LEFT + c * (WIDTH + GAP)) * W_IN, AX_B, WIDTH * W_IN, H_B); panel_timing(axt, res, key, rng)
        pc.title(axt, COLUMN[key], 'median lag %+.1f s' % S[key]['lag_median'])
        axt.set_xlabel('behaviour lag (s)', labelpad=1)
        axs = at(fig, (LEFT + c * (WIDTH + GAP)) * W_IN, AX_C, WIDTH * W_IN, H_C); means[key] = panel_strength(axs, res, key, rng); axs.set_ylim(low - 0.06, 1.0)
        axs.set_title('%d of %d rec. above chance' % (S[key]['above'], S[key]['n']), loc='left', fontsize=6, fontweight='normal', color=INK2, pad=3)
        if c: plt.setp(axt.get_yticklabels(), visible=False); plt.setp(axs.get_yticklabels(), visible=False)
        else: axt.set_ylabel('correlation', labelpad=1); axs.set_ylabel('highest correlation', labelpad=1)
    # panel d: the mean axon around starts and stops
    shown = []                                    # the mouse means and (RB24) mean +- 2 standard errors over recordings: the axis holds all of them
    for k, _, _ in EV_KINDS:
        for m in MICE:
            M = np.array([r['avg'] for r in ev.get(k, []) if r['mouse'] == m])
            if len(M): se = 2 * M.std(0, ddof=1) / np.sqrt(len(M)) if len(M) > 1 else 0 * M[0]; shown += [M.mean(0) - se, M.mean(0) + se]
    ylim = (5 * np.floor(np.min(shown) / 5 - 0.1), 5 * np.ceil(np.max(shown) / 5 + 0.1))
    for c, (kind, word, when) in enumerate(EV_KINDS):
        axd = at(fig, (LEFT + c * (WIDTH + GAP)) * W_IN, AX_D, WIDTH * W_IN, H_D); panel_events(axd, ev, kind, ylim, rng)
        b = SE[kind]['by'].get('RB24')
        pc.title(axd, word, ('%+.1f %% in 0-2 s, %d rec.' % (b['mean'], b['n'])) if b else 'RB24: too few events')
        axd.set_xlabel('time from %s (s)' % when, labelpad=1); axd.set_yticks(np.arange(ylim[0], ylim[1] + 1, 5))
        if c: plt.setp(axd.get_yticklabels(), visible=False)
        else: axd.set_ylabel('axon signal change\n(% of brightness)', labelpad=1)
    sign = {'pad_on': 1, 'pad_off': -1, 'run_start': 1, 'run_stop': -1}

    def as_expected(k):
        s = SE[k]; b = s['by'].get('RB24')
        return b is not None and np.isfinite(b['lo']) and np.sign(b['mean']) == sign[k] and (b['lo'] > 0 or b['hi'] < 0) and s['p'] < 0.01
    head_d = ('The axons rise when the pad starts moving or the mouse starts running, and fall when they stop' if all(as_expected(k) for k in sign)
              else 'Axon signal around the start and the end of pad movement and of running')
    fig.text(LEFT, fy(Y_D + 0.1), head_d, fontsize=7.5, fontweight='bold', va='baseline')
    # titles: the answers
    fig.text(X0 / W_IN, fy(Y_A + 0.1), 'The axons rise and fall with running, whisker-pad motion and pupil size', fontsize=7.5, fontweight='bold', va='baseline')
    together = [w for k, w in (('pad', 'pad'), ('whisk', 'whisking'), ('run', 'running')) if abs(S[k]['lag_median']) <= 0.4]
    late = S['pupil']['lag_median']
    head = '%s change with the axons' % (', '.join(together[:-1]) + ' and ' + together[-1] if len(together) > 1 else together[0]) if together else 'Timing differs between behaviours'
    if late > 0.4: head += '; the pupil follows %.1f s later' % late
    fig.text(LEFT, fy(Y_B + 0.1), head[0].upper() + head[1:], fontsize=7.5, fontweight='bold', va='baseline')
    lower = all(m[1] < m[0] and not m[2] >= m[0] for m in means.values())
    axon = [m[0] for m in means.values()]
    fig.text(LEFT, fy(Y_C + 0.1), 'On the axons r is about %.1f; %s' % (np.mean(axon), 'around them and on spots that are not axons it is much lower' if lower else 'the controls are not clearly lower'),
             fontsize=7.5, fontweight='bold', va='baseline')
    pc.mouse_legend(fig, fy(Y_LEG), [m for m in MICE if any(have(res, k, m) for k, _ in BEH)],
                    extra=[plt.Line2D([], [], color='#d9d9d9', lw=5, label='chance range (RB24)'),
                           plt.Line2D([], [], color=INK, lw=0.9, ls=(0, (3, 2)), label='chance level'),
                           plt.Line2D([], [], color=INK2, marker='D', ls='', ms=3.6, label='mouse mean')])
    for y_, ch in ((Y_A + 0.1, 'a'), (Y_B + 0.1, 'b'), (Y_C + 0.1, 'c'), (Y_D + 0.1, 'd')): fig.text(0.012, fy(y_), ch, fontsize=10, fontweight='bold', va='baseline')
    pc.save(fig, stem)
    if not full: return
    write(res, S, exs, ev, SE)
    for E in exs: print(pc.label(E['name']), 'stretch starts at %.0f s' % E['start_s'], 'fibres shown', E['axon_ids'])
    for key, _ in BEH:
        s = S[key]
        print('%-6s above chance %d/%d  median lag %+.2f  ' % (key, s['above'], s['n'], s['lag_median']) + ' | '.join('%s %.2f [%.2f, %.2f] n %d' % (m, v['mean'], v['lo'], v['hi'], v['n']) for m, v in s['peak'].items()))
    print('controls RB24 (axons, around, spots):', {k: [round(float(x), 2) for x in v] for k, v in means.items()})
    for kind, word, _ in EV_KINDS:
        sm = SE[kind]; print('panel d  %-10s ' % kind + ' | '.join('%s %+.2f [%s] n %d' % (m, v['mean'], ('%+.2f, %+.2f' % (v['lo'], v['hi'])) if np.isfinite(v['lo']) else 'one rec.', v['n']) for m, v in sm['by'].items()) +
              ('  chance %+.2f..%+.2f p %.4f' % (*sm['chance'], sm['p']) if sm['chance'] else '') + '  events %s' % sm['events'])
    for kind in ('pad_on_norun', 'pad_off_norun'):
        sm = SE[kind]; print('panel d  %-12s ' % kind + ' | '.join('%s %+.2f n %d' % (m, v['mean'], v['n']) for m, v in sm['by'].items()))


def main():
    if sys.argv[1:] == ['figure']: figure(pickle.load(open(SAVED, 'rb'))); return
    res = [analyse(n) for n in bd.ensure()]
    pickle.dump(res, open(SAVED, 'wb'))
    ev = triggered_all(); pickle.dump(ev, open(SAVED_EV, 'wb'))
    figure(res, ev=ev)


if __name__ == '__main__':
    main()
