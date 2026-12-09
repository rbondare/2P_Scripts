"""Figure 1: the LC-axon signal follows the animal's state (running, whisker pad), in spontaneous periods only.

    miniforge3\\python.exe -B fig1_state.py            compute (a few minutes), then both figures, numbers, legend
    miniforge3\\python.exe -B fig1_state.py figure     redraw from the saved results

SPONTANEOUS  paper_common.spontaneous: no flash / loom / bar / full-field flash / corridor / square, and none in the 10 s before.
RUNNING STARTS / STOPS  still for >= 4 s (<= 10 % running) then running for >= 4 s (>= 80 %), or the reverse, the whole 8 s stimulus-free.
  step = signal 1..4 s after minus 4..1 s before, minus the same at random stimulus-free times (bleaching drift).  A recording needs >= 4 switches.
  Other windows and limits: VARIANTS, drawn in Figure1_supplement.
PAD STILL vs MOVING  0.2 s steps; still = fewer than half of the camera frames show the whisker pad moving.  Signal = mean of the fibres, running median over
  +-150 s removed (so states longer than a few minutes are partly absorbed: the difference is, if anything, too small).  A recording needs >= 60 s of each.
EXAMPLE  one recording (EXAMPLE), the 5 stimulus-free minutes with most running switches; the stretch is picked from the behaviour alone.
"""
import os, sys, csv, math, pickle
from multiprocessing import Pool
import numpy as np
from scipy import ndimage as ndi, stats
import paper_common as pc
from paper_common import plt, INK, INK2, GRID_C, BAND_C, MOUSE_C, MICE, ROI_C
import sbf
import sets as SS
import running as RUN
import brightness_qc as bq
import within as W

EXAMPLE = 'AnimalRB24_261021_1630'
EXAMPLE_S = 300.0
FIBRE_GAP_UM = 20.0          # the three example fibres are at least this far apart, so they are not pieces of one branch
STEP_S = 0.2
MIN_STATE_S = 60.0
BLOCK_S = 60.0
N_NULL, N_BOOT = 1000, 2000
SAVED = os.path.join(pc.CACHE, 'fig1_results.pkl')
TG = np.arange(-4.0, 8.0, 0.5) + 0.25                          # time course around a switch (s)
# name: still_s, run_s, share limits, baseline and response windows (s), which stimulus-free time
VARIANTS = [
    ('4 s (used in Figure 1)', dict(still_s=4, run_s=4, lo=0.1, hi=0.8, pre=(-4, -1), post=(1, 4), mode='free')),
    ('2 s', dict(still_s=2, run_s=2, lo=0.1, hi=0.8, pre=(-2, -0.5), post=(0.5, 2), mode='free')),
    ('8 s (previous version)', dict(still_s=8, run_s=8, lo=0.1, hi=0.8, pre=(-8, -2), post=(2, 8), mode='free')),
    ('4 s, strict: 0 % / 100 %', dict(still_s=4, run_s=4, lo=0.0, hi=1.0, pre=(-4, -1), post=(1, 4), mode='free')),
    ('4 s, loose: 20 % / 60 %', dict(still_s=4, run_s=4, lo=0.2, hi=0.6, pre=(-4, -1), post=(1, 4), mode='free')),
    ('1 s still, 2 s running, 1 s before vs after', dict(still_s=1, run_s=2, lo=0.1, hi=0.8, pre=(-1, 0), post=(0, 1), mode='free')),
    ('4 s, dedicated grey screen only', dict(still_s=4, run_s=4, lo=0.1, hi=0.8, pre=(-4, -1), post=(1, 4), mode='grey')),
]
MAIN = VARIANTS[0][1]


# ------------------------------------------------------------------------------------------------ one recording
def binned(t, x, edges):
    """mean of x in every step (NaN where a step has no sample)"""
    i = np.searchsorted(edges, t, side='right') - 1; ok = (i >= 0) & (i < len(edges) - 1) & np.isfinite(x)
    n = np.bincount(i[ok], minlength=len(edges) - 1); s = np.bincount(i[ok], weights=x[ok], minlength=len(edges) - 1)
    return np.where(n > 0, s / np.maximum(n, 1), np.nan)


def course_around(R, t_ev, ok_img, pre, neuropil):
    """mean over switches and fibres of the change from the baseline `pre`, % of brightness, on TG; samples with a stimulus are left out"""
    t, fib, nf = R['t'], R['fib'], R['nf']
    M = np.zeros((nf, len(fib))); M[fib, np.arange(len(fib))] = 1.0; M /= M.sum(1, keepdims=True)
    out = np.full((len(t_ev), len(TG)), np.nan)
    for e, te in enumerate(t_ev):
        i0, i1, b0, b1 = np.searchsorted(t, [te + TG[0] - 0.25, te + TG[-1] + 0.25, te + pre[0], te + pre[1]])
        j = min(np.searchsorted(t, te), len(t) - 1)
        base = (R['f'][:, b0:b1] - neuropil * R['fn'][:, b0:b1]).mean(1)
        d = (M @ (100.0 * (R['f'][:, i0:i1] - neuropil * R['fn'][:, i0:i1] - base[:, None]) / R['bright'][:, j][:, None])).mean(0)
        d = np.where(ok_img[i0:i1], d, np.nan)
        out[e] = binned(t[i0:i1] - te, d, np.r_[TG - 0.25, TG[-1] + 0.25])
    return np.nanmean(out, 0)


def switch_steps(R, t_ev, pool, V, rng, neuropil, n_null):
    """steps (switches x fibres) with the drift removed, the chance steps around 0, and the drift.  Chance = the same step at random stimulus-free times
    20-600 s from each switch"""
    near = [pool[(np.abs(pool - te) >= 20) & (np.abs(pool - te) <= 600)] for te in t_ev]
    near = [c if len(c) else pool for c in near]
    null = np.array([np.nanmean(W.steps(R, np.array([c[rng.integers(len(c))] for c in near]), V['post'], neuropil, V['pre'])) for _ in range(n_null)])
    drift = float(null.mean())
    return W.steps(R, t_ev, V['post'], neuropil, V['pre']) - drift, null - drift, drift


def running_steps(R, B, ok_cam, ok_img, V, rng, kind, full):
    t_ev, pool = pc.running_switches(B, R['bad5'], R['t'][-1], ok_cam, kind, V['still_s'], V['run_s'], V['lo'], V['hi'])
    if len(t_ev) < W.MIN_EV: return dict(why='%d running %ss, %d needed' % (len(t_ev), kind, W.MIN_EV), n=len(t_ev))
    S, null, drift = switch_steps(R, t_ev, pool, V, rng, bq.NEUROPIL, N_NULL if full else 200)
    d = dict(n=len(t_ev), value=float(np.nanmean(S)), draws=W.event_boot(S, rng), chance=np.percentile(null, [2.5, 97.5]))
    d['lo'], d['hi'] = np.percentile(d['draws'], [2.5, 97.5])
    if not full: return d
    slope = (TG - np.mean(V['pre'])) / (np.mean(V['post']) - np.mean(V['pre']))
    d['course'] = course_around(R, t_ev, ok_img, V['pre'], bq.NEUROPIL) - drift * slope
    Rn = dict(R, f=R['fn'], fn=np.zeros_like(R['fn']))                                # the surroundings alone
    d['np_course'] = course_around(Rn, t_ev, ok_img, V['pre'], 0.0) - switch_steps(Rn, t_ev, pool, V, rng, 0.0, 200)[2] * slope
    spots = W.spot_load(R)                                                           # control spots picked by hand (some recordings)
    if spots is not None:
        d['spot_course'] = course_around(spots, t_ev, ok_img, V['pre'], bq.NEUROPIL) - switch_steps(spots, t_ev, pool, V, rng, bq.NEUROPIL, 200)[2] * slope
    return d


def quiet_active(name, R, B, rng):
    edges = np.arange(0.0, R['t'][-1], STEP_S); mid = edges[:-1] + STEP_S / 2
    P = binned(R['t'], R['X'].mean(0), edges)
    share = binned(B['tc'], B['moving'].astype(float), edges)
    use = np.isfinite(P) & ~R['bad5'][np.minimum((mid // 300).astype(int), len(R['bad5']) - 1)]
    use &= pc.spontaneous(name, mid)
    seen = np.isfinite(share); quiet = seen & (share < 0.5); active = seen & (share >= 0.5)
    sec_q, sec_a = float((use & quiet).sum() * STEP_S), float((use & active).sum() * STEP_S)
    if min(sec_q, sec_a) < MIN_STATE_S: return dict(why='%.0f s quiet and %.0f s moving, %.0f s of each needed' % (sec_q, sec_a, MIN_STATE_S), sec_quiet=sec_q, sec_active=sec_a)
    q, a = float(P[use & quiet].mean()), float(P[use & active].mean())
    lo_k = int(60.0 / STEP_S); null = []
    for k in rng.integers(lo_k, len(P) - lo_k, N_NULL):
        qs, as_ = np.roll(quiet, k) & use, np.roll(active, k) & use
        if qs.any() and as_.any(): null.append(P[as_].mean() - P[qs].mean())
    # bootstrap over 60 s blocks
    blk = (mid // BLOCK_S).astype(int); nb = blk.max() + 1; Pz = np.nan_to_num(P)
    S = [np.bincount(blk, weights=Pz * (use & m), minlength=nb) for m in (quiet, active)]
    N = [np.bincount(blk, weights=(use & m).astype(float), minlength=nb) for m in (quiet, active)]
    draws = []
    for _ in range(N_BOOT):
        i = rng.integers(0, nb, nb); nq, na = N[0][i].sum(), N[1][i].sum()
        if nq and na: draws.append(S[1][i].sum() / na - S[0][i].sum() / nq)
    draws = np.array(draws); null = np.array(null)
    return dict(value=a - q, quiet=q, active=a, draws=draws, lo=float(np.percentile(draws, 2.5)), hi=float(np.percentile(draws, 97.5)),
                chance=np.percentile(null, [2.5, 97.5]), p=float((1 + (np.abs(null) >= abs(a - q)).sum()) / (1 + len(null))), sec_quiet=sec_q, sec_active=sec_a)


def example(name, R, B):
    """the data of panel a: stimulus-free stretch chosen from the behaviour alone, three fibres chosen by signal-to-noise alone"""
    X = sbf.xs_vars(name, ['tca', 'tcam', 'FacePadME', 'PupilArea', 'PupilBad'])
    t0 = float(np.atleast_1d(X['tca'])[0]); tc = np.asarray(X['tcam'], float) - t0
    edges = np.arange(0.0, R['t'][-1], STEP_S); run = binned(B['tc'], B['run'].astype(float), edges)
    ok = pc.spontaneous(name, edges + STEP_S / 2)
    L = int(EXAMPLE_S / STEP_S); best, score = None, -1e9
    for i0 in range(0, len(run) - L, int(5.0 / STEP_S)):
        seg = run[i0:i0 + L]
        if np.isfinite(seg).mean() < 0.98 or not ok[i0:i0 + L].all(): continue
        r = seg[np.isfinite(seg)] > 0.5
        s = np.sum(r[1:] != r[:-1]) - 20 * abs(r.mean() - 0.4)
        if s > score: best, score = i0, s
    if best is None: raise RuntimeError('no stimulus-free stretch of %.0f s' % EXAMPLE_S)
    ta, tb = edges[best], edges[best] + EXAMPLE_S
    ed = np.arange(ta, tb + STEP_S / 2, STEP_S)
    fib = R['fib']; raw = 100.0 * (R['f'] - bq.NEUROPIL * R['fn']) / R['bright']
    snr = []
    for k in range(R['nf']):
        x = raw[fib == k].mean(0); noise = 1.4826 * np.median(np.abs(np.diff(x))) / math.sqrt(2)
        snr.append((np.percentile(R['X'][k], 99) - np.median(R['X'][k])) / max(noise, 1e-9))
    d = bq.s2p_dir(name); ops = np.load(os.path.join(d, 'ops.npy'), allow_pickle=True).item(); stat = np.load(os.path.join(d, 'stat.npy'), allow_pickle=True)
    info = SS.info(name)
    cen = np.array([[np.mean(np.concatenate([stat[i]['ypix'] for i in R['rois'][fib == k]])) * info['py'],
                     np.mean(np.concatenate([stat[i]['xpix'] for i in R['rois'][fib == k]])) * info['px']] for k in range(R['nf'])])
    top = []
    for k in np.argsort(snr)[::-1]:                                      # best signal first, but at least FIBRE_GAP_UM from those already taken
        if all(np.hypot(*(cen[k] - cen[j])) >= FIBRE_GAP_UM for j in top): top.append(int(k))
        if len(top) == 3: break
    me = ndi.gaussian_filter1d(np.nan_to_num(np.asarray(X['FacePadME'], float), nan=np.nanmedian(X['FacePadME'])), 3)
    pup = np.asarray(X['PupilArea'], float); pup = np.where(np.asarray(X['PupilBad'], float) > 0, np.nan, pup)
    dia = 2 * np.sqrt(pup / np.pi); dia = 100 * dia / np.nanpercentile(dia, 99.5)
    return dict(t=ed[:-1] + STEP_S / 2 - ta, pop=binned(R['t'], R['X'].mean(0), ed), fibres=[binned(R['t'], R['X'][k], ed) for k in top],
                face=binned(tc, me, ed), pupil=binned(tc, dia, ed), run=binned(B['tc'], B['run'].astype(float), ed) > 0.5, start_s=float(ta),
                img=np.asarray(ops['meanImg'], np.float32), py=info['py'], px=info['px'],
                rois=[(np.asarray(stat[i]['ypix']), np.asarray(stat[i]['xpix'])) for i in R['rois']], roi_fib=np.asarray(fib), top=top)


def analyse(name):
    out = dict(name=name)
    try:
        if not pc.ensure_paw(name): raise RuntimeError('no body video')
        t0 = float(np.atleast_1d(sbf.xs_vars(name, ['tca'])['tca'])[0])
        B = RUN.behaviour(name, t0); R = W.load(name)
        rng = np.random.default_rng(int(name[-4:]) + int(name[-11:-5]))
        ok = {m: (pc.spontaneous(name, B['tc'], m), pc.spontaneous(name, R['t'], m)) for m in ('free', 'grey')}
        fps = 1.0 / np.median(np.diff(B['tc']))
        out.update(n_roi=R['n_roi'], n_fib=R['nf'], run_pct=100 * float(B['run'][ok['free'][0]].mean()), moving_pct=100 * float(B['moving'][ok['free'][0]].mean()),
                   spont_min=float(ok['free'][0].sum() / fps / 60))
        why = pc.NO_RUN_MOUSE.get(pc.mouse(name)) or RUN.excluded(name, B)
        out['variants'] = []
        for i, (_, V) in enumerate(VARIANTS):
            cam, img = ok[V['mode']]
            got = {k: dict(why=why) if why else running_steps(R, B, cam, img, V, rng, k, i == 0) for k in ('start', 'stop')}
            if i == 0: out.update(got)
            out['variants'].append(got)
        out['state'] = quiet_active(name, R, B, rng)
        if name == EXAMPLE: out['example'] = example(name, R, B)
    except Exception as e:
        import traceback; traceback.print_exc()
        out['error'] = '%s: %s' % (type(e).__name__, e)
    print('done', pc.label(name), out.get('error', ''), flush=True)
    return out


# ------------------------------------------------------------------------------------------------ over recordings
MEASURES = [('start', 'running\nstarts'), ('stop', 'running\nstops'), ('state', 'pad moving\nminus still')]


def have(res, key, mouse=None):
    return [r for r in res if 'value' in r.get(key, {}) and (mouse is None or pc.mouse(r['name']) == mouse)]


def summary(res):
    rng = np.random.default_rng(7); S = {}
    for key, _ in MEASURES:
        for m in MICE:
            rs = have(res, key, m)
            if not rs: continue
            v = np.array([r[key]['value'] for r in rs])
            if len(rs) == 1: mean, lo, hi, p = v[0], rs[0][key]['lo'], rs[0][key]['hi'], np.nan
            else:
                mean, lo, hi = W.pooled(v, [r[key]['draws'] for r in rs], rng)
                p = float(stats.wilcoxon(v).pvalue) if len(v) >= 6 else np.nan
            S[key, m] = dict(mean=float(mean), lo=float(lo), hi=float(hi), n=len(rs), up=int((v > 0).sum()), p=p,
                             events=int(sum(r[key].get('n', 0) for r in rs)))
    return S


def p_text(p):
    if not np.isfinite(p): return ''
    return 'p < 0.001' if p < 0.001 else 'p = %.3f' % p


def direction(S, key):
    """'up' / 'down' when every mouse's mean points the same way and RB24's interval excludes 0, else 'mixed'"""
    got = [S[key, m] for m in MICE if (key, m) in S]
    if not got or (key, 'RB24') not in S: return 'mixed'
    a = S[key, 'RB24']
    if a['lo'] > 0 and all(g['mean'] > 0 for g in got): return 'up'
    if a['hi'] < 0 and all(g['mean'] < 0 for g in got): return 'down'
    return 'mixed'


def write_numbers(res, S):
    with open(os.path.join(pc.OUT, 'Figure1_numbers.csv'), 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['mouse', 'recording', 'rois', 'fibres', 'running_pct_spontaneous', 'pad_moving_pct_spontaneous', 'measure', 'used', 'change_pct_of_brightness', 'lo', 'hi', 'chance_lo', 'chance_hi', 'switches', 'quiet_s', 'moving_s', 'why_not_used'])
        for r in res:
            head = [pc.mouse(r['name']), SS.label(r['name']), r.get('n_roi', ''), r.get('n_fib', ''), '%.0f' % r['run_pct'] if 'run_pct' in r else '', '%.0f' % r['moving_pct'] if 'moving_pct' in r else '']
            if 'error' in r: w.writerow(head + ['all', 'no'] + [''] * 8 + [r['error']]); continue
            for key, _ in MEASURES:
                d = r[key]; g = lambda k: '%.3f' % d[k] if k in d else ''
                ch = d.get('chance', (np.nan, np.nan))
                w.writerow(head + [key, 'yes' if 'value' in d else 'no', g('value'), g('lo'), g('hi'), '%.3f' % ch[0] if 'value' in d else '', '%.3f' % ch[1] if 'value' in d else '',
                                   d.get('n', ''), '%.0f' % d['sec_quiet'] if 'sec_quiet' in d else '', '%.0f' % d['sec_active'] if 'sec_active' in d else '', d.get('why', '')])
        w.writerow([])
        w.writerow(['running rule', 'mouse', 'switch', 'recordings', 'mean', 'lo', 'hi', 'switches'])
        for i, (nm, _) in enumerate(VARIANTS):
            for key in ('start', 'stop'):
                for m, s in variant_summary(res, i, key).items():
                    w.writerow([nm, m, key, s['n'], '%.3f' % s['mean'], '%.3f' % s['lo'], '%.3f' % s['hi'], s['events']])
        w.writerow([])
        w.writerow(['mouse', 'measure', 'recordings', 'above_zero', 'mean', 'lo', 'hi', 'wilcoxon_p_across_recordings', 'switches'])
        for (key, m), s in S.items():
            w.writerow([m, key, s['n'], s['up'], '%.3f' % s['mean'], '%.3f' % s['lo'], '%.3f' % s['hi'], '' if not np.isfinite(s['p']) else '%.4f' % s['p'], s['events'] or ''])


def write_legend(res, S):
    def line(key, m):
        if (key, m) not in S: return '%s: no recording could be used' % m
        s = S[key, m]
        return '%s %+.1f %% [%+.1f, %+.1f], %d recording%s, %d above zero%s' % (m, s['mean'], s['lo'], s['hi'], s['n'], 's' if s['n'] > 1 else '', s['up'], ', ' + p_text(s['p']) if np.isfinite(s['p']) else '')
    ex = next(r for r in res if 'example' in r)
    text = """# Figure 1. In spontaneous periods, LC axons in the superior colliculus follow the animal's state

All panels use only time without any stimulus: flash, looming disc, bar, full-field flash, corridor and square periods are left out, and the %d s after them.
In task and passive-square recordings this keeps the waits between squares.

**a**, One recording (%s): mean of all axons and three single fibres, whisker-pad motion and pupil diameter; grey bands = running (read from the forepaws
in the body video). Right, mean image with the accepted ROIs; numbers mark the three fibres. The 5 min shown were chosen from the behaviour alone and the
three fibres by signal-to-noise alone.
**b, c**, Axon signal around the start and the stop of running (>= 4 s still, >= 4 s running). Thin lines, single recordings of RB24; thick blue, their mean;
orange, the RB22 recording; dashed, the surrounding neuropil; dotted, control spots that are not axons. Shading, the response window.
**d**, Mean signal while the whisker pad was still and while it moved; one line per recording.
**e**, Size of the three changes. Dots, recordings; diamonds, mean per mouse with 95 %% interval (recordings and events resampled).
A mouse with one recording has an interval that only describes that recording.
**Supplement**, the same running steps with other windows and limits.

Signal: F - 0.5 Fneu in %% of local brightness, ROIs of one fibre averaged first. Recordings: pool = yes (%d).

- Running starts: %s; %s.
- Running stops: %s; %s.
- Pad moving minus still: %s; %s; %s.

Statistics describe recordings. p values (Wilcoxon signed-rank, RB24 only) treat recordings of one mouse as samples, so they are not evidence about mice in general.
""" % (pc.AFTER_STIM_S, pc.label(ex['name']), len(res), line('start', 'RB24'), line('start', 'RB22'), line('stop', 'RB24'), line('stop', 'RB22'),
       line('state', 'RB24'), line('state', 'RB22'), line('state', 'RB23'))
    open(os.path.join(pc.OUT, 'Figure1_legend.md'), 'w', encoding='utf-8').write(text)


# ------------------------------------------------------------------------------------------------ figure
def panel_example(fig, gs, E):
    left = gs[0].subgridspec(3, 1, height_ratios=[3.2, 1.0, 1.0], hspace=0.08)
    axes = [fig.add_subplot(left[i]) for i in range(3)]
    t = E['t']; run = E['run']
    edges = np.flatnonzero(np.diff(np.r_[0, run.astype(int), 0]))
    for ax in axes:
        for a, b in zip(edges[::2], edges[1::2]): ax.axvspan(t[a] - STEP_S / 2, t[min(b, len(t) - 1)] + STEP_S / 2, color='#e3e3e3', lw=0, zorder=0)
        ax.set_xlim(0, EXAMPLE_S)
        [ax.spines[q].set_visible(False) for q in ('left', 'bottom')]; ax.set_xticks([]); ax.set_yticks([])
    ax = axes[0]
    traces = [E['pop']] + E['fibres']; names = ['all axons', 'axon 1', 'axon 2', 'axon 3']
    spread = [np.nanpercentile(x, 99.5) - np.nanpercentile(x, 0.5) for x in traces]
    offs = [0.0]
    for i in range(1, len(traces)): offs.append(offs[-1] - 0.75 * max(spread[i], spread[i - 1]))
    for i, (x, o, nm) in enumerate(zip(traces, offs, names)):
        ax.plot(t, x + o, color=MOUSE_C['RB24'] if i == 0 else INK, lw=0.9 if i == 0 else 0.5)
        ax.annotate(nm, xy=(0, o + np.nanmedian(x)), xytext=(-3, 0), textcoords='offset points', ha='right', va='center', fontsize=6)
    bar = 20 if spread[0] > 30 else 10
    y0 = offs[0] + np.nanpercentile(traces[0], 99.5) - bar
    ax.plot([EXAMPLE_S * 1.008] * 2, [y0, y0 + bar], color=INK, lw=1.2, clip_on=False)
    ax.annotate('%d %%' % bar, xy=(EXAMPLE_S * 1.008, y0 + bar / 2), xytext=(3, 0), textcoords='offset points', va='center', fontsize=6, annotation_clip=False)
    for ax, key, nm in ((axes[1], 'face', 'whisker\npad motion'), (axes[2], 'pupil', 'pupil')):
        ax.plot(t, E[key], color=INK2, lw=0.6)
        ax.annotate(nm, xy=(0, 0.5), xycoords='axes fraction', xytext=(-3, 0), textcoords='offset points', ha='right', va='center', fontsize=6)
    ax = axes[2]
    ax.plot([EXAMPLE_S - 60, EXAMPLE_S], [-0.08, -0.08], color=INK, lw=1.2, transform=ax.get_xaxis_transform(), clip_on=False)
    ax.annotate('1 min', xy=(EXAMPLE_S - 30, -0.1), xycoords=ax.get_xaxis_transform(), xytext=(0, -2), textcoords='offset points', ha='center', va='top', fontsize=6, annotation_clip=False)
    ax.annotate('grey = running', xy=(0, -0.1), xycoords=ax.get_xaxis_transform(), xytext=(0, -2), textcoords='offset points', ha='left', va='top', fontsize=6, color=INK2, annotation_clip=False)

    img_ax = fig.add_subplot(gs[1]); img_ax.set_anchor('N')
    img = E['img']; h, w = img.shape
    lo, hi = np.percentile(img, [1, 99.3])
    img_ax.imshow(np.clip((img - lo) / (hi - lo), 0, 1) ** 0.8, cmap='gray', extent=[0, w * E['px'], h * E['py'], 0], aspect='equal', interpolation='bilinear')
    for yy, xx in E['rois']:
        m = np.zeros((h + 2, w + 2)); m[yy + 1, xx + 1] = 1
        img_ax.contour(np.arange(-1, w + 1) * E['px'], np.arange(-1, h + 1) * E['py'], m, levels=[0.5], colors=ROI_C, linewidths=0.45)
    for n, k in enumerate(E['top']):
        idx = np.flatnonzero(E['roi_fib'] == k)
        yy = np.concatenate([E['rois'][i][0] for i in idx]); xx = np.concatenate([E['rois'][i][1] for i in idx])
        img_ax.text(xx.mean() * E['px'], yy.mean() * E['py'], str(n + 1), color='white', fontsize=7, fontweight='bold', ha='center', va='center')
    img_ax.set_xticks([]); img_ax.set_yticks([]); [s.set_visible(False) for s in img_ax.spines.values()]
    sb = 20.0; x1 = w * E['px'] * 0.95; y1 = h * E['py'] * 0.95
    img_ax.plot([x1 - sb, x1], [y1, y1], color='white', lw=2)
    img_ax.text(x1 - sb / 2, y1 - h * E['py'] * 0.02, '%d µm' % sb, color='white', fontsize=6, ha='center', va='bottom')
    pc.title(img_ax, 'Field of view, %d fibres' % (E['roi_fib'].max() + 1))
    return axes[0], img_ax


def panel_switch(ax, res, S, kind):
    ax.axvspan(*MAIN['post'], color=BAND_C, lw=0, zorder=0); ax.axvline(0, color=INK2, lw=0.6); ax.axhline(0, color=INK2, lw=0.6)
    rs = have(res, kind, 'RB24')
    for r in rs: ax.plot(TG, r[kind]['course'], color=MOUSE_C['RB24'], lw=0.5, alpha=0.3)
    if rs: ax.plot(TG, np.nanmean([r[kind]['course'] for r in rs], 0), color=MOUSE_C['RB24'], lw=1.8, label='axons, RB24')
    for r in have(res, kind, 'RB22'): ax.plot(TG, r[kind]['course'], color=MOUSE_C['RB22'], lw=1.4, label='axons, RB22')
    allr = have(res, kind)
    ax.plot(TG, np.nanmean([r[kind]['np_course'] for r in allr], 0), color=INK, lw=0.9, ls=(0, (4, 2)), label='surroundings')
    sp = [r[kind]['spot_course'] for r in allr if 'spot_course' in r[kind]]
    if sp: ax.plot(TG, np.nanmean(sp, 0), color=INK2, lw=1.0, ls=(0, (1, 1.5)), label='control spots')
    ax.set_xlim(-4, 8); ax.set_xticks([-4, 0, 4, 8]); ax.set_xlabel('time from %s (s)' % ('start' if kind == 'start' else 'stop'))
    d = direction(S, kind)
    word = {'start': {'up': 'Rises at running start', 'down': 'Falls at running start', 'mixed': 'Running start: unclear'},
            'stop': {'down': 'Falls at running stop', 'up': 'Rises at running stop', 'mixed': 'Running stop: unclear'}}[kind][d]
    s = S.get((kind, 'RB24'))
    pc.title(ax, word, None if s is None else 'RB24 %+.1f %%, %d of %d rec.' % (s['mean'], s['up'] if kind == 'start' else s['n'] - s['up'], s['n']))


def panel_state(ax, res, S):
    for m in MICE[::-1]:
        for r in have(res, 'state', m):
            ax.plot([0, 1], [r['state']['quiet'], r['state']['active']], '-o', color=MOUSE_C[m], lw=0.8, ms=2.8, alpha=0.8 if m == 'RB24' else 1.0, mew=0)
    ax.axhline(0, color=INK2, lw=0.6)
    ax.set_xlim(-0.3, 1.3); ax.set_xticks([0, 1]); ax.set_xticklabels(['pad\nstill', 'pad\nmoving'])
    n = len(have(res, 'state')); up = sum(r['state']['value'] > 0 for r in have(res, 'state'))
    pc.title(ax, 'Higher as pad moves' if direction(S, 'state') == 'up' else 'Still vs moving', '%d of %d rec.' % (up, n))


def panel_sizes(ax, res, S):
    rng = np.random.default_rng(1); offset = {'RB24': -0.22, 'RB22': 0.08, 'RB23': 0.3}
    ax.axhline(0, color=INK2, lw=0.6)
    for i, (key, _) in enumerate(MEASURES):
        for m in MICE:
            rs = have(res, key, m)
            if not rs: continue
            x = i + offset[m]; v = [r[key]['value'] for r in rs]
            if len(rs) > 1: ax.plot(x + rng.uniform(-0.07, 0.07, len(v)), v, 'o', ms=2.6, color=MOUSE_C[m], alpha=0.45, mew=0)
            s = S[key, m]
            ax.plot([x + 0.12] * 2, [s['lo'], s['hi']], color=MOUSE_C[m], lw=1.2)
            ax.plot(x + 0.12, s['mean'], 'D', ms=3.8, color=MOUSE_C[m], mec='white', mew=0.5)
    ax.set_xticks(range(3)); ax.set_xticklabels([t for _, t in MEASURES]); ax.set_xlim(-0.5, 2.55)
    same = all(direction(S, k) == want for k, want in (('start', 'up'), ('stop', 'down'), ('state', 'up')))
    n_mice = sum(any(have(res, k, m) for k, _ in MEASURES) for m in MICE)
    pc.title(ax, ('Same in both mice' if n_mice == 2 else 'Same in every mouse') if same else 'Size of each change', 'diamonds: mouse mean, 95 % range')


def legend(fig, y, res):
    L = plt.Line2D
    mice = [m for m in MICE if any(have(res, k, m) for k, _ in MEASURES)]
    h = [L([], [], color=MOUSE_C[m], lw=1.8, label='%s axons' % m) for m in mice]
    h += [L([], [], color=INK, lw=0.9, ls=(0, (4, 2)), label='surrounding neuropil'), L([], [], color=INK2, lw=1.0, ls=(0, (1, 1.5)), label='control spots (not axons)')]
    fig.legend(handles=h, loc='center', bbox_to_anchor=(0.5, y), ncol=len(h), handlelength=1.8, columnspacing=1.6)


def variant_summary(res, i, key):
    rng = np.random.default_rng(11); out = {}
    for m in MICE:
        rs = [r for r in res if pc.mouse(r['name']) == m and 'value' in r['variants'][i][key]]
        if not rs: continue
        d = [r['variants'][i][key] for r in rs]; v = np.array([x['value'] for x in d])
        mean, lo, hi = (v[0], d[0]['lo'], d[0]['hi']) if len(d) == 1 else W.pooled(v, [x['draws'] for x in d], rng)
        out[m] = dict(mean=float(mean), lo=float(lo), hi=float(hi), n=len(d), events=int(sum(x['n'] for x in d)), values=v)
    return out


def supplement(res):
    """does the running result depend on how a start / stop is defined?"""
    pc.style()
    fig = plt.figure(figsize=(7.2, 3.5))
    gs = fig.add_gridspec(1, 2, left=0.31, right=0.985, top=0.83, bottom=0.125, wspace=0.3)
    rng = np.random.default_rng(2)
    for c, (key, word, sign) in enumerate((('start', 'start', 1), ('stop', 'stop', -1))):
        ax = fig.add_subplot(gs[c]); ax.axvline(0, color=INK2, lw=0.6); held = 0
        for i, (nm, _) in enumerate(VARIANTS):
            S = variant_summary(res, i, key)
            for m, off in (('RB24', -0.16), ('RB22', 0.2)):
                if m not in S: continue
                s = S[m]
                if s['n'] > 1: ax.plot(s['values'], i + off + rng.uniform(-0.08, 0.08, s['n']), 'o', ms=2.2, color=MOUSE_C[m], alpha=0.35, mew=0)
                ax.plot([s['lo'], s['hi']], [i + off] * 2, color=MOUSE_C[m], lw=1.2); ax.plot(s['mean'], i + off, 'D', ms=3.6, color=MOUSE_C[m], mec='white', mew=0.5)
            a = S.get('RB24')
            held += bool(a and sign * a['mean'] > 0 and (a['lo'] > 0 or a['hi'] < 0))
            ax.annotate('' if a is None else '%d rec., %d %ss' % (a['n'], a['events'], word), xy=(1, i - 0.16), xycoords=('axes fraction', 'data'), ha='right', va='center', fontsize=5.5, color=INK2)
        ax.set_ylim(len(VARIANTS) - 0.4, -0.6); ax.set_yticks(range(len(VARIANTS)))
        ax.set_yticklabels([nm for nm, _ in VARIANTS] if c == 0 else [])
        lo, hi = ax.get_xlim(); ax.set_xlim(lo, hi + 0.55 * (hi - lo))
        ax.set_xlabel('step at running %s (%% of brightness)' % word)
        pc.title(ax, '%s: clear in %d of %d rules' % ('Starts' if key == 'start' else 'Stops', held, len(VARIANTS)), 'RB24 blue, RB22 orange; diamonds with 95 % range')
    pc.save(fig, 'Figure1_supplement_running_rules')


def figure(res):
    S = summary(res)
    pc.style()
    fig = plt.figure(figsize=(7.2, 5.4))
    top = fig.add_gridspec(1, 2, left=0.085, right=0.985, top=0.935, bottom=0.515, width_ratios=[2.55, 1.0], wspace=0.13)
    ex = next(r for r in res if 'example' in r)
    ax_a, img_ax = panel_example(fig, top, ex['example'])
    bottom = fig.add_gridspec(1, 3, left=0.075, right=0.985, top=0.335, bottom=0.095, width_ratios=[2.1, 0.68, 1.14], wspace=0.42)
    pair = bottom[0].subgridspec(1, 2, wspace=0.12)
    axb = fig.add_subplot(pair[0]); axc = fig.add_subplot(pair[1], sharey=axb); axd = fig.add_subplot(bottom[1]); axe = fig.add_subplot(bottom[2])
    panel_switch(axb, res, S, 'start'); panel_switch(axc, res, S, 'stop')
    axb.set_ylabel('change in axon signal (%)', labelpad=1); plt.setp(axc.get_yticklabels(), visible=False)
    panel_state(axd, res, S); axd.set_ylabel('axon signal (%)', labelpad=0)
    panel_sizes(axe, res, S); axe.set_ylabel('change in axon signal (%)', labelpad=0)
    pc.title(ax_a, 'Without stimuli, the axon signal is high while the mouse is active  (%s)' % pc.label(ex['name']))
    legend(fig, 0.45, res)
    for ax, ch, dx in ((ax_a, 'a', 0.55), (axb, 'b', 0.42), (axc, 'c', 0.14), (axd, 'd', 0.36), (axe, 'e', 0.36)):
        pc.letter(fig, ax, ch, dx=dx, dy=0.05 if ch == 'a' else 0.2)
    pc.save(fig, 'Figure1_state')
    write_numbers(res, S); write_legend(res, S); supplement(res)
    for i, (nm, _) in enumerate(VARIANTS):
        for key in ('start', 'stop'):
            print('%-46s %-5s ' % (nm, key) + ' | '.join('%s %+.1f [%+.1f, %+.1f] n %d (%d)' % (m, s['mean'], s['lo'], s['hi'], s['n'], s['events']) for m, s in variant_summary(res, i, key).items()))
    for (key, m), s in S.items():
        print('%-6s %-5s %+.2f [%+.2f, %+.2f]  n %d, above zero %d  %s' % (key, m, s['mean'], s['lo'], s['hi'], s['n'], s['up'], p_text(s['p'])))


def main():
    if sys.argv[1:] == ['figure']:
        figure(pickle.load(open(SAVED, 'rb'))); return
    names = pc.recordings()
    print(len(names), 'recordings (pool = yes)')
    for n in names: pc.ensure_paw(n)
    with Pool(3) as p: res = p.map(analyse, names)
    pickle.dump(res, open(SAVED, 'wb'))
    bad = [r for r in res if 'error' in r]
    if bad: raise SystemExit('could not analyse: ' + '; '.join('%s (%s)' % (pc.label(r['name']), r['error']) for r in bad))
    figure(res)


if __name__ == '__main__':
    main()
