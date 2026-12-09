"""Do all axons follow running equally?  Fibre by fibre, RB24 and RB22  (axon analysis/state_by_field)

    miniforge3\\python.exe -B fibres.py            (needs within.py's behaviour and loaders)
RESPONSE of a fibre   r = (mean step at running starts - mean step at stops) / 2, steps as in within.py (% of brightness).  Positive = follows running.
STRENGTH of a fibre   g = slope of its trace on the mean of the OTHER fibres, using only time >= 10 s away from every switch used for r.  A fibre that simply
                      carries less of the shared signal (weaker, partly out of focus, more background) has a small g and, for that reason alone, a small r.
LEFT OVER             e = r - b g (b fitted per recording): following running more or less than its strength predicts.
Real differences must repeat in independent halves of the switches (odd / even) and, for "the same fibres", in another recording of the same field.

READING RULE (written before any fibre number was computed)
  Fibres differ              r in odd and in even switches correlates across fibres above 0 (p < 0.05, fibre labels shuffled within recordings).
  Only strength differs      they differ, r goes with g, and e does NOT repeat between halves.
  Some follow differently    e repeats between halves AND between recordings of the same field.
  Same fibres another day    r of matched fibres correlates between recordings above 0 (p < 0.05).
Recordings need >= 4 starts, >= 4 stops and >= 8 fibres (matched pairs: >= 6 shared fibres).  RB23 has too few switches.
Output  plots/state_by_field/fibres/  fibres.png  fibres.csv  results.txt.   Z: is only read.
"""
import os, sys, csv, pickle, itertools
import numpy as np
from scipy import ndimage as ndi
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sbf
import sets as SS
import match as mt
import running as RUN
import within as W

OUT = os.path.join(sbf.OUT, 'fibres'); os.makedirs(OUT, exist_ok=True)
SAVED = os.path.join(sbf.CACHE, 'fibres.pkl')
MIN_SW, MIN_FIB, MIN_SHARED = 4, 8, 6
N_PERM = 5000
A24, A22 = 'AnimalRB24_', 'AnimalRB22_'
SAME_FIELD = [[A24 + s for s in ('261105_1423', '261105_1520', '261105_1549', '261104_1540')], [A24 + s for s in ('261027_1456', '261027_1534')],
              [A22 + s for s in ('261023_1314', '261027_1138', '261028_1539')]]


# ------------------------------------------------------------------------------------------------ one recording
def events(R, B):
    return {k: W.switches(B, R['bad5'], R['t'][-1], k, B['run']) for k in ('start', 'stop')}


def regroup(R, groups):
    """the recording reduced to the ROIs of `groups` (a list of lists of suite2p ids), one fibre per group"""
    at = {int(r): i for i, r in enumerate(R['rois'])}
    idx = [at[i] for g in groups for i in g]; fib = np.array([k for k, g in enumerate(groups) for _ in g])
    dark = sbf.dark_level(R['name'])
    X = np.array([np.mean([sbf.trace(R['f'][at[i]], R['fn'][at[i]], R['fs'], dark) for i in g], 0) for g in groups])
    return dict(R, f=R['f'][idx], fn=R['fn'][idx], bright=R['bright'][idx], fib=fib, nf=len(groups), n_roi=len(idx), rois=R['rois'][idx], X=X)


def strength(R, ev):
    t = R['t']; free = np.ones(len(t), bool)
    for te in np.r_[ev['start'], ev['stop']]:
        free[np.searchsorted(t, te - 10.0):np.searchsorted(t, te + 10.0)] = False
    w5 = np.minimum((t // 300).astype(int), len(R['bad5']) - 1); free &= ~R['bad5'][w5]
    X = R['X'][:, free]; X = X - X.mean(1, keepdims=True); total = X.sum(0); n = len(X)
    g = np.zeros(n)
    for i in range(n):
        m = (total - X[i]) / (n - 1); g[i] = float(np.dot(X[i], m) / np.dot(m, m))
    return g


def leftover(r, g): return r - g * float(np.dot(r, g) / np.dot(g, g))


def responses(R, B):
    """-> dict of per-fibre numbers, or None when there are too few switches"""
    ev = events(R, B)
    if min(len(ev['start']), len(ev['stop'])) < MIN_SW: return None
    S = {k: W.steps(R, ev[k], W.POST) for k in ev}
    half = lambda a: np.nanmean(a, 0)
    r = (half(S['start']) - half(S['stop'])) / 2
    rA = (half(S['start'][0::2]) - half(S['stop'][0::2])) / 2; rB = (half(S['start'][1::2]) - half(S['stop'][1::2])) / 2
    g = strength(R, ev)
    return dict(r=r, rA=rA, rB=rB, g=g, e=leftover(r, g), eA=leftover(rA, g), eB=leftover(rB, g), n_start=len(ev['start']), n_stop=len(ev['stop']), steps=S, ev=ev)


def heterogeneity(S, rng):
    """p of a between-fibre spread of r this large if all fibres answered alike: fibre labels shuffled within every switch"""
    E = [np.nan_to_num(S['start']), -np.nan_to_num(S['stop'])]
    obs = np.var((E[0].mean(0) + E[1].mean(0)) / 2); n = 0
    for _ in range(2000):
        P = [rng.permuted(a, axis=1) for a in E]
        n += np.var((P[0].mean(0) + P[1].mean(0)) / 2) >= obs
    return (n + 1) / 2001.0


# ------------------------------------------------------------------------------------------------ over recordings
def z(a): return (a - a.mean()) / (a.std() + 1e-12)


def pooled_r(pairs, rng):
    """pairs = [(a, b)] per recording or recording pair: fibre values.  Correlation after standardising inside each; p by shuffling b inside each."""
    Z = [(z(a), z(b)) for a, b in pairs]; n = sum(len(a) for a, _ in Z)
    r = sum(float(np.dot(a, b)) for a, b in Z) / n
    null = np.array([sum(float(np.dot(a, rng.permutation(b))) for a, b in Z) / n for _ in range(N_PERM)])
    return dict(r=r, p=float((np.sum(np.abs(null) >= abs(r)) + 1) / (N_PERM + 1)), n=n, k=len(Z), each=[float(np.dot(a, b) / len(a)) for a, b in Z],
                x=np.concatenate([a for a, _ in Z]), y=np.concatenate([b for _, b in Z]))


def usable(name):
    t0 = float(np.atleast_1d(sbf.xs_vars(name, ['tca'])['tca'])[0])
    try: B = RUN.behaviour(name, t0)
    except (AssertionError, KeyError) as e: return None
    return None if RUN.excluded(name, B) else B


def collect(log):
    recs, cache = {}, {}
    for mouse in ('RB24', 'RB22'):
        for name in RUN.recordings(mouse):
            B = usable(name)
            if B is None: continue
            ev_ok = min(len(W.switches(B, np.zeros(1000, bool), B['tc'][-1], k, B['run'])) for k in ('start', 'stop')) >= MIN_SW
            if not ev_ok: continue
            R = W.load(name); cache[name] = (R, B)
            if R['nf'] < MIN_FIB: continue
            d = responses(R, B)
            if d is None: continue
            rng = np.random.default_rng(int(name[-4:]))
            d['p_het'] = heterogeneity(d['steps'], rng); d['mouse'] = mouse
            d['frac'] = np.array([np.mean([(R['f'][i].mean() - R['fn'][i].mean()) / (R['f'][i].mean() - sbf.dark_level(name)) for i in np.flatnonzero(R['fib'] == k)]) for k in range(R['nf'])])
            d['course'] = np.nanmean(W.around(R, d['ev']['start']), 0)
            recs[name] = d
            log('  %s %s  pool %-3s  %2d fibres  starts %2d stops %2d  mean r %+.1f  fibres with r > 0: %2d  spread beyond chance p %.3f  corr(r, strength) %+.2f' % (
                mouse, sbf.label(name), RUN.pool(name) or '-', R['nf'], d['n_start'], d['n_stop'], d['r'].mean(), int(np.sum(d['r'] > 0)), d['p_het'], np.corrcoef(d['r'], d['g'])[0, 1]))
    return recs, cache


def matched(cache, log):
    """every pair of same-field recordings: the shared fibres, each recording's numbers computed from those fibres"""
    out = []
    for k, group in enumerate(SAME_FIELD):
        have = [n for n in group if usable(n) is not None]
        for a, b in itertools.combinations(have, 2):
            key = 'fx_%d_%s_%s' % (k, a[-11:], b[-11:])
            SS.SETS[key] = dict(title=key, animal=RUN.mouse(a), ref=a, sessions=[a, b], extra=[])
            try: M = mt.match_set(key, verbose=False)
            except Exception as e: log('  %s / %s: matching failed (%s)' % (sbf.label(a), sbf.label(b), type(e).__name__)); continue
            ids = sorted({x['fibre'] for x in M['axons']})
            if len(ids) < MIN_SHARED: log('  %s %s / %s: only %d shared fibres' % (RUN.mouse(a), sbf.label(a), sbf.label(b), len(ids))); continue
            got = {}
            for n in (a, b):
                if n not in cache: cache[n] = (W.load(n), usable(n))
                R, B = cache[n]; present = set(int(i) for i in R['rois'])
                groups = [[x[n] for x in M['axons'] if x['fibre'] == f and x[n] in present] for f in ids]
                got[n] = (groups, R, B)
            keep = [i for i in range(len(ids)) if got[a][0][i] and got[b][0][i]]
            if len(keep) < MIN_SHARED: continue
            d = {}
            for n in (a, b):
                groups, R, B = got[n]; d[n] = responses(regroup(R, [groups[i] for i in keep]), B)
            if d[a] is None or d[b] is None: continue
            out.append(dict(a=a, b=b, mouse=RUN.mouse(a), same_day=a.split('_')[1] == b.split('_')[1], n=len(keep), da=d[a], db=d[b]))
            log('  %s %s / %s: %2d shared fibres   r correlates %+.2f   left over %+.2f   strength %+.2f' % (
                RUN.mouse(a), sbf.label(a), sbf.label(b), len(keep), *[np.corrcoef(d[a][q], d[b][q])[0, 1] for q in ('r', 'e', 'g')]))
    return out


def summarise(recs, pairs, log):
    rng = np.random.default_rng(12); S = {}
    sel = list(recs.values())
    S['halves'] = pooled_r([(d['rA'], d['rB']) for d in sel], rng)
    S['gain'] = pooled_r([(d['g'], d['r']) for d in sel], rng)
    S['left'] = pooled_r([(d['eA'], d['eB']) for d in sel], rng)
    S['frac'] = pooled_r([(d['frac'], d['r']) for d in sel], rng)
    log(''); log('WITHIN RECORDINGS (%d recordings, %d fibres)' % (len(sel), S['halves']['n']))
    for key, text in (('halves', 'response in odd against even switches'), ('gain', 'response against strength'), ('left', 'left over, odd against even'), ('frac', 'response against axon share of the ROI light')):
        s = S[key]; log('  %-46s r %+.2f  p %.4f  above 0 in %d of %d recordings' % (text, s['r'], s['p'], sum(v > 0 for v in s['each']), s['k']))
    log('  spread of responses beyond chance (p < 0.05) in %d of %d recordings' % (sum(d['p_het'] < 0.05 for d in sel), len(sel)))
    share = [np.mean(d['r'] > 0) for d in sel]
    both = np.concatenate([(d['rA'] <= 0) & (d['rB'] <= 0) for d in sel])
    log('  fibres with a positive response: median %.0f %% per recording;  fibres at or below 0 in BOTH halves: %d of %d' % (100 * np.median(share), int(both.sum()), len(both)))
    log(''); log('BETWEEN RECORDINGS OF THE SAME FIELD (%d pairs)' % len(pairs))
    if pairs:
        for key, q in (('cross', 'r'), ('cross_left', 'e'), ('cross_gain', 'g')):
            S[key] = pooled_r([(p['da'][q], p['db'][q]) for p in pairs], rng)
        for key, text in (('cross', 'response'), ('cross_left', 'left over'), ('cross_gain', 'strength')):
            s = S[key]; log('  %-12s r %+.2f  p %.4f  above 0 in %d of %d pairs  (%d fibre pairs)' % (text, s['r'], s['p'], sum(v > 0 for v in s['each']), s['k'], s['n']))
        for tag, pick in (('same day', [p for p in pairs if p['same_day']]), ('different days', [p for p in pairs if not p['same_day']])):
            if pick:
                s = pooled_r([(p['da']['r'], p['db']['r']) for p in pick], rng); t = pooled_r([(p['da']['e'], p['db']['e']) for p in pick], rng)
                log('     %-15s %d pairs: response r %+.2f (p %.3f), left over r %+.2f (p %.3f)' % (tag, len(pick), s['r'], s['p'], t['r'], t['p']))
    return S


# ------------------------------------------------------------------------------------------------ figure
INK, INK2, GRID_C = '#191919', '#666666', '#dddddd'
MC = {'RB24': '#2f6f9f', 'RB22': '#2a8a5f'}


def figure(recs, pairs, S, path):
    fig = plt.figure(figsize=(17, 10.6))
    gs = fig.add_gridspec(2, 3, width_ratios=[1.15, 1.0, 1.0], left=0.045, right=0.975, top=0.825, bottom=0.07, hspace=0.5, wspace=0.24)

    def head(ax, title, sub_):
        ax.set_title(title, fontsize=11, fontweight='bold', loc='left', pad=21)
        ax.annotate(sub_, xy=(0, 1), xycoords='axes fraction', xytext=(0, 6), textcoords='offset points', fontsize=8.5, color=INK2)

    # example: the recording with the most switches
    name = max(recs, key=lambda n: min(recs[n]['n_start'], recs[n]['n_stop']) * min(len(recs[n]['r']), 20)); d = recs[name]
    order = np.argsort(-d['r']); ax = fig.add_subplot(gs[:, 0]); M = d['course'][order]
    lim = float(np.nanpercentile(np.abs(M), 98))
    ax.imshow(M, aspect='auto', cmap='RdBu_r', vmin=-lim, vmax=lim, extent=(W.TGRID[0] - 0.25, W.TGRID[-1] + 0.25, len(order), 0), interpolation='nearest')
    ax.axvline(0, color=INK, lw=0.9); ax.set_xlim(-8, 16); ax.set_xlabel('seconds from running start', fontsize=9, color=INK2); ax.set_ylabel('fibres, strongest follower on top', fontsize=9, color=INK2)
    head(ax, '%d of %d fibres rise when it starts running' % (int(np.sum(d['r'] > 0)), len(d['r'])), '%s %s, the best-sampled recording (%d starts); red = up, blue = down, +-%.0f %%' % (d['mouse'], sbf.label(name), d['n_start'], lim))
    ax.tick_params(labelsize=8, colors=INK2)

    def scatter(ax, s, xlab, ylab, groups):
        k = 0
        for (a, _), col in zip(s_pairs[groups], colours[groups]):
            ax.plot(s['x'][k:k + len(a)], s['y'][k:k + len(a)], 'o', ms=3.6, color=col, alpha=0.6, mew=0); k += len(a)
        lim = 3.4; ax.plot([-lim, lim], [-lim * s['r'], lim * s['r']], color=INK, lw=1.6); ax.axhline(0, color=GRID_C, lw=0.8); ax.axvline(0, color=GRID_C, lw=0.8)
        ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_xlabel(xlab, fontsize=8.5, color=INK2); ax.set_ylabel(ylab, fontsize=8.5, color=INK2)
        ax.tick_params(labelsize=8, colors=INK2); [ax.spines[q].set_visible(False) for q in ('top', 'right')]

    vals = list(recs.values())
    s_pairs = {'rec': [(v['r'], v['r']) for v in vals], 'pair': [(p['da']['r'], p['db']['r']) for p in pairs]}
    colours = {'rec': [MC[v['mouse']] for v in vals], 'pair': [MC[p['mouse']] for p in pairs]}
    sig = lambda s: s['p'] < 0.05 and s['r'] > 0
    sub = lambda s, unit: 'r = %+.2f, p = %.3f   ·   above 0 in %d of %d %s' % (s['r'], s['p'], sum(v > 0 for v in s['each']), s['k'], unit)
    ax = fig.add_subplot(gs[0, 1]); scatter(ax, S['halves'], 'response, odd switches', 'response, even switches', 'rec')
    head(ax, 'Fibres really differ' if sig(S['halves']) else 'No repeatable difference between fibres', sub(S['halves'], 'recordings'))
    ax = fig.add_subplot(gs[0, 2]); scatter(ax, S['gain'], 'strength (share of the common signal)', 'response to running', 'rec')
    head(ax, 'Stronger fibres respond more' if sig(S['gain']) else 'Strength does not explain it', sub(S['gain'], 'recordings'))
    ax = fig.add_subplot(gs[1, 1]); scatter(ax, S['left'], 'left over, odd switches', 'left over, even switches', 'rec')
    head(ax, 'Beyond strength, something repeats' if sig(S['left']) else 'Beyond strength, nothing repeats', sub(S['left'], 'recordings'))
    if 'cross' in S:
        ax = fig.add_subplot(gs[1, 2]); scatter(ax, S['cross'], 'response, one recording', 'response, another of the same field', 'pair')
        head(ax, 'Same fibres follow most again' if sig(S['cross']) else 'Not clearly the same fibres next time', sub(S['cross'], 'pairs') + '   (left over %+.2f)' % S['cross_left']['r'])
    fig.suptitle('Do all axons follow running equally?', fontsize=14, fontweight='bold', color=INK, x=0.012, ha='left', y=0.965)
    fig.text(0.012, 0.912, 'One dot per fibre, values standardised inside each recording (blue = RB24, green = RB22).  "Strength" is measured away from every start and stop; "left over" is the response that strength does not predict.\n'
             'Repeating is not proof of biology, because movement of the brain repeats too: the fibres that go down cannot be told apart from that (fibre_checks.png).', fontsize=9.5, color=INK2, va='top')
    fig.savefig(path, dpi=110); plt.close(fig); print('written', path)


def main():
    lines = []

    def log(s): print(s, flush=True); lines.append(s)

    log('RECORDINGS')
    recs, cache = collect(log)
    log(''); log('MATCHED PAIRS')
    pairs = matched(cache, log)
    S = summarise(recs, pairs, log)
    with open(os.path.join(OUT, 'fibres.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['mouse', 'recording', 'fibre', 'response', 'response_odd', 'response_even', 'strength', 'left_over', 'axon_share'])
        for n, d in recs.items():
            for i in range(len(d['r'])): w.writerow([d['mouse'], sbf.label(n), i + 1] + ['%.3f' % d[k][i] for k in ('r', 'rA', 'rB', 'g', 'e', 'frac')])
    open(os.path.join(OUT, 'results.txt'), 'w').write('\n'.join(lines) + '\n')
    pickle.dump((recs, pairs, S), open(SAVED, 'wb'))
    figure(recs, pairs, S, os.path.join(OUT, 'fibres.png'))


if __name__ == '__main__':
    if sys.argv[1:] == ['figure']: figure(*pickle.load(open(SAVED, 'rb')), os.path.join(OUT, 'fibres.png'))
    else: main()
