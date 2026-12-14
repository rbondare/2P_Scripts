"""Figure 6: what explains the axon signal - the stimulus, or the behaviour?  One encoding model per recording, scored separately for every epoch.

    miniforge3\\python.exe -B fig6_model.py              compute every pooled recording, then figure, numbers, legend
    miniforge3\\python.exe -B fig6_model.py figure       redraw from the saved results
    miniforge3\\python.exe -B fig6_model.py check        synthetic signals with a known answer, on the design of one recording
    miniforge3\\python.exe -B fig6_model.py power        a known stimulus response put into the real signals: is it found?  (where 'no stimulus part' can be believed)
    miniforge3\\python.exe -B fig6_model.py try NAME..   analyse the named recordings only, print the table, save nothing

SIGNAL    population = mean of the fibres (bundle fib_det: +-150 s median removed, smoothed 0.5 s, % of brightness), and every fibre on its own; also the surroundings
          (np_det) and the hand-picked control spots (spot_det) as controls that are not axons.
PREDICTORS (groups; one column block each)
          stimulus   an onset kernel per stimulus type with >= 3 trials in every training set: boxcar bins -1..10 s (full-field flash: 2 s bins to 32 s)
          pupil      size and rate of change, boxcar lags -1..+4 s       whisking, face (whisker-pad motion), running: the same lags
          saccades   event kernel -1..+4 s                              licks: lick rate lags + pump kernel (task recordings only)
          Every analog predictor goes through fig2_behaviour.prepare (slow drift removed +-150 s, smoothed 0.5 s), as the signal.
TIME      the recording's good time (bundle 'good') without the first 60 s (start-up transient, as the event analyses of Figure 2); a recording needs 8 min of it.
EPOCHS    spont = stimulus-free time (bundle 'spont');  one per stimulus type = 0..8 s after each onset (full-field flash 0..32 s);  all = everything usable.
SCORE     encoding.py: held-out R2, chunk-round-robin folds, 10 s purge.  Subsets per recording: each group alone, stimulus + one behaviour, full minus one group,
          full.  Chance = the signal shifted >= 120 s against the design (N_NULL times), same folds, same penalty search.
"""
import os, sys, pickle, time, warnings
import numpy as np
import paper_common as pc
import bundle as bd
import fig2_behaviour as f2
import fig4_stimuli as f4
import encoding as en

DT = bd.DT
LAGS = np.arange(-1.0, 4.01, 0.5)
SACC_EDGES = [-1, -0.5, 0, 0.5, 1, 1.5, 2, 3, 4]
PUMP_EDGES = [-1, 0, 0.5, 1, 1.5, 2, 3, 4, 6]
KERNEL = [-1, 0, 0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 7, 8, 10]
KERNEL_FFF = [-1, 0] + list(range(2, 33, 2))
STIM_TYPES = ['flash', 'fff', 'loom_expand', 'loom_recede', 'bar', 'square']
EPOCH_LEN_S = {'flash': 8.0, 'fff': 32.0, 'loom_expand': 8.0, 'loom_recede': 8.0, 'bar': 8.0, 'square': 8.0}
MIN_TRIALS, MIN_EPOCH_S, N_NULL, MIN_SHIFT_S, MIN_USABLE_MIN, FIRST_S = 3, 60.0, 100, 120.0, 8.0, 60.0
BEHAVIOUR = ['pupil', 'whisking', 'face', 'running', 'saccades', 'licks']
GROUPS = ['stimulus'] + BEHAVIOUR
SAVED = os.path.join(pc.CACHE, 'fig6_results.pkl')


# ------------------------------------------------------------------------------------------------ design
def stim_onsets(D):
    out = {}
    for key in STIM_TYPES:
        idx = f4.onsets(D, key); idx = idx[(idx >= 0) & (idx < len(D['t']))]
        if len(idx) >= MIN_TRIALS: out[key] = idx
    return out


def design(D, drop=()):
    """-> raw design (N x P; analog columns not yet standardised), groups {name: columns}, analog column mask, stimulus onsets {type: grid index}.
    drop = stimulus types left out of the model"""
    N = len(D['t']); blocks = []; cols = {}; analog = []; onsets = {k: v for k, v in stim_onsets(D).items() if k not in drop}

    def add(group, M, is_analog):
        a = sum(b.shape[1] for b in blocks); blocks.append(M); cols.setdefault(group, []).extend(range(a, a + M.shape[1])); analog.extend([is_analog] * M.shape[1])

    for key, idx in onsets.items(): add('stimulus', en.event_cols(idx, N, KERNEL_FFF if key == 'fff' else KERNEL), False)
    if D.get('pupil') is not None:
        size = f2.prepare(np.asarray(D['pupil'], float)); rate = np.gradient(size) / DT
        add('pupil', np.hstack([en.lag_cols(size, LAGS), en.lag_cols(rate, LAGS)]), True)
    if D.get('whisk') is not None: add('whisking', en.lag_cols(f2.prepare(np.asarray(D['whisk'], float)), LAGS), True)
    if D.get('pad') is not None: add('face', en.lag_cols(f2.prepare(np.asarray(D['pad'], float)), LAGS), True)
    if D.get('run') is not None and not D.get('run_why_not'): add('running', en.lag_cols(f2.prepare(np.asarray(D['run'], float), 'mean'), LAGS), True)
    sac = np.asarray(D.get('saccade', []), float); sac = sac[np.isfinite(sac)]
    if len(sac) >= 10: add('saccades', en.event_cols(np.floor(sac / DT).astype(int), N, SACC_EDGES), False)
    T = D.get('task')
    if T is not None:
        lk = np.asarray(T['lick'], float); lk = lk[np.isfinite(lk) & (lk >= 0) & (lk < N * DT)]
        if len(lk) >= 20:
            rate = np.bincount(np.floor(lk / DT).astype(int), minlength=N)[:N] / DT
            add('licks', en.lag_cols(f2.prepare(rate.astype(float), 'mean'), LAGS), True)
            rt = np.asarray(T['rew_t'], float); kind = np.asarray(T['rew_kind'], float)
            rt = rt[np.isfinite(rt) & (kind > 0)] if len(kind) == len(rt) else rt[np.isfinite(rt)]
            rt = rt[(rt >= 0) & (rt < N * DT)]
            if len(rt) >= 3: add('licks', en.event_cols(np.floor(rt / DT).astype(int), N, PUMP_EDGES), False)
    X = np.hstack(blocks) if blocks else np.zeros((N, 0))
    return X, cols, np.array(analog, bool), onsets


def population(D):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning); return np.nanmean(D['fib_det'], 0)


def usable_and_scaled(D, X, analog, pop):
    """rows with the signal, the recording's good time (not the first FIRST_S: the start-up transient, as in the event analyses of Figure 2) and every column finite;
    analog columns standardised over them (numerical stability only)"""
    use = np.asarray(D['good'], bool) & np.isfinite(pop) & np.isfinite(X).all(1) & (np.asarray(D['t']) >= FIRST_S)
    X = X.copy(); X[:, analog] = en.standardise(X[:, analog], use)
    return use, np.nan_to_num(X)


def epochs_for(D, use, onsets):
    N = len(D['t']); ep = {'all': use.copy(), 'spont': use & np.asarray(D['spont'], bool)}
    for key, idx in onsets.items():
        m = np.zeros(N, bool)
        for o in idx: m[o:o + int(round(EPOCH_LEN_S[key] / DT))] = True
        ep[key] = use & m
    return {k: v for k, v in ep.items() if v.sum() * DT >= MIN_EPOCH_S or k == 'all'}


def subsets_for(cols):
    """column sets to fit: each group alone, stimulus + one behaviour, the full model minus one group, the full model"""
    have = [g for g in GROUPS if g in cols]; S = {}
    allc = sorted(c for g in have for c in cols[g])
    for g in have: S['alone:' + g] = cols[g]
    if 'stimulus' in cols:
        for b in have:
            if b != 'stimulus': S['stim+' + b] = cols['stimulus'] + cols[b]
    if len(have) > 1:
        for g in have: S['full-' + g] = sorted(set(allc) - set(cols[g]))
    S['full'] = allc
    return S


def train_trials_ok(folds, onsets):
    """stimulus types that keep >= MIN_TRIALS onsets in the training set of every outer fold"""
    bad = []
    for key, idx in onsets.items():
        a = idx // folds.A
        for o in folds.outer:
            tr = np.zeros(folds.na, bool); tr[o['train']] = True
            if tr[a].sum() < MIN_TRIALS: bad.append(key); break
    return bad


def analyse(name, n_null=N_NULL, verbose=False):
    t0 = time.time(); D = bd.load(name); pop = population(D); N = len(D['t'])
    X, cols, analog, onsets = design(D); use, Xs = usable_and_scaled(D, X, analog, pop)
    if use.sum() * DT < MIN_USABLE_MIN * 60: return dict(name=name, mouse=D['mouse'], skipped='%.1f min usable, needs %g' % (use.sum() * DT / 60, MIN_USABLE_MIN))
    try: folds = en.Folds(use)
    except ValueError as e: return dict(name=name, mouse=D['mouse'], skipped=str(e))
    drop = train_trials_ok(folds, onsets)
    if drop:
        X, cols, analog, onsets = design(D, drop); use, Xs = usable_and_scaled(D, X, analog, pop); folds = en.Folds(use)
    if not cols: return dict(name=name, mouse=D['mouse'], skipped='no predictors')
    eng = en.Engine(Xs, use, folds); ep = epochs_for(D, use, onsets); sub = subsets_for(cols)
    rows = np.flatnonzero(use); rng = np.random.default_rng(int(name[-4:]) * 7919 + int(name[-11:-5]))
    series = [('pop', pop)] + [('fib%d' % k, f) for k, f in enumerate(D['fib_det'])]
    series += [(lab, D[k]) for lab, k in (('surroundings', 'np_det'), ('control spots', 'spot_det')) if D.get(k) is not None]
    Ycols, labels = [], []
    for lab, s in series:
        s = np.asarray(s, float)
        if lab != 'pop' and (~np.isfinite(s[rows])).mean() > 0.01: continue
        v = np.zeros(N); v[rows] = np.nan_to_num(s[rows]); Ycols.append(v); labels.append(lab)
    lo = int(MIN_SHIFT_S / DT); nreal = len(labels)
    shifts = rng.integers(lo, len(rows) - lo, n_null) if len(rows) > 2 * lo + 10 else []
    for s in shifts:
        v = np.zeros(N); v[rows] = np.roll(Ycols[0][rows], int(s)); Ycols.append(v)
    got = eng.run(np.stack(Ycols, 1), sub, ep, keep_pred=('full', 'full-stimulus', 'alone:stimulus'), parts_for=0)
    out = dict(name=name, mouse=D['mouse'], groups=[g for g in GROUPS if g in cols], types=list(onsets), dropped=drop, epochs=list(ep),
               epoch_s={k: float(v.sum() * DT) for k, v in ep.items()}, n_trials={k: len(v) for k, v in onsets.items()}, series=labels, subsets=list(sub),
               n_cols={g: len(c) for g, c in cols.items()}, seconds=float(use.sum() * DT), n_null=len(shifts), n_outer=folds.n_outer)
    out['r2'] = {k: v['r2'][:, :nreal] for k, v in got.items()}                      # epochs x real series
    out['null'] = {k: v['r2'][:, nreal:] for k, v in got.items()}                    # epochs x shifts
    out['ci'] = {k: np.array([en.boot_r2(v['part'], i) for i in range(len(ep))]) for k, v in got.items()}
    out['alpha'] = {k: float(np.exp(np.log(v['alpha'][:, 0]).mean())) for k, v in got.items()}
    out['example'] = dict(t=D['t'].astype(np.float32), y=Ycols[0].astype(np.float32), use=use,
                          **{k: got[k]['pred'].astype(np.float32) for k in ('full', 'alone:stimulus', 'full-stimulus') if k in got})
    out['epoch_masks'] = {k: np.asarray(v, bool) for k, v in ep.items()}; out['stim_idx'] = onsets
    if verbose: print('  %s: %d rows, %d columns, %d series, %.0f s' % (name, use.sum(), Xs.shape[1], len(Ycols), time.time() - t0), flush=True)
    return out


# ------------------------------------------------------------------------------------------------ derived measures
def measures(r, series=0):
    """-> {'obs': {measure: epochs x 1}, 'null': {measure: epochs x shifts}}.  measures: alone:G, add:B (stimulus + B minus stimulus alone), unique:G (full minus
    full without G), full, stim_only, beh_only.  Every difference is taken within the same shift, so the null of a gain is the null of a difference."""
    g = r['groups']; B = [x for x in g if x != 'stimulus']; out = {}
    for which in ('obs', 'null'):
        get = (lambda s: r['r2'][s][:, series:series + 1]) if which == 'obs' else (lambda s: r['null'][s]); d = {}
        for x in g: d['alone:' + x] = get('alone:' + x)
        if 'stimulus' in g:
            for b in B: d['add:' + b] = get('stim+' + b) - get('alone:stimulus')
        if len(g) > 1:
            for x in g: d['unique:' + x] = get('full') - get('full-' + x)
        d['full'] = get('full')
        if 'stimulus' in g: d['stim_only'] = get('alone:stimulus')
        if 'stimulus' in g and len(g) > 1: d['beh_only'] = get('full-stimulus')
        out[which] = d
    return out


# ------------------------------------------------------------------------------------------------ synthetic check
def check(name='AnimalRB24_261023_1538'):
    """y = known stimulus response and / or known pupil response + noise, on a real design.  Prints the engine's R2 next to what a perfect model of the true part
    would get (oracle), per epoch.  Things to see: noise only -> 0 everywhere; stimulus only -> stimulus alone close to the oracle, pupil and whisking UNIQUE 0
    (although their 'alone' may be > 0 where the stimulus drives pupil / whisking in the real design); stimulus-only R2 in spont = 0."""
    D = bd.load(name); pop = population(D); N = len(D['t'])
    X, cols, analog, onsets = design(D); use, Xs = usable_and_scaled(D, X, analog, pop)
    folds = en.Folds(use); eng = en.Engine(Xs, use, folds); ep = epochs_for(D, use, onsets); sub = subsets_for(cols)
    rng = np.random.default_rng(1); rows = np.flatnonzero(use)
    print('%s: %d usable rows (%.0f min), %d outer folds, groups %s' % (name, len(rows), len(rows) * DT / 60, folds.n_outer, {g: len(c) for g, c in cols.items()}))
    print('epochs (s):', {k: round(v.sum() * DT) for k, v in ep.items()}, ' trials:', {k: len(v) for k, v in onsets.items()})
    mid = np.array([(a + b) / 2 for a, b in zip(KERNEL[:-1], KERNEL[1:])]); wk = 4.0 * np.exp(-(mid - 1.5) ** 2 / (2 * 1.0 ** 2))
    sig_s = np.zeros(N)
    for key, idx in onsets.items():
        if key != 'fff': sig_s += en.event_cols(idx, N, KERNEL) @ wk
    lag_mid = (LAGS[:-1] + LAGS[1:]) / 2; sig_p = Xs[:, cols['pupil'][:len(lag_mid)]] @ (1.5 * np.exp(-(lag_mid - 0.8) ** 2 / (2 * 0.8 ** 2)))
    show = [k for k in ('alone:stimulus', 'alone:pupil', 'alone:whisking', 'full-stimulus', 'full-pupil', 'full-whisking', 'full') if k in sub]
    for label, (a, b) in {'noise only': (0, 0), 'stimulus only': (1, 0), 'pupil only': (0, 1), 'stimulus + pupil': (1, 1)}.items():
        sig = a * sig_s + b * sig_p; noise = rng.normal(0, 1.0, N); y = np.where(use, sig + noise, 0.0)
        got = eng.run(y[:, None], sub, ep)
        print('\n== %s ==   (signal SD %.2f, noise SD 1)' % (label, sig[use].std()))
        print('%-24s' % 'epoch (oracle R2)' + ''.join('%15s' % k for k in show))
        for i, (k, m) in enumerate(ep.items()):
            orc = 1 - (noise[m] ** 2).sum() / (y[m] ** 2).sum()
            print('%-24s' % ('%s (%.2f)' % (k, orc)) + ''.join('%15.3f' % got[s]['r2'][i, 0] for s in show))


# ------------------------------------------------------------------------------------------------ over recordings
from paper_common import plt, INK, INK2, MOUSE_C, MICE
EXAMPLE = 'AnimalRB24_261021_1630'          # flashes, looms, bars and full-field flashes in one recording; the stretch with most loom trials is drawn
SHOW = [('spont', 'Spontaneous'), ('flash', 'Flash'), ('loom_expand', 'Expanding\nloom'), ('loom_recede', 'Receding\nloom'), ('bar', 'Moving\nbar'), ('square', 'Square')]
VISUAL = ['flash', 'loom_expand', 'loom_recede', 'bar']
LABEL = {'stimulus': 'stimulus', 'pupil': 'pupil', 'whisking': 'whisking', 'face': 'face motion', 'running': 'running', 'saccades': 'saccades', 'licks': 'licks / reward'}
GROUP_C = {'stimulus': '#6a3d9a', 'pupil': '#a6761d', 'whisking': '#e7298a', 'face': '#7570b3', 'running': '#2b2b2b', 'saccades': '#a9a9a9', 'licks': '#cab2d6'}
STIM_C = {'flash': '#d4a017', 'fff': '#c9b37e', 'loom_expand': '#b5382d', 'loom_recede': '#e08a7d', 'bar': '#555555', 'square': '#9a9a9a'}
TOGETHER = [('stim_only', 'stimulus\nonly', GROUP_C['stimulus']), ('beh_only', 'behaviour\nonly', '#8f8f8f'), ('full', 'every-\nthing', INK)]
CI_OF = {'stim_only': 'alone:stimulus', 'beh_only': 'full-stimulus', 'full': 'full'}        # measures that are a plain held-out R2 (they have a bootstrap interval)
LEFT, WIDTH, GAP = 0.08, 0.134, 0.021
DASH = (0, (2, 1))


def prepared(res):
    for r in res:
        if 'skipped' not in r and 'm' not in r: r['m'] = measures(r)
    return [r for r in res if 'skipped' not in r]


def collect(res, epoch, key):
    """[(mouse, value, null over the shifts)] of every recording that has this epoch and measure"""
    out = []
    for r in res:
        if 'skipped' in r or epoch not in r['epochs'] or key not in r['m']['obs']: continue
        i = r['epochs'].index(epoch); v = r['m']['obs'][key][i, 0]
        if np.isfinite(v): out.append((r['mouse'], float(v), r['m']['null'][key][i]))
    return out


def cell(res, epoch, key):
    """-> (by_mouse dict, chance level of the RB24 mean (95th percentile over the shifts), the items)"""
    items = collect(res, epoch, key); S = pc.by_mouse([(m, v) for m, v, _ in items])
    nulls = [n for m, _, n in items if m == 'RB24' and len(n) and np.isfinite(n).all()]
    chance = float(np.percentile(np.mean([n[:min(len(x) for x in nulls)] for n in nulls], 0), 95)) if nulls else np.nan
    return S, chance, items


def rb(res, epoch, key):
    S = cell(res, epoch, key)[0]; return S['RB24']['mean'] if 'RB24' in S else np.nan


def nm(values):
    v = [x for x in values if np.isfinite(x)]; return float(np.mean(v)) if v else np.nan


def vis(res, key): return nm([rb(res, e, key) for e in VISUAL])


def col_axes(fig, c, y0, y1, **kw): return fig.add_axes([LEFT + c * (WIDTH + GAP), y0, WIDTH, y1 - y0], **kw)


def answers(res):
    """one sentence per row of the figure, from the RB24 means"""
    beh = [g for g in BEHAVIOUR if np.isfinite(rb(res, 'spont', 'alone:' + g))]
    best = lambda pref: max(beh, key=lambda g: nm([rb(res, 'spont', pref + g), vis(res, pref + g)]) if np.isfinite(nm([rb(res, 'spont', pref + g), vis(res, pref + g)])) else -9)
    b1, b2, b3 = best('alone:'), best('add:'), best('unique:')
    f = lambda v: '%.2f' % v if np.isfinite(v) else 'n/a'
    s = lambda v: '%+.2f' % v if np.isfinite(v) else 'n/a'
    return [
        'Alone, %s explains most (R² %s in spontaneous time, %s in visual-stimulus epochs); the stimulus alone %s there' % (LABEL[b1], f(rb(res, 'spont', 'alone:' + b1)), f(vis(res, 'alone:' + b1)), f(vis(res, 'alone:stimulus'))),
        'Adding %s to the stimulus-only model adds most: %s in visual-stimulus epochs (stimulus alone %s)' % (LABEL[b2], s(vis(res, 'add:' + b2)), f(vis(res, 'alone:stimulus'))),
        'Taking %s out of the full model costs most (R² %s lost in visual-stimulus epochs); taking the stimulus out costs %s' % (LABEL[b3], f(vis(res, 'unique:' + b3)), f(vis(res, 'unique:stimulus'))),
        'In visual-stimulus epochs the stimulus alone gets R² %s, behaviour alone %s, everything %s' % (f(vis(res, 'stim_only')), f(vis(res, 'beh_only')), f(vis(res, 'full')))]


def draw_row(fig, res, y0, y1, kinds, ylim, ylabel):
    """one row: a cell per epoch; kinds = [(measure, label, colour)].  Bars = RB24 mean of recordings with its 95 % interval, dots = every recording (colour = mouse),
    grey dashes = chance level of that mean (95th percentile of the shifted-signal null)"""
    rng = np.random.default_rng(4); axes = []
    for c, (ep, word) in enumerate(SHOW):
        ax = col_axes(fig, c, y0, y1, sharey=axes[0] if axes else None); axes.append(ax); ax.axhline(0, color=INK2, lw=0.5, zorder=0)
        for i, (k, lab, col) in enumerate(kinds):
            S, chance, items = cell(res, ep, k)
            if 'RB24' in S:
                ax.bar(i, S['RB24']['mean'], width=0.72, color=col, lw=0, zorder=1, alpha=0.9)
                if np.isfinite(S['RB24']['lo']): ax.plot([i, i], [S['RB24']['lo'], S['RB24']['hi']], color=INK, lw=0.8, zorder=4)
            for m, v, _ in items: ax.plot(i + rng.uniform(-0.2, 0.2), v, 'o', ms=2.3, color=MOUSE_C[m], mec='white', mew=0.3, zorder=3, alpha=0.9)
            if np.isfinite(chance): ax.plot([i - 0.42, i + 0.42], [chance, chance], color='#6f6f6f', lw=0.9, ls=DASH, zorder=5)
        ax.set_xlim(-0.7, len(kinds) - 0.3); ax.set_ylim(*ylim); ax.set_title(word, fontsize=6.8, fontweight='bold', pad=2)
        ax.set_xticks([])                                  # the bars are told apart by colour (legend)
        if c == 0: ax.set_ylabel(ylabel, labelpad=1)
        else: plt.setp(ax.get_yticklabels(), visible=False)
        ax.tick_params(axis='y', labelsize=5.8); ax.tick_params(axis='x', length=0)
    return axes


def ylim_of(res, kinds):
    v = [x for ep, _ in SHOW for k, _, _ in kinds for _, x, _ in collect(res, ep, k)] + [cell(res, ep, k)[1] for ep, _ in SHOW for k, _, _ in kinds]
    v = [x for x in v if np.isfinite(x)]; lo, hi = min(v + [0.0]), max(v + [0.05]); pad = 0.06 * (hi - lo)
    return (lo - pad if lo < -0.005 else 0.0 - 0.01, hi + pad)


def example_window(r, length_s=300.0):
    """the stretch with the most different stimulus types, then the most onsets (squares left out), starting 20 s before an onset: -> (first bin, last bin)"""
    t = r['example']['t']; on = {k: t[idx] for k, idx in r['stim_idx'].items() if k != 'square'}
    n = len(t); w = int(length_s / DT)
    if not on: return 0, min(w, n)
    starts = np.sort(np.concatenate(list(on.values()))) - 20.0; starts = starts[starts >= FIRST_S] if (starts >= FIRST_S).any() else starts
    weight = lambda k: 3000 if k.startswith('loom') else 1000                      # looms first: the stimulus of most interest, and rarest
    score = lambda s: sum(weight(k) * ((o >= s) & (o < s + length_s)).any() + (100 if k.startswith('loom') else 1) * ((o >= s) & (o < s + length_s)).sum() for k, o in on.items())
    a = int(max(max(starts, key=score), 0) / DT)
    return a, min(a + w, n)


def example_panel(fig, res, top, bottom, H):
    r = next((x for x in res if x['name'] == EXAMPLE), None) or max(res, key=lambda x: len(x['epochs']))
    ex = r['example']; a, b = example_window(r); t = ex['t'][a:b]; y = np.where(ex['use'], ex['y'], np.nan)[a:b]
    rows = [('alone:stimulus', 'stimulus only', GROUP_C['stimulus']), ('full-stimulus', 'behaviour only', '#555555'), ('full', 'everything', '#c0392b')]
    h = (bottom - top - 0.12 * (len(rows) - 1)) / len(rows); axes = []
    for j, (k, lab, col) in enumerate(rows):
        y0 = 1 - (top + (j + 1) * h + j * 0.12) / H; ax = fig.add_axes([LEFT, y0, 0.905, h / H], sharex=axes[0] if axes else None, sharey=axes[0] if axes else None); axes.append(ax)
        for key, idx in r['stim_idx'].items():
            for o in idx:
                if t[0] <= ex['t'][o] <= t[-1]: ax.axvspan(ex['t'][o], ex['t'][o] + EPOCH_LEN_S[key], color=STIM_C[key], alpha=0.16, lw=0, zorder=0)
        ax.plot(t, y, color='#7a7a7a', lw=0.7, zorder=2); ax.plot(t, ex[k][a:b], color=col, lw=1.1, zorder=3)
        i = r['epochs'].index('all'); ax.annotate('%s  R² %.2f' % (lab, r['r2'][k][i, 0]), xy=(0.005, 0.97), xycoords='axes fraction', va='top', fontsize=6.6, fontweight='bold', color=col)
        ax.set_ylabel('axons (%)', labelpad=1); ax.axhline(0, color=INK2, lw=0.4, zorder=1)
        if j < len(rows) - 1: plt.setp(ax.get_xticklabels(), visible=False); ax.spines['bottom'].set_visible(False); ax.tick_params(axis='x', length=0)
        else: ax.set_xlabel('time in the recording (s)', labelpad=1)
    axes[0].set_xlim(t[0], t[-1])
    h_ = [plt.Rectangle((0, 0), 1, 1, color=STIM_C[k], alpha=0.35, label=k.replace('_', ' ')) for k in r['stim_idx']] + [plt.Line2D([], [], color='#7a7a7a', lw=0.8, label='data (held out)')]
    axes[0].legend(handles=h_, loc='lower right', bbox_to_anchor=(1.0, 1.0), ncol=len(h_), fontsize=5.8, handlelength=1.2, columnspacing=1.0, borderaxespad=0.2)
    return r


def figure(res):
    res = prepared(res); pc.style(); H = 12.9
    fig = plt.figure(figsize=(7.2, H)); rows = lambda top, bottom: (1 - bottom / H, 1 - top / H)
    ans = answers(res)
    fig.text(0.012, 1 - 0.25 / H, 'a', fontsize=10, fontweight='bold', va='baseline')
    ex = example_panel(fig, res, 0.62, 3.55, H)
    fig.text(LEFT, 1 - 0.27 / H, 'One recording (%s): the signal and what each model predicts for time it was not fitted on' % pc.label(ex['name']), fontsize=7.5, fontweight='bold')
    specs = [('b', [(('alone:' + g), LABEL[g], GROUP_C[g]) for g in ['stimulus'] + BEHAVIOUR], 'R² alone'),
             ('c', [(('add:' + g), LABEL[g], GROUP_C[g]) for g in BEHAVIOUR], 'R² gained'),
             ('d', [(('unique:' + g), LABEL[g], GROUP_C[g]) for g in ['stimulus'] + BEHAVIOUR], 'R² lost'),
             ('e', TOGETHER, 'R²')]
    top = 4.45
    for (ch, kinds, ylabel), sentence in zip(specs, ans):
        fig.text(0.012, 1 - (top - 0.5) / H, ch, fontsize=10, fontweight='bold', va='baseline')
        fig.text(LEFT, 1 - (top - 0.5) / H, sentence, fontsize=7.2, fontweight='bold')
        y0, y1 = rows(top, top + 1.25); axs = draw_row(fig, res, y0, y1, kinds, ylim_of(res, kinds), ylabel)
        if ch == 'e':
            for c, (ep, _) in enumerate(SHOW):
                n = {m: len([1 for q in collect(res, ep, 'full') if q[0] == m]) for m in MICE}
                axs[c].annotate('RB24 %d, RB22 %d, RB23 %d rec.' % (n['RB24'], n['RB22'], n['RB23']), xy=(0.5, 0), xycoords='axes fraction', xytext=(0, -7), textcoords='offset points', ha='center', va='top', fontsize=5.4, color=INK2)
        top += 1.55 + 0.45
    handles = [plt.Rectangle((0, 0), 1, 1, color=GROUP_C[g], label=LABEL[g]) for g in ['stimulus'] + BEHAVIOUR] + [
        plt.Rectangle((0, 0), 1, 1, color=TOGETHER[1][2], label='all behaviours, no stimulus (e)'), plt.Rectangle((0, 0), 1, 1, color=INK, label='everything (e)')] + [
        plt.Line2D([], [], color=MOUSE_C[m], marker='o', ls='', ms=3, label='%s recording' % m) for m in MICE if any(r['mouse'] == m for r in res)] + [
        plt.Line2D([], [], color='#6f6f6f', lw=0.9, ls=DASH, label='chance (95 %)')]
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.5, 0.004), ncol=4, fontsize=5.9, handlelength=1.3, columnspacing=1.3, labelspacing=0.35)
    pc.save(fig, 'Figure6_model')
    supplement(res); write(res)


def supplement(res):
    """a: every fibre, behaviour-only against stimulus-only R2;  b: the same model on the surroundings and the control spots (not axons)"""
    pc.style(); H = 5.5; fig = plt.figure(figsize=(7.2, H)); rows = lambda top, bottom: (1 - bottom / H, 1 - top / H)
    fig.text(0.012, 1 - 0.27 / H, 'a', fontsize=10, fontweight='bold', va='baseline'); fig.text(LEFT, 1 - 0.27 / H, 'Fibre by fibre: behaviour-only against stimulus-only R² (every dot = one fibre)', fontsize=7.5, fontweight='bold')
    fig.text(0.012, 1 - 2.85 / H, 'b', fontsize=10, fontweight='bold', va='baseline'); fig.text(LEFT, 1 - 2.85 / H, 'The same model on what is not an axon: do the surroundings and the control spots follow the stimulus?', fontsize=7.5, fontweight='bold')
    y0, y1 = rows(0.95, 1.95)
    for c, (ep, word) in enumerate(SHOW):
        ax = col_axes(fig, c, y0, y1); xs, ys, ms = [], [], []
        for r in res:
            if ep not in r['epochs'] or 'full-stimulus' not in r['r2'] or 'alone:stimulus' not in r['r2']: continue
            i = r['epochs'].index(ep); fib = [j for j, s in enumerate(r['series']) if s.startswith('fib')]
            xs += list(r['r2']['alone:stimulus'][i, fib]); ys += list(r['r2']['full-stimulus'][i, fib]); ms += [r['mouse']] * len(fib)
        xs, ys = np.array(xs), np.array(ys)
        for m in MICE:
            k = np.array([q == m for q in ms], bool)
            if k.any(): ax.plot(xs[k], ys[k], 'o', ms=1.8, color=MOUSE_C[m], mew=0, alpha=0.55, rasterized=True)
        ax.plot([-0.2, 1], [-0.2, 1], color=INK2, lw=0.6, ls=DASH); ax.set_xlim(-0.2, 1); ax.set_ylim(-0.2, 1); ax.set_aspect('equal', adjustable='box', anchor='SW')
        ax.axhline(0, color=INK2, lw=0.3); ax.axvline(0, color=INK2, lw=0.3); ax.set_xticks([0, 0.5, 1]); ax.set_yticks([0, 0.5, 1]); ax.tick_params(labelsize=5.8)
        ok = np.isfinite(xs) & np.isfinite(ys)
        ax.set_title('%s\n%d of %d fibres above' % (word.replace('\n', ' '), int((ys[ok] > xs[ok]).sum()), int(ok.sum())), fontsize=6.4, fontweight='bold', pad=3)
        ax.set_xlabel('stimulus only', labelpad=1)
        if c == 0: ax.set_ylabel('behaviour only', labelpad=1)
        else: plt.setp(ax.get_yticklabels(), visible=False)
    y0, y1 = rows(3.5, 4.8); rng = np.random.default_rng(5); axes = []
    for c, (ep, word) in enumerate(SHOW):
        ax = col_axes(fig, c, y0, y1, sharey=axes[0] if axes else None); axes.append(ax); ax.axhline(0, color=INK2, lw=0.5)
        for s, lab in enumerate(['pop', 'surroundings', 'control spots']):
            for j, (sub, col) in enumerate((('alone:stimulus', GROUP_C['stimulus']), ('full-stimulus', '#8f8f8f'))):
                vals = []
                for r in res:
                    if ep not in r['epochs'] or lab not in r['series'] or sub not in r['r2']: continue
                    v = r['r2'][sub][r['epochs'].index(ep), r['series'].index(lab)]
                    if np.isfinite(v): vals.append((r['mouse'], float(v)))
                S = pc.by_mouse(vals); x = s * 2.7 + j
                if 'RB24' in S: ax.bar(x, S['RB24']['mean'], width=0.85, color=col, lw=0, alpha=0.9)
                for m, v in vals: ax.plot(x + rng.uniform(-0.25, 0.25), v, 'o', ms=2.2, color=MOUSE_C[m], mec='white', mew=0.3, zorder=3)
        ax.set_xticks([0.5, 3.2, 5.9]); ax.set_xticklabels(['axons', 'surround-\nings', 'control\nspots'], fontsize=5.4); ax.set_xlim(-0.8, 6.8); ax.tick_params(axis='x', length=0)
        ax.set_title(word, fontsize=6.8, fontweight='bold', pad=2); ax.tick_params(axis='y', labelsize=5.8)
        if c == 0: ax.set_ylabel('R²', labelpad=1)
        else: plt.setp(ax.get_yticklabels(), visible=False)
    fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=GROUP_C['stimulus'], label='stimulus only'), plt.Rectangle((0, 0), 1, 1, color='#8f8f8f', label='behaviour only')] + [
        plt.Line2D([], [], color=MOUSE_C[m], marker='o', ls='', ms=3, label=m) for m in MICE], loc='lower center', bbox_to_anchor=(0.5, 0.004), ncol=5, fontsize=6, handlelength=1.3)
    pc.save(fig, 'Figure6_supplement')


# ------------------------------------------------------------------------------------------------ numbers and legend
def left_over(res):
    """the stimulus-locked change (Figure 4 windows, % of brightness) of the population signal and of its held-out residual after the behaviour-only / the full model:
    -> [(mouse, recording, stimulus, trials, raw, left after behaviour-only, left after full)].  The same units as Figure 4, so the two can be compared; R2 is a variance
    and says little about a small mean shift (2-4 %) against fluctuations of about 8 % inside the window"""
    def change(x, idx, base, resp):
        out = []
        for o in idx:
            a = x[o + int(base[0] / DT):o + int(base[1] / DT)]; b = x[o + int(resp[0] / DT):o + int(resp[1] / DT)]
            if len(a) and len(b) and np.isfinite(a).all() and np.isfinite(b).all(): out.append(b.mean() - a.mean())
        return np.array(out)
    rows = []
    for r in res:
        ex = r['example']; y = np.where(ex['use'], ex['y'], np.nan).astype(float)
        if 'full-stimulus' not in ex or 'full' not in ex: continue
        for key, idx in r['stim_idx'].items():
            if key not in f4.WINDOWS: continue
            base, resp = f4.WINDOWS[key]; raw = change(y, idx, base, resp)
            if len(raw) < MIN_TRIALS: continue
            rows.append((r['mouse'], r['name'], key, len(raw), float(raw.mean()), float(np.nanmean(change(y - ex['full-stimulus'].astype(float), idx, base, resp))),
                         float(np.nanmean(change(y - ex['full'].astype(float), idx, base, resp)))))
    return rows


def write(res):
    import csv
    LO = left_over(res)
    with open(os.path.join(pc.OUT, 'Figure6_left_over.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['mouse', 'recording', 'stimulus', 'trials', 'raw_change_pct', 'left_after_behaviour_only_pct', 'left_after_full_model_pct'])
        for mo, n, k, nt, a, b, c in LO: w.writerow([mo, pc.label(n), k, nt, '%.2f' % a, '%.2f' % b, '%.2f' % c])
    lo_lines = []
    for k in ('flash', 'loom_expand', 'loom_recede', 'bar'):
        v = [(a, b, c) for mo, n, kk, nt, a, b, c in LO if mo == 'RB24' and kk == k]
        if v: lo_lines.append('%s %+.1f %% raw, %+.1f %% left after the behaviour-only model, %+.1f %% after the full model (%d rec.)' % (k.replace('_', ' '), np.mean([x[0] for x in v]), np.mean([x[1] for x in v]), np.mean([x[2] for x in v]), len(v)))
    with open(os.path.join(pc.OUT, 'Figure6_numbers.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['mouse', 'recording', 'epoch', 'seconds', 'measure', 'R2_or_difference', 'ci_low', 'ci_high', 'chance95', 'p_vs_shifted_signal', 'ridge_penalty'])
        for r in res:
            for e_i, e in enumerate(r['epochs']):
                for k, v in r['m']['obs'].items():
                    nul = r['m']['null'][k][e_i]; nul = nul[np.isfinite(nul)]; val = v[e_i, 0]
                    if not np.isfinite(val): continue
                    sub = CI_OF.get(k, k if k.startswith('alone:') else None)          # plain held-out R2 of one fitted model: has a bootstrap interval and a penalty
                    ci = r['ci'][sub][e_i] if sub in r['ci'] else (np.nan, np.nan)
                    w.writerow([r['mouse'], pc.label(r['name']), e, '%.0f' % r['epoch_s'][e], k, '%.4f' % val, '%.4f' % ci[0], '%.4f' % ci[1],
                                '%.4f' % np.percentile(nul, 95) if len(nul) else '', '%.3f' % ((1 + (nul >= val).sum()) / (1 + len(nul))) if len(nul) else '',
                                '%.2g' % r['alpha'][sub] if sub in r['alpha'] else ''])
    with open(os.path.join(pc.OUT, 'Figure6_fibres.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['mouse', 'recording', 'series', 'epoch', 'R2_stimulus_only', 'R2_behaviour_only', 'R2_full'])
        for r in res:
            for j, s in enumerate(r['series']):
                for e_i, e in enumerate(r['epochs']):
                    if 'full-stimulus' not in r['r2']: continue
                    w.writerow([r['mouse'], pc.label(r['name']), s, e] + ['%.4f' % r['r2'][k][e_i, j] for k in ('alone:stimulus', 'full-stimulus', 'full')])
    lines = []
    for m in MICE:
        for e, word in SHOW:
            row = {k: pc.by_mouse([(mm, v) for mm, v, _ in collect(res, e, k)]).get(m) for k in ('stim_only', 'beh_only', 'full')}
            if all(row.values()): lines.append('- %s, %s (%d rec.): stimulus only %.2f, behaviour only %.2f, everything %.2f.' % (m, word.replace('\n', ' '), row['full']['n'], row['stim_only']['mean'], row['beh_only']['mean'], row['full']['mean']))
    ans = answers(res)
    text = """# Figure 6. What explains the axon signal: the stimulus or the behaviour?

%s

**a**, One recording. Grey: the population signal (mean of fibres, %% of brightness), shaded: stimulus trials. Coloured: what a model fitted on the rest of the recording predicts
for these minutes (held out: 60 s stretches of the recording were left out together with 10 s on either side); top, a model that knows only when the stimuli came; middle, one that
knows only the behaviour (pupil, whisking, face motion, running, saccades, licks); bottom, both. R² = share of the variance of the whole recording explained in the minutes held out.
**b-e**, One column per epoch: spontaneous (no stimulus, as in Figure 1), and the 0-8 s after a flash, an expanding or receding loom, a moving bar, a square. All from one model per
recording, fitted on all of its time and scored separately in each epoch. R² is measured against the resting level of the recording (the spontaneous mean), so a response above rest
counts as something to explain. **b**, each source alone. **c**, what a source adds to a model that knows only the stimulus (R² with it minus R² of the stimulus alone).
**d**, what is lost when a source is taken out of the full model (its unique part; negative = the model predicts new time worse with it than without it).
**e**, the stimulus alone, all behaviours together without the stimulus, and everything.
Bars: RB24 mean over its recordings with the 95 %% interval (recordings resampled); dots: every recording, colour = mouse; grey dashes: chance, the 95th percentile of the RB24 mean when the
signal is shifted by at least 2 min against the model (100 shifts, same folds and penalty search). A source that is not in a recording (RB23: no whisking, no running; licks: only lick-task
recordings) is left out of that recording; the "everything" model therefore differs between recordings.

%s

Method (encoding.py): ridge regression, penalty chosen inside the training part; stimulus = one onset kernel per stimulus type (bins of 0.5 s to 4 s, then 1 s to 10 s); pupil = size and
rate of change; whisking, face motion and running as boxcar means at lags -1 to +4 s; saccades and the pump as event kernels; every analog trace filtered like the axon signal
(drift +-150 s removed, 0.5 s smoothing). Folds are 60 s stretches dealt round-robin over five folds, so every fold contains trials of every stimulus.
Stimulus and behaviour are not independent (a loom also dilates the pupil and makes the mouse whisk): a source that explains much alone but loses little when taken out shares
its explanation with others, and what it shares cannot be assigned. The stimulus kernels are learned from 10-50 trials per recording; where they predict held-out trials worse than
nothing, the difference in d is negative. Depth movement of the brain and neuropil contamination are not measured by any column of the model; panel b of the supplement shows the same model
on the surroundings and on control spots.

**R² is a variance, so it is blind to a small mean response.** The change at the stimulus in the same units and windows as Figure 4 (RB24 mean, population signal, %% of brightness; mean of
the recordings' trial means; `Figure6_left_over.csv`): %s. A stimulus response of 2-4 %% that is left after the behaviour is therefore still there when the "stimulus lost when removed"
bars sit at 0: it is small against the fluctuations of about 8 %% inside the window. A response of that size put into the real signal is found in some recordings and not in others
(`fig6_model.py power`).
""" % ('**%s**' % ans[0] + '\n' + '; '.join('**%s**' % a for a in ans[1:]), '\n'.join(lines), '; '.join(lo_lines))
    open(os.path.join(pc.OUT, 'Figure6_legend.md'), 'w', encoding='utf-8').write(text)
    open(os.path.join(pc.OUT, 'Figure6_legend.md'), 'a', encoding='utf-8').write("""
## Figure 6, supplement
**a**, Every fibre of every recording, behaviour-only R² against stimulus-only R² in each epoch (dots above the dashed diagonal: the behaviour explains the fibre better; colour = mouse).
**b**, The same two models on the surroundings of the fibres and on hand-picked control spots in the same recordings (not axons): if the stimulus-only model explains them as well as the
axons, the stimulus effect is not axonal (light leaking into the detector, shared neuropil). Bars RB24 mean, dots recordings.
""")
    print('written Figure6_numbers.csv, Figure6_fibres.csv, Figure6_legend.md')


# ------------------------------------------------------------------------------------------------ power: a known response put into the real signal
def power(names, amps=(0.0, 1.5, 3.0, 6.0)):
    """Adds a gamma-shaped response (peak `amp` % at 1 s, gone by 4 s) to every fibre at every flash / loom / bar onset of the real recording, refits, and prints
    'stimulus alone' and 'stimulus lost when removed' per epoch with their chance level (95th percentile of the shifted signal).  Tells where 'the stimulus adds nothing' can
    be read as 'no response of that size' (the unique part rises clear of chance) and where the recording is too noisy to say.  Nothing is saved."""
    import copy
    real_load = bd.load; state = {'a': 0.0}

    def patched(name):
        D = copy.deepcopy(real_load(name))
        if state['a'] == 0: return D
        inj = np.zeros(len(D['t']))
        for key in ('flash', 'loom_expand', 'loom_recede', 'bar'):
            for o in f4.onsets(D, key):
                k = np.arange(int(4 / DT))[:len(inj) - o]; inj[o + k] += state['a'] * (k * DT) * np.exp(1 - k * DT)
        D['fib_det'] = D['fib_det'] + inj[None, :]; return D

    bd.load = patched
    try:
        print('stimulus alone (chance) / stimulus lost when removed (chance), per epoch')
        for name in names:
            print(name.replace('Animal', ''))
            for a in amps:
                state['a'] = a; r = analyse(name, n_null=60)
                if 'skipped' in r: print('   skipped:', r['skipped']); break
                M = measures(r); parts = []
                for e in ('flash', 'loom_expand', 'loom_recede', 'bar'):
                    if e not in r['epochs']: continue
                    i = r['epochs'].index(e); o, nl = M['obs'], M['null']
                    parts.append('%s %.2f(%.2f)/%+.2f(%.2f)' % (e[:6], o['stim_only'][i, 0], np.percentile(nl['stim_only'][i], 95), o['unique:stimulus'][i, 0], np.percentile(nl['unique:stimulus'][i], 95)))
                print('   +%.1f %%  ' % a + '   '.join(parts))
    finally: bd.load = real_load


# ------------------------------------------------------------------------------------------------ main
def compute(names, saved=SAVED):
    res = []
    for n in names:
        r = analyse(n, verbose=True); res.append(r)
        if 'skipped' in r: print('  skipped %s: %s' % (n, r['skipped']))
    pickle.dump(res, open(saved, 'wb')); return res


def pooled_names():
    try: return pc.recordings()
    except OSError as e: sys.exit('the recording list (pool = yes in Recordings_DB/notes.csv on Z:) cannot be read: %s' % e)


if __name__ == '__main__':
    arg = sys.argv[1:]
    if arg[:1] == ['check']: check(*arg[1:2])
    elif arg[:1] == ['power']: power(arg[1:] or ['AnimalRB24_261021_1630', 'AnimalRB24_261023_1538', 'AnimalRB24_261105_1549', 'AnimalRB24_261123_1410', 'AnimalRB22_261023_1314', 'AnimalRB23_261021_1747'])
    elif arg[:1] == ['try']:
        for nm_ in arg[1:]:
            r = analyse(nm_, n_null=20, verbose=True)
            if 'skipped' in r: print('skipped', r['skipped']); continue
            m = measures(r); print('%s  epochs %s  (seconds %s)' % (nm_, r['epochs'], {k: round(v) for k, v in r['epoch_s'].items()}))
            for k, v in m['obs'].items(): print('  %-18s' % k + ' '.join('%7.3f' % x for x in v[:, 0]) + '   chance95 ' + ' '.join('%6.3f' % x for x in np.percentile(m['null'][k], 95, axis=1)))
    elif arg[:1] == ['preview']:                       # preview OUTDIR NAME..: the figure from named recordings into another folder (nothing in plots/paper, nothing saved)
        pc.OUT = arg[1]; os.makedirs(pc.OUT, exist_ok=True); figure(compute(arg[2:], saved=os.path.join(arg[1], 'fig6_preview.pkl')))
    elif arg == ['figure']: figure(pickle.load(open(SAVED, 'rb')))
    else: figure(compute(pooled_names()))
