"""Do flashes and looming discs move the axons more when the mouse is still than when it is running?

    miniforge3\\python.exe -B stim_state.py             (after calibrate_mice.py; all three mice)
TRIAL     still = runs <= 20 % of the 3 s before the stimulus, running = >= 80 %; others dropped.  HELD = it stays that way for the 3 s after, so that a
          stimulus that makes the mouse start or stop running (which by itself moves the signal) is not counted as a stimulus response.
RESPONSE  change of F - Fneu from the 2 s before to 0.3-2.5 s after onset, % of brightness, mean over fibres.  The FULL surroundings are subtracted here
          because the screen leaks light into the detector.
COMPARISON still minus running INSIDE each recording, recordings weighted by n_still n_run / (n_still + n_run); labels shuffled inside recordings for p.
READING RULE (written before any response was computed)
  "hits harder when still" = difference above 0 with p < 0.05, in held trials of the recordings marked pool = yes, AND the response when still is itself
  above 0.  Flash and looming disc are the two questions; the task square (many trials, mostly followed by reward) is shown for comparison only.
Output  plots/state_by_field/stimuli/  stimuli.png  trials.csv  results.txt.   Z: is only read.
"""
import os, sys, csv, pickle
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sbf
import running as RUN
import within as W

OUT = os.path.join(sbf.OUT, 'stimuli'); os.makedirs(OUT, exist_ok=True)
SAVED = os.path.join(sbf.CACHE, 'stim_state.pkl')
CLASSES = [('flash', 'Flash'), ('loom_expand', 'Looming disc'), ('square', 'Task square (for comparison)')]
PRE_S, WIN = (-2.0, 0.0), (0.3, 2.5)
MICE = ('RB22', 'RB23', 'RB24')
INK, INK2, GRID_C, STILL_C, RUN_C = '#191919', '#666666', '#dddddd', '#c9871a', '#2f6f9f'


def collect(log):
    trials, courses = [], {}
    for mouse in MICE:
        for name in RUN.recordings(mouse):
            X = sbf.xs_vars(name, ['tca', 'on_t', 'on_key']); t0 = float(np.atleast_1d(X['tca'])[0])
            on = np.atleast_1d(np.asarray(X.get('on_t', []), float)) - t0; key = [str(k).strip() for k in np.atleast_1d(X.get('on_key', []))]
            if not any(k in dict(CLASSES) for k in key): continue
            try:
                B = RUN.behaviour(name, t0)
                if RUN.excluded(name, B): continue
                R = W.load(name)
            except Exception as e:
                log('  %s: could not be loaded - %s: %s' % (sbf.label(name), type(e).__name__, str(e)[:120])); continue
            if R['nf'] < W.MIN_FIB: continue
            tc, run = B['tc'], B['run']; got = []
            for t, k in zip(on, key):
                if k not in dict(CLASSES) or t < 15.0 or t > R['t'][-1] - 45.0 or R['bad5'][min(int(t // 300), len(R['bad5']) - 1)]: continue
                a, b, e = np.searchsorted(tc, [t - 3.0, t, t + 3.0])
                if b - a < 100 or e - b < 100: continue
                pre, post = run[a:b].mean(), run[b:e].mean()
                state = 'running' if pre >= 0.8 else 'still' if pre <= 0.2 else None
                if state is None: continue
                got.append((t, k, state, bool(post >= 0.8 if state == 'running' else post <= 0.2)))
            if not got: continue
            t_ev = np.array([g[0] for g in got])
            resp = np.nanmean(W.steps(R, t_ev, WIN, neuropil=1.0, pre=PRE_S), 1)
            half = np.nanmean(W.steps(R, t_ev, WIN, pre=PRE_S), 1)
            course = np.nanmean(W.around(R, t_ev, neuropil=1.0, pre=PRE_S), 1)
            Rn = dict(R, f=R['fn'], fn=np.zeros_like(R['fn']))
            light = np.nanmean(W.steps(Rn, t_ev, WIN, neuropil=0.0, pre=PRE_S), 1)
            for i, (t, k, state, held) in enumerate(got):
                trials.append(dict(rec=name, mouse=mouse, pool=RUN.pool(name), t=t, kind=k, state=state, held=held, resp=float(resp[i]), resp_half=float(half[i]), surround=float(light[i])))
                courses[name, round(t, 3), k] = course[i]
            log('  %s %s  pool %-3s  %s' % (mouse, sbf.label(name), RUN.pool(name) or '-', '  '.join('%s still %d / run %d (held %d / %d)' % (c, *[sum(g[1] == c and g[2] == s and (not h or g[3]) for g in got) for h in (False, True) for s in ('still', 'running')]) for c, _ in CLASSES if any(g[1] == c for g in got))))
    return trials, courses


def select(trials, kind, held, pool_only):
    return [t for t in trials if t['kind'] == kind and (t['held'] or not held) and (t['pool'] == 'yes' or not pool_only)]


def strata(sel, key='resp'):
    """recordings that hold both states -> list of (recording, still values, running values, weight)"""
    out = []
    for rec in sorted({t['rec'] for t in sel}, key=lambda n: (RUN.mouse(n), n.split('_')[-2:])):
        s = np.array([t[key] for t in sel if t['rec'] == rec and t['state'] == 'still']); r = np.array([t[key] for t in sel if t['rec'] == rec and t['state'] == 'running'])
        if len(s) and len(r): out.append((rec, s, r, len(s) * len(r) / (len(s) + len(r))))
    return out


def compare(sel, rng, key='resp', n_boot=2000, n_perm=10000):
    S = strata(sel, key)
    if not S: return None
    w = np.array([x[3] for x in S]); w = w / w.sum()
    still = float(sum(wi * x[1].mean() for wi, x in zip(w, S))); run = float(sum(wi * x[2].mean() for wi, x in zip(w, S))); diff = still - run
    B = np.array([[sum(wi * rng.choice(x[i], len(x[i])).mean() for wi, x in zip(w, S)) for i in (1, 2)] for _ in range(n_boot)])
    perm = np.zeros(n_perm)
    for wi, x in zip(w, S):
        v = np.r_[x[1], x[2]]; ns = len(x[1])
        P = rng.permuted(np.tile(v, (n_perm, 1)), axis=1)
        perm += wi * (P[:, :ns].mean(1) - P[:, ns:].mean(1))
    p = float((np.sum(np.abs(perm) >= abs(diff) - 1e-12) + 1) / (n_perm + 1))
    ci = lambda a: tuple(np.percentile(a, [2.5, 97.5]))
    return dict(still=still, run=run, diff=diff, p=p, ci_diff=ci(B[:, 0] - B[:, 1]), ci_still=ci(B[:, 0]), ci_run=ci(B[:, 1]), n_still=int(sum(len(x[1]) for x in S)),
                n_run=int(sum(len(x[2]) for x in S)), n_rec=len(S), per=[(x[0], float(x[1].mean() - x[2].mean()), x[3], len(x[1]), len(x[2])) for x in S])


def started(trials, kind, rng):
    """-> share of still trials followed by running; (share expected at random still moments of the same recordings, p of seeing at least as many); trials"""
    sel = [t for t in trials if t['kind'] == kind and t['state'] == 'still']; per = []; got = 0
    for rec in sorted({t['rec'] for t in sel}):
        B = RUN.behaviour(rec, float(np.atleast_1d(sbf.xs_vars(rec, ['tca'])['tca'])[0])); tc, run = B['tc'], B['run']
        k = int(3.0 / np.median(np.diff(tc))); c = np.r_[0, np.cumsum(run)]; i = np.arange(k, len(run) - k)
        i = i[(c[i] - c[i - k]) / k <= 0.2]
        n = sum(t['rec'] == rec for t in sel); per.append((n, float(np.mean((c[i + k] - c[i]) / k > 0.2)))); got += sum(not t['held'] for t in sel if t['rec'] == rec)
    sim = sum(rng.binomial(n, p, 20000) for n, p in per)
    return got / len(sel), (sum(n * p for n, p in per) / len(sel), float(np.mean(sim >= got))), len(sel)


def verdict(c):
    if c is None: return 'not enough trials'
    if c['diff'] > 0 and c['p'] < 0.05 and c['ci_still'][0] > 0: return 'yes, larger when still'
    if c['diff'] < 0 and c['p'] < 0.05: return 'no, larger when running'
    return 'no clear difference'


def figure(trials, courses, res, path):
    fig = plt.figure(figsize=(17, 10.8))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.0, 1.1], left=0.06, right=0.99, top=0.84, bottom=0.07, hspace=0.5, wspace=0.1)

    def head(ax, title, sub_):
        ax.set_title(title, fontsize=11, fontweight='bold', loc='left', pad=21)
        ax.annotate(sub_, xy=(0, 1), xycoords='axes fraction', xytext=(0, 6), textcoords='offset points', fontsize=8.5, color=INK2)

    tops, bots = [], []
    for i, (kind, label_) in enumerate(CLASSES):
        ax = fig.add_subplot(gs[0, i], sharey=tops[0] if tops else None); tops.append(ax)
        c = res[kind, True, True]
        sel = select(trials, kind, True, True); S = strata(sel)
        ax.axvline(0, color=INK2, lw=0.8); ax.axhline(0, color=INK2, lw=0.8); ax.axvspan(*WIN, color='#efefef', lw=0, zorder=0)
        if S:
            w = np.array([x[3] for x in S]); w = w / w.sum()
            for state, col in (('still', STILL_C), ('running', RUN_C)):
                means, errs = [], []
                for rec, *_ in S:
                    M = np.array([courses[rec, round(t['t'], 3), kind] for t in sel if t['rec'] == rec and t['state'] == state])
                    means.append(np.nanmean(M, 0)); errs.append(np.nanvar(M, 0) / max(len(M), 1))
                m = np.sum([wi * x for wi, x in zip(w, means)], 0); se = np.sqrt(np.sum([wi ** 2 * x for wi, x in zip(w, errs)], 0))
                ax.fill_between(W.TGRID, m - se, m + se, color=col, alpha=0.2, lw=0); ax.plot(W.TGRID, m, color=col, lw=2.2, label='%s (%d trials)' % (state, c['n_still'] if state == 'still' else c['n_run']))
            ax.legend(loc='upper left', fontsize=8.5, frameon=False)
        ax.set_xlim(-3, 8); ax.set_xlabel('seconds from stimulus onset', fontsize=9, color=INK2)
        head(ax, '%s: %s' % (label_, verdict(c) if kind != 'square' else verdict(c).replace('yes, ', '').replace('no, ', '')),
             '' if c is None else 'still %+.1f %%, running %+.1f %%   ·   difference %+.1f [%+.1f, %+.1f], p = %.3f' % (c['still'], c['run'], c['diff'], *c['ci_diff'], c['p']))
        bx = fig.add_subplot(gs[1, i], sharey=bots[0] if bots else None); bots.append(bx)
        call = res[kind, True, False]
        recs = [] if call is None else call['per']
        for k, (rec, d, wi, ns, nr) in enumerate(recs):
            yes = RUN.pool(rec) == 'yes'
            bx.plot(d, k, 'o', ms=4 + 2.2 * np.sqrt(wi), color=INK2, mfc=INK2 if yes else 'white', mew=1.3)
            bx.annotate('%d / %d' % (ns, nr), xy=(1.0, k), xycoords=('axes fraction', 'data'), ha='right', va='center', fontsize=7.5, color='#999999')
        n = len(recs)
        for k, (c_, mk, lab) in enumerate(((c, 'D', 'pool = yes'), (call, 's', 'all'))):
            if c_ is None: continue
            bx.plot(c_['ci_diff'], [n + 0.4 + k] * 2, color=INK, lw=2.4); bx.plot(c_['diff'], n + 0.4 + k, mk, ms=8, mfc=INK if mk == 'D' else 'white', mec=INK, mew=1.5)
        bx.axvline(0, color=INK, lw=0.8); bx.xaxis.grid(True, color=GRID_C, lw=0.7); bx.set_axisbelow(True)
        bx.set_yticks(list(range(n)) + [n + 0.4, n + 1.4]); bx.set_yticklabels([''] * (n + 2))
        for k, (rec, *_) in enumerate(recs): bx.annotate('%s %s' % (RUN.mouse(rec), sbf.label(rec)), xy=(0.01, k), xycoords=('axes fraction', 'data'), va='center', fontsize=7.5, color=INK2)
        bx.annotate('mean, pool = yes', xy=(0.01, n + 0.4), xycoords=('axes fraction', 'data'), va='center', fontsize=7.5, fontweight='bold')
        bx.annotate('mean, all', xy=(0.01, n + 1.4), xycoords=('axes fraction', 'data'), va='center', fontsize=7.5, fontweight='bold')
        bx.set_ylim(n + 2.1, -0.7); bx.set_xlabel('still minus running (% of brightness)', fontsize=9, color=INK2)
        head(bx, 'Recording by recording', 'dot size = weight; right: trials still / running; right of 0 = larger when still')
        for a_ in (ax, bx): [a_.spines[q].set_visible(False) for q in ('top', 'right')]; a_.tick_params(labelsize=8.5, colors=INK2)
        if i: plt.setp(ax.get_yticklabels(), visible=False)
    tops[0].set_ylabel('axon response (% of brightness)', fontsize=9)
    lim = max([abs(v) for kind, _ in CLASSES if res[kind, True, False] for _, v, *_ in res[kind, True, False]['per']] + [1.0])
    for bx in bots: bx.set_xlim(-2.1 * lim, 1.35 * lim)
    fig.suptitle('Do flashes and looming discs hit harder when the mouse is still?', fontsize=14, fontweight='bold', color=INK, x=0.012, ha='left', y=0.965)
    fig.text(0.012, 0.912, 'Only trials in which the mouse kept doing what it was doing (still stayed still, running kept running).  Top: recordings marked pool = yes.  Bottom: every recording with both kinds of trial.  RB22, RB23, RB24.',
             fontsize=9.5, color=INK2)
    fig.savefig(path, dpi=110); plt.close(fig); print('written', path)


def main():
    lines = []

    def log(s): print(s, flush=True); lines.append(s)

    log('TRIALS')
    trials, courses = collect(log)
    rng = np.random.default_rng(4); res = {}
    log(''); log('STILL against RUNNING (response in % of brightness)')
    for kind, label_ in CLASSES:
        for held in (True, False):
            for pool_only in (True, False):
                c = res[kind, held, pool_only] = compare(select(trials, kind, held, pool_only), rng)
                tag = '%s trials, %s' % ('held' if held else 'all', 'pool = yes' if pool_only else 'all recordings')
                if c is None: log('  %-12s %-30s not enough trials' % (kind, tag)); continue
                log('  %-12s %-30s still %+.2f [%+.2f, %+.2f] (n %d)  running %+.2f [%+.2f, %+.2f] (n %d)  difference %+.2f [%+.2f, %+.2f] p %.3f  (%d recordings) -> %s' % (
                    kind, tag, c['still'], *c['ci_still'], c['n_still'], c['run'], *c['ci_run'], c['n_run'], c['diff'], *c['ci_diff'], c['p'], c['n_rec'], verdict(c)))
        for key, text in (('resp_half', 'with half the surroundings subtracted'), ('surround', 'surroundings alone (screen light check)')):
            c = compare(select(trials, kind, True, True), rng, key=key, n_perm=2000)
            if c: log('       %-40s still %+.2f  running %+.2f  difference %+.2f p %.3f' % (text, c['still'], c['run'], c['diff'], c['p']))
    log(''); log('WITHOUT RB23, whose running the ball cannot confirm (held trials):')
    for kind, _ in CLASSES:
        for pool_only in (True, False):
            c = compare([t for t in select(trials, kind, True, pool_only) if t['mouse'] != 'RB23'], rng, n_perm=4000)
            if c: log('  %-12s %-15s still %+.2f (n %d)  running %+.2f (n %d)  difference %+.2f [%+.2f, %+.2f] p %.3f -> %s' % (
                kind, 'pool = yes' if pool_only else 'all', c['still'], c['n_still'], c['run'], c['n_run'], c['diff'], *c['ci_diff'], c['p'], verdict(c)))
    log(''); log('BY MOUSE (held trials, all recordings):')
    for kind, _ in CLASSES:
        for m in MICE:
            c = compare([t for t in select(trials, kind, True, False) if t['mouse'] == m], rng, n_perm=4000)
            if c: log('  %-12s %s  still %+.2f (n %d)  running %+.2f (n %d)  difference %+.2f p %.3f' % (kind, m, c['still'], c['n_still'], c['run'], c['n_run'], c['diff'], c['p']))
    log(''); log('DOES THE STIMULUS MAKE A STILL MOUSE RUN?  Share of still trials with running in the next 3 s, against random still moments of the same recordings')
    for kind, _ in CLASSES:
        got, chance, n = started(trials, kind, rng)
        log('  %-12s %3d still trials: %2.0f %%   at random still moments %2.0f %%   p(this many or more) %.2f' % (kind, n, 100 * got, 100 * chance[0], chance[1]))
    with open(os.path.join(OUT, 'trials.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['mouse', 'recording', 'pool', 'onset_s', 'kind', 'state', 'held', 'response_pct', 'response_half_neuropil', 'surroundings'])
        for t in trials: w.writerow([t['mouse'], sbf.label(t['rec']), t['pool'], '%.2f' % t['t'], t['kind'], t['state'], int(t['held']), '%.3f' % t['resp'], '%.3f' % t['resp_half'], '%.3f' % t['surround']])
    open(os.path.join(OUT, 'results.txt'), 'w').write('\n'.join(lines) + '\n')
    pickle.dump((trials, courses, res), open(SAVED, 'wb'))
    figure(trials, courses, res, os.path.join(OUT, 'stimuli.png'))


if __name__ == '__main__':
    if sys.argv[1:] == ['figure']: figure(*pickle.load(open(SAVED, 'rb')), os.path.join(OUT, 'stimuli.png'))
    else: main()
