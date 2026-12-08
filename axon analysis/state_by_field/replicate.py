"""Does the running result hold in RB22 and RB23?  The within.py analysis, unchanged, on the other two mice, shown next to RB24.

    miniforge3\\python.exe -B paw_motion.py RB22 RB23 ;  calibrate_mice.py ;  within.py ;  replicate.py
Same measures and reading rule as within.py (fixed on RB24).  Only the paw threshold is set per mouse, from the ball (calibrate_mice.py).
The user marked one recording each of RB22 and RB23 as pool = yes: those are the test.  All other usable recordings are shown hollow and enter the "all"
mean, which is therefore weaker evidence.
Output  plots/state_by_field/replicate/  replicate.png  replicate.csv  results.txt.   Z: is only read.
"""
import os, sys, csv, pickle
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sbf
import running as RUN
import within as W

OUT = os.path.join(sbf.OUT, 'replicate'); os.makedirs(OUT, exist_ok=True)
SAVED = os.path.join(sbf.CACHE, 'replicate.pkl')
MICE = ('RB22', 'RB23', 'RB24')
MC = {'RB22': '#2a8a5f', 'RB23': '#b4562f', 'RB24': '#2f6f9f'}
INK, INK2, GRID_C = '#191919', '#666666', '#dddddd'
ITEMS = [('start', 'Step when it starts running', '% of brightness', 0.0), ('stop', 'Step when it stops', '% of brightness', 0.0), ('fluct', 'Up-and-down: running / not running', 'ratio', 1.0)]


def value(r, key):
    """-> (value, lo, hi, bootstrap draws) or None"""
    if key == 'fluct':
        if ('main', 'run/norun') not in r['fluct']: return None
        v, boot = r['fluct']['main', 'run/norun']; return (v, *np.nanpercentile(boot, [2.5, 97.5]), boot)
    d = r['level'][key]
    return (d['step'], d['lo'], d['hi'], d['draws']) if 'step' in d else None


def mouse_mean(res, names, key, rng):
    got = [(n, value(res[n], key)) for n in names]; got = [(n, g) for n, g in got if g is not None]
    if not got: return None
    v = [g[0] for _, g in got]; null = 1.0 if key == 'fluct' else 0.0
    if len(got) == 1:
        p = (v[0], got[0][1][1], got[0][1][2]); verdict = 'one recording'
    else:
        p = W.pooled(v, [g[3] for _, g in got], rng, log=key == 'fluct'); verdict = W.verdict(p, v, null)
    return dict(p=p, n=len(got), values=v, verdict=verdict, same=int(np.sum(np.array(v) > null)))


def other_threshold(name, thr=2.89):
    """start / stop step and running / not-running fluctuation with another paw threshold (no intervals): is the answer a matter of the threshold?"""
    t0 = float(np.atleast_1d(sbf.xs_vars(name, ['tca'])['tca'])[0])
    RUN.OVERRIDE[RUN.mouse(name)] = thr
    try: B = RUN.behaviour(name, t0)
    finally: RUN.OVERRIDE.pop(RUN.mouse(name))
    R = W.load(name); rng = np.random.default_rng(3); out = {}
    for kind in ('start', 'stop'):
        t_ev = W.switches(B, R['bad5'], R['t'][-1], kind, B['run'])
        if len(t_ev) >= W.MIN_EV: out[kind] = float(np.nanmean(W.corrected(R, t_ev, rng, n=100)[0]))
    C, sel, _ = W.windows(R, B, B['run'])
    if min(sel['run'].sum(), sel['norun'].sum()) >= sbf.MIN_WIN:
        one = np.ones(C.shape[1]); x, y = sbf.activity(C, sel['run'], one), sbf.activity(C, sel['norun'], one)
        if x > 0 and y > 0: out['fluct'] = float(x / y)
    return out


def run_all(log):
    res = {}
    for mouse in ('RB22', 'RB23'):
        log('== %s  (paw threshold %.2f)' % (mouse, RUN.threshold('Animal%s_x' % mouse)))
        for name in RUN.recordings(mouse):
            try: r = W.analyse(name, log)
            except Exception as e:
                log('  %s: could not be analysed - %s: %s' % (sbf.label(name), type(e).__name__, str(e)[:150])); continue
            if r is None: continue
            res[name] = r
            log('  %s  pool %-3s  %3d ROIs on %2d fibres  running %3.0f %%  switches start/stop %d/%d  windows running/not %d/%d  %s' % (
                sbf.label(name), RUN.pool(name) or '-', r['n_roi'], r['nf'], r['run_pct'], r['level']['start']['n'], r['level']['stop']['n'], r['n_win']['run'], r['n_win']['norun'], r['note']))
    old, _ = pickle.load(open(os.path.join(sbf.CACHE, 'within_results.pkl'), 'rb'))
    res.update(old)
    return res


def figure(res, summary, path):
    names = {m: sorted((n for n in res if RUN.mouse(n) == m and any(value(res[n], k) for k, _, _, _ in ITEMS)), key=lambda n: n.split('_')[-2:]) for m in MICE}
    nrow = sum(len(v) for v in names.values()) + 3 * len(MICE)
    H = 4.6 + 0.235 * nrow + 1.9
    fig = plt.figure(figsize=(16, H))
    gs = fig.add_gridspec(2, 1, height_ratios=[3.0, 0.235 * nrow], left=0.105, right=0.985, top=1 - 1.45 / H, bottom=0.6 / H, hspace=1.7 / ((3.0 + 0.235 * nrow) / 2))

    def head(ax, title, sub_):
        ax.set_title(title, fontsize=11, fontweight='bold', loc='left', pad=21)
        ax.annotate(sub_, xy=(0, 1), xycoords='axes fraction', xytext=(0, 6), textcoords='offset points', fontsize=8.5, color=INK2)

    top = gs[0].subgridspec(1, 3, wspace=0.07); first = None
    for i, m in enumerate(MICE):
        ax = fig.add_subplot(top[i], sharey=first); first = first or ax
        have = [n for n in names[m] if 'course' in res[n]['level']['start']]
        ax.axvline(0, color=INK2, lw=0.8); ax.axhline(0, color=INK2, lw=0.8); ax.axvspan(*W.POST, color='#efefef', lw=0, zorder=0)
        if have:
            M = np.array([res[n]['level']['start']['course'] for n in have])
            for n, row in zip(have, M): ax.plot(W.TGRID, row, color=MC[m], lw=1.8 if RUN.pool(n) == 'yes' and m != 'RB24' else 0.7, alpha=0.9 if RUN.pool(n) == 'yes' and m != 'RB24' else 0.35)
            ax.plot(W.TGRID, M.mean(0), color=INK, lw=2.4)
            ax.plot(W.TGRID, np.mean([res[n]['level']['start']['np_course'] for n in have], 0), color=INK, lw=1.0, ls=(0, (2, 2)))
        s = summary[m, 'all', 'start']
        word = 'too few starts to test' if s is None else {'up': 'the signal rises', 'down': 'the signal falls', 'no clear change': 'no clear change', 'one recording': 'one recording only'}[s['verdict']]
        sub_ = '' if s is None else '%+.1f %% [%+.1f, %+.1f]  ·  up in %d of %d recordings' % (*s['p'], s['same'], s['n'])
        head(ax, '%s: %s' % (m, word), sub_ + ('   its running is not confirmed by the ball' if m == 'RB23' else ''))
        ax.set_xlabel('seconds from running start', fontsize=9, color=INK2); ax.set_xlim(-10, 20)
        ax.tick_params(labelsize=8.5, colors=INK2); [ax.spines[q].set_visible(False) for q in ('top', 'right')]
        if i: plt.setp(ax.get_yticklabels(), visible=False)
        else: ax.set_ylabel('axon signal, change (% of brightness)', fontsize=9)

    bot = gs[1].subgridspec(1, 3, wspace=0.07); axs = []
    for i in range(3): axs.append(fig.add_subplot(bot[i], sharey=axs[0] if axs else None))
    ticks, labels = [], []; y = 0.0; rows = {}
    for m in MICE:
        y += 0.9
        for n in names[m]: rows[n] = y; ticks.append(y); labels.append('%s  %s' % (m, sbf.label(n))); y += 1
        rows[m, 'yes'] = y; ticks.append(y); labels.append('%s mean, pool = yes' % m); y += 1
        rows[m, 'all'] = y; ticks.append(y); labels.append('%s mean, all usable' % m); y += 1.1
    for ax, (key, title, unit, null) in zip(axs, ITEMS):
        ax.axvline(null, color=INK, lw=0.8)
        for m in MICE:
            for n in names[m]:
                g = value(res[n], key)
                if g is None: continue
                ax.plot([g[1], g[2]], [rows[n]] * 2, color=MC[m], lw=1.2)
                ax.plot(g[0], rows[n], 'o', ms=6, mfc=MC[m] if RUN.pool(n) == 'yes' else 'white', mec=MC[m], mew=1.3)
            for which, mk in (('yes', 'D'), ('all', 's')):
                s = summary[m, which, key]
                if s is None: continue
                ax.plot([s['p'][1], s['p'][2]], [rows[m, which]] * 2, color=INK, lw=2.2)
                ax.plot(s['p'][0], rows[m, which], mk, ms=7, mfc=INK if which == 'yes' else 'white', mec=INK, mew=1.5)
            ax.axhline(rows[m, 'all'] + 0.75, color=GRID_C, lw=0.9)
        ax.xaxis.grid(True, color=GRID_C, lw=0.7); ax.set_axisbelow(True); ax.set_xlabel(unit, fontsize=9)
        ax.tick_params(labelsize=8, colors=INK2); [ax.spines[q].set_visible(False) for q in ('top', 'right')]
        verdicts = ['%s %s' % (m, '-' if summary[m, 'all', key] is None else ('%+.1f (%d)' if null == 0 else '%.2f (%d)') % (summary[m, 'all', key]['p'][0], summary[m, 'all', key]['n'])) for m in MICE]
        head(ax, title, 'mean of all usable (recordings):  ' + '   '.join(verdicts))
    axs[2].set_xscale('log'); axs[2].set_xlim(0.2, 3.0); axs[2].set_xticks([0.25, 0.5, 1.0, 2.0]); axs[2].set_xticklabels(['0.25', '0.5', '1', '2']); axs[2].minorticks_off()
    for ax in axs[:2]:
        lo, hi = np.percentile([value(res[n], 'start' if ax is axs[0] else 'stop')[0] for m in MICE for n in names[m] if value(res[n], 'start' if ax is axs[0] else 'stop')], [0, 100])
        ax.set_xlim(min(lo, 0) - 12, max(hi, 0) + 12)
    axs[0].set_yticks(ticks); axs[0].set_yticklabels(labels, fontsize=8); axs[0].set_ylim(y, 0)
    for ax in axs[1:]: plt.setp(ax.get_yticklabels(), visible=False)
    fig.suptitle('Does it hold in the other mice?  Running and LC-axon signal in RB22, RB23 and RB24', fontsize=14, fontweight='bold', color=INK, x=0.012, ha='left', y=1 - 0.14 / H)
    fig.text(0.012, 1 - 0.55 / H, 'Top: axon signal around running start (thin = recordings, thick coloured = the pool = yes one in RB22 / RB23, black = mean, dashed = surroundings).  '
             'Bottom: filled = pool = yes, hollow = not marked valid.', fontsize=9.5, color=INK2)
    fig.savefig(path, dpi=110); plt.close(fig); print('written', path)


def main():
    lines = []

    def log(s): print(s, flush=True); lines.append(s)

    res = run_all(log)
    log(''); log('SAME RECORDINGS WITH THE OTHER THRESHOLD (2.89, the RB24 value)')
    for m in ('RB22', 'RB23'):
        alt = {n: other_threshold(n) for n in res if RUN.mouse(n) == m}
        for key, title, _, _ in ITEMS:
            v = [a[key] for a in alt.values() if key in a]
            if not v: continue
            mean = float(np.exp(np.mean(np.log(v)))) if key == 'fluct' else float(np.mean(v))
            log('  %s %-36s mean %+.2f over %d recordings, above %s in %d' % (m, title, mean, len(v), '1' if key == 'fluct' else '0', int(np.sum(np.array(v) > (1 if key == 'fluct' else 0)))))
    rng = np.random.default_rng(9); summary = {}
    log('\nBY MOUSE (mean over recordings [95 %]; verdict by the reading rule of within.py)')
    for m in MICE:
        for which in ('yes', 'all'):
            names = [n for n in res if RUN.mouse(n) == m and (which == 'all' or RUN.pool(n) == 'yes')]
            for key, title, _, _ in ITEMS:
                s = summary[m, which, key] = mouse_mean(res, names, key, rng)
                if s is not None: log('  %s %-9s %-36s %+.2f [%+.2f, %+.2f]  above %s in %d of %d -> %s' % (m, 'pool=yes' if which == 'yes' else 'all', title, *s['p'], '1' if key == 'fluct' else '0', s['same'], s['n'], s['verdict']))
        have = [n for n in res if RUN.mouse(n) == m and 'step' in res[n]['level']['start']]
        if have: log('  %s surroundings at running start: %+.2f' % (m, np.mean([res[n]['level']['start']['neuropil'] for n in have])))
    with open(os.path.join(OUT, 'replicate.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['mouse', 'recording', 'pool', 'rois', 'fibres', 'running_pct', 'measure', 'value', 'lo', 'hi'])
        for n, r in res.items():
            for key, _, _, _ in ITEMS:
                g = value(r, key)
                if g is not None: w.writerow([RUN.mouse(n), sbf.label(n), RUN.pool(n), r['n_roi'], r['nf'], '%.0f' % r['run_pct'], key, '%.3f' % g[0], '%.3f' % g[1], '%.3f' % g[2]])
    open(os.path.join(OUT, 'results.txt'), 'w').write('\n'.join(lines) + '\n')
    pickle.dump((res, summary), open(SAVED, 'wb'))
    figure(res, summary, os.path.join(OUT, 'replicate.png'))


if __name__ == '__main__':
    if sys.argv[1:] == ['figure']: figure(*pickle.load(open(SAVED, 'rb')), os.path.join(OUT, 'replicate.png'))
    else: main()
