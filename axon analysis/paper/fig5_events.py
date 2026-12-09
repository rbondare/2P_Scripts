"""Figure 5: is there anything for reward, for the square itself, or for saccades, beyond the movement?

    miniforge3\\python.exe -B fig5_events.py            compute, then figure, numbers, legend
    miniforge3\\python.exe -B fig5_events.py figure     redraw from the saved results

REWARD  the first lick bout after a rewarded square against spontaneous lick bouts (in the waits, >= 10 s after and >= 3 s before any square) matched on pad,
  forepaw and lick-rate time course.  Change = 0..3 s after bout onset minus -3..-0.5 s.
SQUARE ALONE  squares with no lick in the next 5 s and no reward (and every square of the passive recording) against stimulus-free moments matched the same way.
SACCADE  eye movements with no stimulus from 12 s before to 3 s after, against moments without a saccade (+-2 s) matched on pad, forepaw and licking.
  Change = 0.2..1.4 s after minus -1..-0.2 s (only what happens at the saccade; a higher level around saccades is not counted).
BASELINE CHECK  reward and saccade are repeated with a second baseline (ALT_BASE).
HIT / MISS (description only)  hit = a lick in the session's lick window; miss = none, and no reward given.
Matching: matching.py.  Reward timing as you described and as in the task script (THRESHOLDS.md, H5).
"""
import os, sys, csv, pickle
import numpy as np
import paper_common as pc
from paper_common import plt, INK, INK2, MOUSE_C, MICE
import bundle as bd
import matching as mm
import fig4_stimuli as f4

DT = bd.DT
EXAMPLE, EXAMPLE_S = 'AnimalRB24_261105_1423', 180.0
LICK_BASE, LICK_RESP = (-3, -0.5), (0, 3)
SAC_BASE, SAC_RESP = (-1, -0.2), (0.2, 1.4)
ALT_BASE = {'reward': (-1, 0), 'saccade': (-2, -1)}          # a second baseline: does the left-over depend on it?
T = f4.T
SAVED = os.path.join(pc.CACHE, 'fig5_results.pkl')
CATS = [('reward', 'rewarded vs\nspontaneous bout'), ('square', 'square,\nno lick'), ('saccade', 'saccade'), ('control', 'control:\npad starts')]


def pos(t): return np.floor(np.asarray(t, float)[np.isfinite(t)] / DT).astype(int)


def lick_rate(task, n):
    i = pos(task['lick']); i = i[(i >= 0) & (i < n)]
    return np.bincount(i, minlength=n).astype(float) / DT


def traces(x, got, base):
    """mean time course at the matched events and at their moments"""
    ev = np.nanmean(f4.around(x, got['matched_events'], base), 0)
    at = np.nanmean([np.nanmean(f4.around(x, m, base), 0) for m in got['moments']], 0)
    return ev, at


def keep(got):
    return dict(raw=got['raw_matched'], extra=got['extra'], n=got['n'], n_matched=got['n_matched'], calibration=got.get('calibration', np.nan))


def analyse(name):
    D = bd.load(name); n = len(D['t']); task = D['task']
    y = np.nanmean(bd.fibre_mean(D['roi_raw'], D['fib']), 0)
    series = [mm.scaled(D['pad'], D['spont']), mm.scaled(D['paw'], D['spont'])]
    if task is not None:
        lick = lick_rate(task, n); series.append(mm.scaled(lick, D['good']))
    out = dict(name=name, mouse=D['mouse'])
    squares = D['stim_t'][D['stim_key'] == 'square']
    free = mm.positions(D['spont'], -2, 4)
    if task is not None:
        # hit and unrewarded miss, description
        hit = pos(task['on'][task['hit'] == 1]); miss = pos(task['on'][(task['hit'] == 0) & (task['rew_kind'] == 0)])
        for tag, ev in (('hit', hit), ('miss', miss)):
            ev = ev[(ev > 0) & (ev < n)]; ev = ev[D['good'][ev]]
            if len(ev) >= 3:
                out[tag] = dict(axon=np.nanmean(f4.around(y, ev, LICK_BASE), 0), lick=np.nanmean(f4.around(lick, ev), 0), n=len(ev),
                                change=float(np.nanmean(mm.change(y, ev, LICK_BASE, LICK_RESP))))
        # reward
        first = task['first_bout'][np.isfinite(task['first_bout']) & (task['rew_kind'] > 0)]
        spont = np.array([t for t in task['spont_bout'] if np.isfinite(t) and not np.any((squares > t - 10) & (squares < t + 3))])
        ev, pool = pos(first), pos(spont)
        ev = ev[(ev > 20) & (ev < n - 40)]; pool = pool[(pool > 20) & (pool < n - 40)]
        if len(ev) >= 3 and len(pool) >= 10:
            got = mm.compare(y, series, ev[D['good'][ev]], pool[D['good'][pool]], LICK_BASE, LICK_RESP)
            if got and 'extra' in got and got['n_matched'] >= 3:
                out['reward'] = keep(got)
                alt = mm.compare(y, series, ev[D['good'][ev]], pool[D['good'][pool]], ALT_BASE['reward'], LICK_RESP, calibrate=False)
                if alt and 'extra' in alt: out['reward']['alt'] = alt['extra']
                out['reward']['axon'] = traces(y, got, LICK_BASE); out['reward']['lick'] = traces(lick, got, None); out['reward']['pad'] = traces(series[0], got, None)
    # the square alone
    if len(squares):
        if task is not None:
            quiet = np.array([not np.any((task['lick'] >= t) & (task['lick'] < t + 5)) for t in task['on']])
            ev = pos(task['on'][quiet & (task['rew_kind'] == 0)])
        else:
            ev = pos(squares)
        ev = ev[(ev > 20) & (ev < n - 40)]; ev = ev[D['good'][ev]]
        if len(ev) >= 3 and len(free) >= 10:
            got = mm.compare(y, series, ev, free, LICK_BASE, LICK_RESP)
            if got and 'extra' in got and got['n_matched'] >= 3: out['square'] = keep(got)
    # saccades
    sac = pos(D['saccade']); sac = sac[(sac > 20) & (sac < n - 40)]
    clear = np.array([not np.any((D['stim_t'] >= i * DT - 12) & (D['stim_t'] <= i * DT + 3)) for i in sac], bool)
    ev = sac[clear & D['good'][sac]]
    if len(ev) >= 10:
        mask = D['spont'].copy()
        near = np.zeros(n, bool)
        for i in pos(D['saccade']):
            if 0 <= i < n: near[max(0, i - int(2 / DT)):i + int(2 / DT) + 1] = True
        pool = mm.positions(D['spont'], -2, 4); pool = pool[~near[pool]]
        if len(pool) >= 10:
            got = mm.compare(y, series, ev, pool, SAC_BASE, SAC_RESP)
            if got and 'extra' in got and got['n_matched'] >= 10:
                out['saccade'] = keep(got)
                alt = mm.compare(y, series, ev, pool, ALT_BASE['saccade'], SAC_RESP, calibrate=False)
                if alt and 'extra' in alt: out['saccade']['alt'] = alt['extra']
                out['saccade']['axon'] = traces(y, got, SAC_BASE); out['saccade']['pad'] = traces(series[0], got, None)
    if name == EXAMPLE:
        L = int(EXAMPLE_S / DT); on = pos(task['on']); hit = task['hit']; best, score = 0, -1
        for i0 in range(0, n - L, int(5 / DT)):
            m = (on >= i0) & (on < i0 + L)
            s = min(int((hit[m] == 1).sum()), 4) + 3 * min(int(((hit[m] == 0) & (task['rew_kind'][m] == 0)).sum()), 2)
            if s > score and D['good'][i0:i0 + L].all(): best, score = i0, s
        a, b = best * DT, (best + L) * DT
        cut = lambda v: v[(v >= a) & (v < b)] - a
        out['example'] = dict(t=np.arange(L) * DT, axon=np.nanmean(D['fib_det'][:, best:best + L], 0), pad=series[0][best:best + L], run=np.nan_to_num(D['run'][best:best + L]) > 0.5,
                              lick=cut(task['lick']), square=cut(task['on']), reward=cut(task['rew_t'][task['rew_kind'] > 0]), saccade=cut(D['saccade']))
    return out


# ------------------------------------------------------------------------------------------------ over recordings
def summary(res):
    ctrl = {r['name']: r['control'] for r in pickle.load(open(f4.SAVED, 'rb')) if 'control' in r}       # the same control as Figure 4
    for r in res:
        if r['name'] in ctrl: r['control'] = ctrl[r['name']]
    S = {}
    for key, _ in CATS:
        rs = [r for r in res if key in r]
        S[key] = dict(extra=f4.pooled([(r[key]['extra'], r['mouse']) for r in rs]), raw=f4.pooled([([r[key]['raw']], r['mouse']) for r in rs]), n=len(rs),
                      alt=f4.pooled([(r[key]['alt'], r['mouse']) for r in rs if 'alt' in r[key]]))
    both = [r for r in res if 'hit' in r and 'miss' in r]
    S['hitmiss'] = f4.pooled([([r['hit']['change'] - r['miss']['change']], r['mouse']) for r in both]); S['both'] = both
    return S


def write(res, S):
    with open(os.path.join(pc.OUT, 'Figure5_numbers.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['mouse', 'recording', 'comparison', 'events', 'events_matched', 'raw_change_pct', 'beyond_movement_pct', 'calibration_bias', 'beyond_movement_second_baseline'])
        for r in res:
            for key, _ in CATS[:3]:
                if key in r:
                    d = r[key]; w.writerow([r['mouse'], pc.label(r['name']), key, d['n'], d['n_matched'], '%.3f' % d['raw'], '%.3f' % d['extra'].mean(), '%.3f' % d['calibration'], '%.3f' % d['alt'].mean() if 'alt' in d else ''])
            for tag in ('hit', 'miss'):
                if tag in r: w.writerow([r['mouse'], pc.label(r['name']), tag, r[tag]['n'], '', '%.3f' % r[tag]['change']])
    lines = []
    for key, word in CATS:
        for m, s in S[key]['raw'].items():
            e = S[key]['extra'][m]
            alt = S[key]['alt'].get(m)
            lines.append('- %s, %s: raw %s; beyond movement %s (%d recording%s)%s.' % (word.replace('\n', ' ').capitalize(), m, f4.fmt(s), f4.fmt(e), e['n'], 's' if e['n'] > 1 else '',
                         '; with the second baseline %s' % f4.fmt(alt) if alt else ''))
    text = """# Figure 5. Reward, the square itself and saccades add little or nothing beyond movement

**a**, Three minutes of one lick-task recording (%s): axon signal, licks, squares (grey bands), rewards (triangles), saccades (ticks above), whisker-pad motion and
running (grey line below).  **b**, Hit against miss without reward, aligned to the square, with the lick rate (description: hits contain licking).
**c**, Rewarded lick bouts against spontaneous bouts with the same movement and licking.  **d**, Saccades against moments without a saccade and the same movement.
**e**, Each recording's raw change (open), what is left beyond movement (filled) and, for reward and saccades, the same with a second baseline (triangle:
mean per mouse); the last column is the control of Figure 4.

%s
- Hit minus miss, raw: %s.

Lick tasks are one mouse (RB24). Reward timing: 1.5 s after the first lick from 11-05; at the first lick on 11-04; on 10-28 to 10-30 the task script gives the pump at
square onset (to be confirmed). The saccade detector was checked on one recording. Depth movement of the brain is not measured.
""" % (pc.label(EXAMPLE), '\n'.join(lines), '; '.join('%s %s (%d recordings)' % (m, f4.fmt(v), v['n']) for m, v in S['hitmiss'].items()))
    open(os.path.join(pc.OUT, 'Figure5_legend.md'), 'w', encoding='utf-8').write(text)


# ------------------------------------------------------------------------------------------------ figure
def panel_example(fig, gs, E):
    sub = gs.subgridspec(3, 1, height_ratios=[2.4, 0.9, 1.0], hspace=0.08)
    ax = fig.add_subplot(sub[0]); axl = fig.add_subplot(sub[1]); axp = fig.add_subplot(sub[2])
    t = E['t']
    for a in (ax, axl, axp):
        for s in E['square']: a.axvspan(s, s + 3, color='#e3e3e3', lw=0, zorder=0)
        a.set_xlim(0, EXAMPLE_S); a.set_xticks([]); a.set_yticks([]); [q.set_visible(False) for q in a.spines.values()]
    ax.plot(t, E['axon'], color=MOUSE_C['RB24'], lw=0.9)
    top = np.nanmax(E['axon']); span = top - np.nanmin(E['axon'])
    ax.plot(E['saccade'], np.full(len(E['saccade']), top + 0.1 * span), '|', color=INK, ms=4, mew=0.6)
    ax.plot(E['reward'], np.full(len(E['reward']), top + 0.22 * span), 'v', color=INK, ms=3.5, mew=0)
    ax.plot([EXAMPLE_S * 1.006] * 2, [top - 10, top], color=INK, lw=1.2, clip_on=False)
    ax.annotate('10 %', xy=(EXAMPLE_S * 1.006, top - 5), xytext=(3, 0), textcoords='offset points', va='center', fontsize=6, annotation_clip=False)
    axl.vlines(E['lick'], 0, 1, color=INK, lw=0.25); axl.set_ylim(-0.1, 1.1)
    axp.plot(t, E['pad'], color=INK2, lw=0.6)
    base = np.nanmin(E['pad']) - 0.5
    axp.plot(t, np.where(E['run'], base, np.nan), color=INK, lw=2.2)
    for a, word in ((ax, 'axons'), (axl, 'licks'), (axp, 'pad motion\n(line: running)')):
        a.annotate(word, xy=(0, 0.5), xycoords='axes fraction', xytext=(-4, 0), textcoords='offset points', ha='right', va='center', fontsize=6)
    axp.plot([EXAMPLE_S - 30, EXAMPLE_S], [-0.08, -0.08], color=INK, lw=1.2, transform=axp.get_xaxis_transform(), clip_on=False)
    axp.annotate('30 s', xy=(EXAMPLE_S - 15, -0.1), xycoords=axp.get_xaxis_transform(), xytext=(0, -2), textcoords='offset points', ha='center', va='top', fontsize=6, annotation_clip=False)
    axp.annotate('grey band = square    triangle = reward    tick = saccade', xy=(0, -0.1), xycoords=axp.get_xaxis_transform(), xytext=(0, -2), textcoords='offset points', ha='left', va='top', fontsize=6, color=INK2, annotation_clip=False)
    return ax


def pair_panel(fig, gs, curves, labels, lower_label, xlim):
    """two time courses (black, grey) with their lower behaviour; curves = [(upper black, upper grey, lower black, lower grey)] per recording"""
    sub = gs.subgridspec(2, 1, height_ratios=[2, 1], hspace=0.12)
    a, b = fig.add_subplot(sub[0]), fig.add_subplot(sub[1])
    for ax, i in ((a, 0), (b, 2)):
        ax.axvline(0, color=INK2, lw=0.6, ls=(0, (3, 2)))
        if i == 0: ax.axhline(0, color=INK2, lw=0.4)
        for j, colour in ((1, '#9a9a9a'), (0, INK)):
            M = np.array([c[i + j] for c in curves]); m = np.nanmean(M, 0)
            if len(curves) > 1:
                se = np.nanstd(M, 0, ddof=1) / np.sqrt(len(curves)); ax.fill_between(T, m - se, m + se, color=colour, alpha=0.2, lw=0)
            ax.plot(T, m, color=colour, lw=1.3, label=labels[j])
        ax.set_xlim(*xlim)
    a.set_xticks([]); a.spines['bottom'].set_visible(False); b.set_ylabel(lower_label, labelpad=1)
    a.legend(loc='upper right', fontsize=5.5, handlelength=1.0, borderaxespad=0.0)
    return a, b


def figure(res):
    S = summary(res); pc.style()
    fig = plt.figure(figsize=(7.2, 7.0))
    ex = next(r for r in res if 'example' in r)
    top = fig.add_gridspec(1, 1, left=0.095, right=0.955, top=0.95, bottom=0.69)
    ax_a = panel_example(fig, top[0], ex['example'])
    mid = fig.add_gridspec(1, 3, left=0.075, right=0.985, top=0.575, bottom=0.37, wspace=0.36)
    hm = [(r['hit']['axon'], r['miss']['axon'], r['hit']['lick'], r['miss']['lick']) for r in S['both']]
    axb, axb2 = pair_panel(fig, mid[0], hm, ('hit', 'miss'), 'licks / s', (-3, 8))
    rw = [(r['reward']['axon'][0], r['reward']['axon'][1], r['reward']['lick'][0], r['reward']['lick'][1]) for r in res if 'reward' in r]
    axc, axc2 = pair_panel(fig, mid[1], rw, ('rewarded', 'spontaneous'), 'licks / s', (-3, 8))
    sc = [(r['saccade']['axon'][0], r['saccade']['axon'][1], r['saccade']['pad'][0], r['saccade']['pad'][1]) for r in res if 'saccade' in r]
    axd, axd2 = pair_panel(fig, mid[2], sc, ('saccade', 'no saccade'), 'pad (SD)', (-2, 4))
    axb.set_ylabel('axons (%)', labelpad=0); axc2.set_xlabel('s from bout onset', labelpad=1); axb2.set_xlabel('s from square onset', labelpad=1); axd2.set_xlabel('s from saccade', labelpad=1)
    # e
    bottom = fig.add_gridspec(1, 1, left=0.075, right=0.985, top=0.255, bottom=0.07)
    axe = fig.add_subplot(bottom[0]); axe.axhline(0, color=INK2, lw=0.6); rng = np.random.default_rng(2)
    for i, (key, _) in enumerate(CATS):
        for r in res:
            if key not in r: continue
            a, b = r[key]['raw'], r[key]['extra'].mean(); j = rng.uniform(-0.05, 0.05); c = MOUSE_C[r['mouse']]
            axe.plot([i - 0.2 + j, i + 0.08 + j], [a, b], color=c, lw=0.5, alpha=0.4)
            axe.plot(i - 0.2 + j, a, 'o', ms=2.8, mfc='white', mec=c, mew=0.7); axe.plot(i + 0.08 + j, b, 'o', ms=2.8, color=c, mew=0)
        for k, (m, s) in enumerate(S[key]['alt'].items()):
            axe.plot(i + 0.24 + 0.07 * k + 0.035, s['mean'], '^', ms=3.6, color=MOUSE_C[m], mec=INK, mew=0.5, zorder=4)
        for k, (m, s) in enumerate(S[key]['extra'].items()):
            at = i + 0.24 + 0.07 * k
            if np.isfinite(s['lo']): axe.plot([at, at], [s['lo'], s['hi']], color=MOUSE_C[m], lw=1.1)
            axe.plot(at, s['mean'], 'D', ms=3.6, color=MOUSE_C[m], mec='white', mew=0.4)
    axe.set_xticks(range(len(CATS))); axe.set_xticklabels([w for _, w in CATS]); axe.set_xlim(-0.45, len(CATS) - 0.45); axe.set_ylabel('axon change (%)', labelpad=1)
    axe.annotate('open: raw   filled: beyond movement   diamond: mouse mean of filled   triangle: mean, second baseline', xy=(0.99, 0.99), xycoords='axes fraction', ha='right', va='top', fontsize=5.5, color=INK2)
    lo, hi = axe.get_ylim(); axe.set_ylim(lo, hi + 0.14 * (hi - lo))
    # titles: the answers
    def state(key, m='RB24'):
        s = S[key]['extra'].get(m)
        if s is None or not np.isfinite(s['lo']): return 'unclear'
        return 'above zero' if s['lo'] > 0 else ('below zero' if s['hi'] < 0 else 'nothing clear')
    pc.title(ax_a, 'Licks, rewards and saccades along the axon signal  (%s)' % pc.label(ex['name']))
    h = S['hitmiss'].get('RB24')
    word = 'Hit and miss alike' if h is None or abs(h['mean']) < 0.5 else ('Hits above misses' if h['lo'] > 0 else 'Hits a bit higher, unsure')
    pc.title(axb, word, None if h is None else 'raw %+.1f %%, hits include licking' % h['mean'])
    axb.legend(loc='lower left', fontsize=5.5, handlelength=1.0, borderaxespad=0.0)
    def verdict(key, name):
        e, q = S[key]['extra'].get('RB24'), S[key]['alt'].get('RB24')
        if e is None: return '%s: unclear' % name
        first, second = state(key) == 'above zero', bool(q and q['lo'] > 0)
        if first and second and e['mean'] >= 1.0: return 'A rise with %s' % name.lower()
        if first and second: return 'Very small rise'
        if first or second: return 'Depends on baseline'
        return 'No sign of %s' % name.lower()
    pc.title(axc, verdict('reward', 'Reward'), '%d recordings: %+.1f %% left' % (len(rw), S['reward']['extra']['RB24']['mean']))
    pc.title(axd, verdict('saccade', 'Saccades'), '%d recordings: %+.1f %% left' % (len(sc), S['saccade']['extra']['RB24']['mean']))
    ctl = S['control']['extra'].get('RB24')
    biggest = max(abs(S[k]['extra']['RB24']['mean']) for k in ('reward', 'square', 'saccade'))
    fig.text(0.075, 0.287, ('Under %.0f %% is left, less than the control leaves when there is nothing to find (%+.1f %%)' % (np.ceil(biggest), ctl['mean'])) if ctl and biggest < ctl['mean']
             else 'What is left beyond movement, against the control', fontsize=7.5, fontweight='bold')
    pc.mouse_legend(fig, 0.652, [m for m in MICE if any(r['mouse'] == m for r in res)])
    for x, yy, ch in ((0.012, 0.965, 'a'), (0.012, 0.61, 'b'), (0.34, 0.61, 'c'), (0.67, 0.61, 'd'), (0.012, 0.287, 'e')):
        fig.text(x, yy, ch, fontsize=10, fontweight='bold', va='bottom')
    pc.save(fig, 'Figure5_events')
    write(res, S)
    for key, _ in CATS:
        print('%-8s raw %s | beyond %s' % (key, {m: f4.fmt(v) for m, v in S[key]['raw'].items()}, {m: '%s n%d' % (f4.fmt(v), v['n']) for m, v in S[key]['extra'].items()}))
    print('hit - miss raw', {m: '%s n%d' % (f4.fmt(v), v['n']) for m, v in S['hitmiss'].items()})
    for key in ('reward', 'square', 'saccade'):
        rs = [r for r in res if key in r]
        print(key, 'events matched %d of %d, calibration bias %s' % (sum(r[key]['n_matched'] for r in rs), sum(r[key]['n'] for r in rs), np.round([r[key]['calibration'] for r in rs], 1)))


def main():
    if sys.argv[1:] == ['figure']: figure(pickle.load(open(SAVED, 'rb'))); return
    res = [analyse(n) for n in bd.ensure()]
    pickle.dump(res, open(SAVED, 'wb'))
    figure(res)


if __name__ == '__main__':
    main()
