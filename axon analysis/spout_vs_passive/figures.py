"""Figures of the spout / no-spout comparison  (axon analysis/spout_vs_passive)

    miniforge3/python.exe -B figures.py            needs measures.py, compare.py and extras.py run first  ->  plots/spout_vs_passive/

1  Figure1_activity_behaviour   recording by recording: shared axon fluctuation, events per minute (QC pipeline), what the mouse was doing
2  Figure2_coupling             does the signal follow behaviour differently?  (R2, r with pupil / running, square response)
3  Figure3_ratios               same-day contrasts: ratio no spout / spout, raw, matched on behaviour, regression
4  Figure4_by_state             activity in the SAME behavioural state, recording by recording
Design (user's rule): one question per panel with the answer as its title, one row per quantity, recordings in the same order in every row.
Colour: reference palette slots blue / orange / aqua + marker shape as second code (the palette validator needs node, which is not installed here).
Z: is only read.
"""
import os, sys, csv, pickle
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); AX = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(AX, 'paper'))
import paper_common as pc
import compare as cp, measures as M, groups
import sets as SS

OUT = os.path.join(AX, 'plots', 'spout_vs_passive'); os.makedirs(OUT, exist_ok=True)
RES = os.path.join(HERE, 'results')
INK, INK2, GRID = pc.INK, pc.INK2, pc.GRID_C
STYLE = {'task': dict(c='#257de0', m='o', label='spout, lick task'), 'passive': dict(c='#f47230', m='s', label='no spout, passive square'),
         'visual': dict(c='#00b894', m='D', label='no spout, visual stimuli')}
DB = os.path.join(SS.DB)


def label(name):
    d = groups.date(name); return '%s-%s %s:%s' % (d[2:4], d[4:6], name.split('_')[-1][:2], name.split('_')[-1][2:])


def save(fig, stem):
    fig.savefig(os.path.join(OUT, stem + '.png'), dpi=250); fig.savefig(os.path.join(OUT, stem + '.pdf')); plt.close(fig); print('written', os.path.join(OUT, stem + '.png'))


def qc_table():
    rows = {r['session']: r for r in csv.DictReader(open(os.path.join(DB, 'sessions.csv'), encoding='utf-8'))}
    return rows


# ------------------------------------------------------------------------------------------------ numbers
def rec_activity(rec, n_boot=1000, seed=3):
    rng = np.random.default_rng(seed); one = [(rec, rec.c0, np.ones(rec.nw))]
    v = cp.sq(cp.group_cov(one)); bs = [cp.sq(cp.group_cov([(rec,) + rec.draw(rng)])) for _ in range(n_boot)]
    return v, *np.nanpercentile(bs, [2.5, 97.5])


def beh_mean(rec, k):
    x = rec.beh[k]; return float(np.nanmean(x)) if np.isfinite(x).any() else np.nan


def rec_state_activity(rec, s, n_boot=500, seed=5):
    m = rec.state == s
    if m.sum() < cp.MIN_STRATUM: return np.nan, np.nan, np.nan, int(m.sum())
    rng = np.random.default_rng(seed); sel = lambda r: r.state == s
    v = cp.sq(cp.group_cov([(rec, rec.c0, np.ones(rec.nw))], sel))
    bs = [cp.sq(cp.group_cov([(rec,) + rec.draw(rng)], sel)) for _ in range(n_boot)]
    return v, *np.nanpercentile(bs, [2.5, 97.5]), int(m.sum())


# ------------------------------------------------------------------------------------------------ strips
class Strip:
    """recordings along x in time order, grouped by day; rows added one by one"""
    def __init__(self, names, conds, n_rows, height_per_row=1.25, width=7.4, top=1.35):
        self.names, self.conds = names, conds; self.x = np.arange(len(names), dtype=float)
        days = [groups.date(n) for n in names]; self.days = days
        self.fig, self.axes = plt.subplots(n_rows, 1, figsize=(width, top + height_per_row * n_rows), sharex=True)
        self.axes = np.atleast_1d(self.axes)
        pc.style()
        self.fig.subplots_adjust(left=0.1, right=0.985, top=1 - top / (top + height_per_row * n_rows), bottom=0.095, hspace=0.62)
        # day bands
        edges = [0] + [i for i in range(1, len(days)) if days[i] != days[i - 1]] + [len(days)]
        for ax in self.axes:
            for k in range(len(edges) - 1):
                if k % 2 == 0: ax.axvspan(edges[k] - 0.5, edges[k + 1] - 0.5, color='#f3f3f3', lw=0, zorder=0)
            ax.set_xlim(-0.6, len(names) - 0.4)
        self.edges = edges

    def dots(self, ax, vals, lo=None, hi=None, hollow=None, size=4.2):
        for i, (n, c) in enumerate(zip(self.names, self.conds)):
            v = vals[i]
            if not np.isfinite(v): continue
            st = STYLE[c]
            if lo is not None and np.isfinite(lo[i]): ax.plot([i, i], [lo[i], hi[i]], color=st['c'], lw=1.0, zorder=2, solid_capstyle='round')
            ax.plot(i, v, st['m'], ms=size, color=st['c'], mec='white', mew=0.6, zorder=3)
        if hollow is not None:
            for i, (n, c) in enumerate(zip(self.names, self.conds)):
                if np.isfinite(hollow[i]): ax.plot(i, hollow[i], STYLE[c]['m'], ms=size, mfc='none', mec=STYLE[c]['c'], mew=0.8, zorder=2)

    def finish(self, title, sub, stem, legend_extra=()):
        ax = self.axes[-1]
        ax.set_xticks(self.x); ax.set_xticklabels([n.split('_')[-1][:2] + ':' + n.split('_')[-1][2:] for n in self.names], rotation=90, fontsize=5.8)
        for k in range(len(self.edges) - 1):
            mid = (self.edges[k] + self.edges[k + 1] - 1) / 2; d = self.days[self.edges[k]]
            ax.annotate('%s-%s' % (d[2:4], d[4:6]), xy=(mid, 0), xycoords=('data', 'axes fraction'), xytext=(0, -33), textcoords='offset points', ha='center', fontsize=7, fontweight='bold', color=INK)
        h = [plt.Line2D([], [], marker=s['m'], color=s['c'], mec='white', ms=5.5, lw=0, label=s['label']) for s in STYLE.values()] + list(legend_extra)
        H = self.fig.get_size_inches()[1]
        self.fig.text(0.01, 1 - 0.07 / H, title, fontsize=9, fontweight='bold', va='top', ha='left')
        for j, line in enumerate(sub if isinstance(sub, (list, tuple)) else [sub]):
            self.fig.text(0.01, 1 - (0.27 + 0.13 * j) / H, line, fontsize=6.3, color=INK2, va='top', ha='left')
        self.fig.legend(handles=h, loc='upper center', bbox_to_anchor=(0.55, 1 - 0.85 / H), ncol=len(h), handletextpad=0.3, columnspacing=1.4)
        save(self.fig, stem)


def row_title(ax, text):
    ax.set_title(text, loc='left', fontsize=7.4, fontweight='bold', pad=3)


def tidy(ax, ylab, ylim=None, zero=False):
    ax.set_ylabel(ylab); ax.grid(axis='y', color=GRID, lw=0.5, zorder=0)
    if ylim: ax.set_ylim(*ylim)
    if zero: ax.axhline(0, color=INK2, lw=0.5, zorder=1)


def load_all():
    top = cp.load_recs(10.0, 'free', 'top'); allf = cp.load_recs(10.0, 'free', 'all')
    names = [r['name'] for r in groups.table() if r['name'] in top]
    conds = [top[n].cond for n in names]
    return top, allf, names, conds


def fig1(top, allf, names, conds):
    S = Strip(names, conds, 6, height_per_row=1.2); ax = S.axes
    act = np.array([rec_activity(top[n]) for n in names]); allv = np.array([cp.sq(allf[n].c0.mean()) if n in allf else np.nan for n in names])
    # row 1
    S.dots(ax[0], act[:, 0], act[:, 1], act[:, 2], hollow=allv)
    row_title(ax[0], 'A  Shared axon fluctuation differs more between days than between spout and no spout')
    tidy(ax[0], 'shared SD,\n% of brightness', (0, None))
    # row 2: QC pipeline
    q = qc_table(); bumps = np.array([float(q[n]['bumps_per_min']) if q.get(n, {}).get('bumps_per_min') else np.nan for n in names])
    S.dots(ax[1], bumps); row_title(ax[1], 'B  An independent measure (events per minute, QC pipeline, whole recording) shows the same day pattern')
    tidy(ax[1], 'events / min', (0, None))
    # rows 3-6 behaviour in the windows used for A
    specs = [('run', 'C  Running (forepaw video): the early no-spout recordings rest more; from 11-06 recordings run 76-100 % of the time', 'share of time', (0, 1.05)),
             ('moving', 'D  Face movement: the same split (before 11-06 the face is sometimes still, after it almost never)', 'share of time', (0, 1.05)),
             ('pupil', 'E  Pupil diameter (camera pixels; the passive 11-06 recording has the largest)', 'pixels', None),
             ('whisk', 'F  Whisking index (ln)', 'ln index', None)]
    for a, (k, t, yl, lim) in zip(ax[2:], specs):
        S.dots(a, np.array([beh_mean(top[n], k) for n in names])); row_title(a, t); tidy(a, yl, lim)
    extra = [plt.Line2D([], [], marker='o', mfc='none', mec=INK2, color='none', ms=5, label='hollow in A: every fibre instead of the best 8')]
    S.finish('Overall activity and behaviour, recording by recording (RB24, from 2026-10-30)',
             ['Filled dots = best 8 fibres (chosen on the other half of the recording); bars = 95 % interval from resampling windows and fibres, NOT recording-to-recording differences.',
              'Stimulus-free 10 s windows only (the waits between squares / grey).  Behaviour averaged over the same windows.',
              '1408 (11-12): behaviour not usable (camera frames lost).  1640 (11-04) and 1555 (11-06): under 10 stimulus-free windows, left out.'],
             'Figure1_activity_behaviour', extra)
    return act


def fig2(top, names, conds):
    ex = {r['name']: r for r in pickle.load(open(os.path.join(RES, 'extras.pkl'), 'rb'))}
    S = Strip(names, conds, 4, height_per_row=1.35); ax = S.axes
    g = lambda k: np.array([ex[n][k] for n in names], float)
    S.dots(ax[0], g('cv_r2')); S.dots(ax[0], g('cv_r2_free'), size=2.6)
    row_title(ax[0], 'A  How much of the axon signal behaviour predicts is set mostly by the day (early no-spout recordings are at the top of the task range)'); tidy(ax[0], 'cross-validated R$^2$', (-0.1, 0.8), zero=True)
    S.dots(ax[1], g('r_pupil')); row_title(ax[1], 'B  Correlation with pupil diameter'); tidy(ax[1], 'r (best lag)', (-0.4, 1.0), zero=True)
    S.dots(ax[2], g('r_run')); row_title(ax[2], 'C  Correlation with running'); tidy(ax[2], 'r (best lag)', (-0.4, 1.0), zero=True)
    S.dots(ax[3], g('sq_resp'), g('sq_lo'), g('sq_hi')); row_title(ax[3], 'D  Squares without a lick: about 0 for passive and late task recordings; the few early task ones (n = 9, 14) dip, a selected set')
    tidy(ax[3], '% of brightness,\n0-3 s after minus before', None, zero=True)
    for i, n in enumerate(names):
        if np.isfinite(ex[n]['sq_resp']): ax[3].annotate('n=%d' % ex[n]['sq_n'], (i, ex[n]['sq_hi']), xytext=(0, 3), textcoords='offset points', ha='center', fontsize=5, color=INK2)
    extra = [plt.Line2D([], [], marker='o', color=INK2, ms=2.6, lw=0, label='small dot in A: waits only')]
    S.finish('Does the axon signal follow behaviour differently, or answer the square differently?',
             ['A, B, C: population trace of all fibres against behaviour, all usable time (A also waits only).  Missing dot = behaviour not usable (1408) or fewer than 5 squares without a lick.',
              'D: early task squares are nearly always followed by a lick within 3 s, so the squares left are the misses, probably not representative.'],
             'Figure2_coupling', extra)


def fig3(results):
    rows = [('same day', '2026-11-04'), ('same day', '2026-11-05'), ('same day', '2026-11-06'), ('regime', 'early'), ('regime', 'late'), ('passive square only', 'early'), ('passive square only', 'late')]
    names = {('same day', '2026-11-04'): '11-04 same day', ('same day', '2026-11-05'): '11-05 same day', ('same day', '2026-11-06'): '11-06 same day',
             ('regime', 'early'): 'all early days\n(<= 11-05)', ('regime', 'late'): 'all late days\n(>= 11-06)', ('passive square only', 'early'): 'passive square only,\nearly days', ('passive square only', 'late'): 'passive square only,\nlate days'}
    pc.style()
    fig, axes = plt.subplots(1, 2, figsize=(7.6, 4.3), sharey=True); fig.subplots_adjust(left=0.2, right=0.985, top=0.74, bottom=0.14, wspace=0.07)
    for ax, key, ttl in zip(axes, ('top8_free', 'all_free'), ('Best 8 fibres (primary)', 'Every fibre')):
        R = {(r['kind'], r['label']): r for r in results if r['setting'] == key}
        for i, row in enumerate(rows):
            y = len(rows) - 1 - i; r = R.get(row)
            if r is None: continue
            if np.isfinite(r['raw_loo'][0]): ax.plot(r['raw_loo'], [y + 0.28] * 2, color='#cfcfcf', lw=3.2, solid_capstyle='butt', zorder=1)
            untestable = []
            same_set = r['K_b'] == r['K'] and r['N_b'] == r['N']
            for dy, k, col, mk, nm in ((0.0, 'raw', INK, 'o', 'raw'), (-0.13, 'rawb', INK, 'o', 'raw, with behaviour'), (-0.26, 'match', '#6a4ce2', 's', 'matched on state'), (-0.39, 'reg', '#f2a600', 'D', 'regression')):
                if k == 'rawb' and (same_set or not np.isfinite(r['rawb'])): continue
                sup = r.get('support_' + k, 1.0) if k not in ('raw', 'rawb') else 1.0
                if not np.isfinite(r[k]) or sup < cp.SUPPORT_MIN:
                    if k not in ('raw', 'rawb'): untestable.append((k, sup if np.isfinite(sup) else 0.0))
                    continue
                ax.plot([r[k + '_lo'], r[k + '_hi']], [y + dy] * 2, color=col, lw=1.2, zorder=2)
                ax.plot(r[k], y + dy, mk, ms=4.2, color=col if k != 'rawb' else 'white', mec=col if k == 'rawb' else 'white', mew=0.9 if k == 'rawb' else 0.5, zorder=3)
            if len(untestable) == 2: ax.annotate('behaviour adjustment not possible: the two contexts overlap in %.0f %% / %.0f %% of windows' % (100 * untestable[0][1], 100 * untestable[1][1]), (0.115, y - 0.34), fontsize=5.2, color=INK2, va='center')
            elif untestable: ax.annotate('%s not possible (%.0f %% overlap)' % ({'match': 'state matching', 'reg': 'regression'}[untestable[0][0]], 100 * untestable[0][1]), (0.115, y - 0.5), fontsize=5.2, color=INK2, va='center')
        ax.axvline(1, color=INK2, lw=0.7, zorder=0); ax.set_xscale('log'); ax.set_xlim(0.1, 8); ax.set_xticks([0.125, 0.25, 0.5, 1, 2, 4]); ax.set_xticklabels(['1/8', '1/4', '1/2', '1', '2', '4'])
        ax.set_yticks(range(len(rows))); ax.set_yticklabels([names[r] for r in rows][::-1], fontsize=6.6); ax.set_ylim(-0.75, len(rows) - 0.25)
        ax.set_title(ttl, loc='left', fontsize=7.4, fontweight='bold'); ax.grid(axis='x', color=GRID, lw=0.5, zorder=0)
        ax.set_xlabel('no spout / spout  (shared axon fluctuation)')
        ax.spines['left'].set_visible(False); ax.tick_params(axis='y', length=0)
    h = [plt.Line2D([], [], marker='o', color=INK, ms=4.5, lw=1.2, label='raw'), plt.Line2D([], [], marker='s', color='#6a4ce2', ms=4.5, lw=1.2, label='same behavioural state'),
         plt.Line2D([], [], marker='D', color='#f2a600', ms=4.5, lw=1.2, label='regression on run / face / whisk / pupil'), plt.Line2D([], [], marker='o', mfc='white', mec=INK, color=INK, ms=4.5, lw=1.2, label='raw, only recordings with behaviour'), plt.Line2D([], [], color='#cfcfcf', lw=3.2, label='raw, leaving one recording out')]
    fig.legend(handles=h, loc='upper center', bbox_to_anchor=(0.55, 0.855), ncol=3, handletextpad=0.4, columnspacing=1.2)
    fig.text(0.01, 0.985, 'Is a no-spout recording different from a spout one, and does behaviour account for it?', fontsize=9, fontweight='bold', va='top')
    fig.text(0.01, 0.945, 'Not on any single day: every same-day interval includes 1 (1 = no difference), but the intervals are wide (one or two recordings per side).', fontsize=6.3, color=INK2, va='top')
    fig.text(0.01, 0.917, 'The one raw interval that excludes 1 (passive square only, late days) contains the 11-12 recording, which has no behaviour data.', fontsize=6.3, color=INK2, va='top')
    fig.text(0.01, 0.89, 'Without that recording (hollow circle, the same recordings the adjustments use) the interval includes 1 as well.', fontsize=6.3, color=INK2, va='top')
    h = [plt.Line2D([], [], marker='o', color=INK, ms=4.5, lw=1.2, label='raw'), plt.Line2D([], [], marker='s', color='#6a4ce2', ms=4.5, lw=1.2, label='same behavioural state'),
         plt.Line2D([], [], marker='D', color='#f2a600', ms=4.5, lw=1.2, label='regression on run / face / whisk / pupil'), plt.Line2D([], [], marker='o', mfc='white', mec=INK, color=INK, ms=4.5, lw=1.2, label='raw, only recordings with behaviour'), plt.Line2D([], [], color='#cfcfcf', lw=3.2, label='raw, leaving one recording out')]
    fig.legend(handles=h, loc='upper center', bbox_to_anchor=(0.55, 0.855), ncol=3, handletextpad=0.4, columnspacing=1.2)
    fig.text(0.01, 0.985, 'Is a no-spout recording different from a spout one, and does behaviour account for it?', fontsize=9, fontweight='bold', va='top')
    fig.text(0.01, 0.945, 'Not on any single day: every same-day interval includes 1 (1 = no difference), but the intervals are wide (one or two recordings per side).', fontsize=6.3, color=INK2, va='top')
    fig.text(0.01, 0.915, 'The one raw interval that excludes 1 (passive square, late days) includes the 11-12 recording, which has no behaviour data data; with only recordings that have behaviour it includes 1 too (hollow circle).', fontsize=6.3, color=INK2, va='top')
    save(fig, 'Figure3_ratios')


def fig4(top):
    states = cp.STATES; pc.style()
    fig, axes = plt.subplots(1, 2, figsize=(7.6, 4.0), sharey=True); fig.subplots_adjust(left=0.085, right=0.985, top=0.74, bottom=0.14, wspace=0.08)
    for ax, reg, ttl in zip(axes, ('early', 'late'), ('Early days (<= 11-05): no-spout recordings overlap the spout ones', 'Late days (>= 11-06): only the running state can be compared')):
        recs = sorted([r for r in top.values() if r.regime == reg and r.has_beh], key=lambda r: r.name)
        for s_i in range(4):
            here = []
            for r in recs:
                v, lo, hi, n = rec_state_activity(r, s_i)
                if np.isfinite(v): here.append((r, v, lo, hi, n))
            k = len(here)
            for q, (r, v, lo, hi, n) in enumerate(here):
                x = s_i + (q - (k - 1) / 2) * 0.115; st = STYLE[r.cond]
                ax.plot([x, x], [lo, hi], color=st['c'], lw=0.9, alpha=0.55, zorder=2, solid_capstyle='round')
                ax.plot(x, v, st['m'], ms=4.4, color=st['c'], mec='white', mew=0.5, zorder=3)
                if r.cond != 'task' or n < 10:
                    ax.annotate('%s  n=%d' % (label(r.name)[:5] if r.cond != 'task' else '', n) if r.cond != 'task' else 'n=%d' % n, (x, v), xytext=(0, 5.5 if r.cond != 'task' else -8), textcoords='offset points', rotation=90 if r.cond != 'task' else 0, fontsize=4.8, color=INK2, ha='center', va='bottom' if r.cond != 'task' else 'top')
        ax.set_xticks(range(4)); ax.set_xticklabels(['rest\n(still, face\nquiet)', 'face only\n(not running)', 'mixed\n(10-90 % run)', 'running\n(>= 90 %)'], fontsize=6.2)
        ax.set_xlim(-0.5, 3.5); ax.set_ylim(0, 13); ax.grid(axis='y', color=GRID, lw=0.5, zorder=0); ax.set_title(ttl, loc='left', fontsize=7.4, fontweight='bold', pad=4)
    axes[0].set_ylabel('shared axon fluctuation,\n% of brightness (best 8 fibres)')
    h = [plt.Line2D([], [], marker=s['m'], color=s['c'], mec='white', ms=5.5, lw=0, label=s['label']) for s in STYLE.values()]
    fig.legend(handles=h, loc='upper center', bbox_to_anchor=(0.5, 0.865), ncol=3, handletextpad=0.3, columnspacing=1.6)
    fig.text(0.01, 0.985, 'Activity in the same behavioural state, one dot per recording', fontsize=9, fontweight='bold', va='top')
    fig.text(0.01, 0.94, 'A recording appears in a state only where it has >= 4 stimulus-free 10 s windows there (n = windows, shown for no-spout dots and for small counts).', fontsize=6.3, color=INK2, va='top')
    fig.text(0.01, 0.91, 'Bars: 95 % interval within the recording.  Dots in one state are side by side in time order of the recording.  Rest: only one spout recording (11-05 15:20, 5 windows) has enough windows.', fontsize=6.3, color=INK2, va='top')
    save(fig, 'Figure4_by_state')


if __name__ == '__main__':
    top, allf, names, conds = load_all()
    results = pickle.load(open(os.path.join(RES, 'compare.pkl'), 'rb'))
    act = fig1(top, allf, names, conds)
    fig2(top, names, conds)
    fig3(results)
    fig4(top)
    with open(os.path.join(OUT, 'recording_table.csv'), 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f); w.writerow(['recording', 'condition', 'regime', 'windows', 'fibres', 'activity_top8_pct', 'lo', 'hi', 'activity_allfibres_pct', 'run', 'moving', 'whisk', 'pupil_px'])
        for n, a in zip(names, act):
            r = top[n]; w.writerow([n, r.cond, r.regime, r.nw, r.nf, *['%.3f' % x for x in a], '%.3f' % cp.sq(allf[n].c0.mean()) if n in allf else '', *['%.3f' % beh_mean(r, k) for k in ('run', 'moving', 'whisk', 'pupil')]])
