"""Bar-plot version of the spout / no spout figures  (axon analysis/spout_vs_passive)

    miniforge3/python.exe -B figures_bars.py            needs compare.py and extras.py run first  ->  plots/spout_vs_passive/

Page 1  One bar per recording, grouped by day, five rows, each row one question with its answer as the title:
        A  activity (shared axon fluctuation, best 8 fibres, waits between stimuli)
        B  activity while RUNNING only: the same behaviour in every recording
        C  how much of the time the mouse ran
        D  pupil diameter
        E  how well behaviour predicts the axon signal (cross-validated R2)
Page 2  The ratios no spout / spout per same day, as bars: as recorded and after matching behaviour.
Chosen by the user from three mock-ups (2026-12-09) after the strip / forest layouts (old_layouts/) were called confusing.
Z: is only read.
"""
import os, sys, pickle
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import figures as F, compare as cp, groups
import paper_common as pc

INK, INK2, GRID, STYLE = F.INK, F.INK2, F.GRID, F.STYLE
RES = F.RES; OUT = F.OUT
RUNNING = 3


def positions(names):
    pos, x, prev = [], 0.0, None
    for n in names:
        d = groups.date(n)
        if prev is not None and d != prev: x += 0.7
        pos.append(x); x += 1.0; prev = d
    return np.array(pos)


def bars(ax, pos, vals, conds, lo=None, hi=None, w=0.8):
    for i, (x, v, c) in enumerate(zip(pos, vals, conds)):
        if not np.isfinite(v): continue
        ax.bar(x, v, width=w, color=STYLE[c]['c'], zorder=2, linewidth=0)
        if lo is not None and np.isfinite(lo[i]): ax.plot([x, x], [max(lo[i], 0), hi[i]], color=INK, lw=0.8, zorder=3, solid_capstyle='butt')


def note_missing(ax, pos, vals, names, texts, y):
    for i, (x, v) in enumerate(zip(pos, vals)):
        if not np.isfinite(v) and names[i] in texts: ax.annotate(texts[names[i]], (x, y), rotation=90, fontsize=5.2, color=INK2, ha='center', va='bottom')


def page1(top, allf, names, conds, ex):
    pc.style(); pos = positions(names); n_rows = 5
    fig, axes = plt.subplots(n_rows, 1, figsize=(7.4, 1.35 * n_rows + 1.25), sharex=True)
    fig.subplots_adjust(left=0.1, right=0.985, top=1 - 1.25 / (1.35 * n_rows + 1.25), bottom=0.075, hspace=0.75)
    act = np.array([F.rec_activity(top[n]) for n in names])
    runv = np.array([F.rec_state_activity(top[n], RUNNING) for n in names])             # value, lo, hi, n windows
    run_share = np.array([F.beh_mean(top[n], 'run') for n in names]); pupil = np.array([F.beh_mean(top[n], 'pupil') for n in names])
    r2 = np.array([ex[n]['cv_r2'] for n in names], float)
    print('activity while running (best 8):')
    for n, v in zip(names, runv): print('  %s %-8s %s' % (F.label(n), top[n].cond, ('%.2f [%.2f, %.2f] n=%d' % tuple(v)) if np.isfinite(v[0]) else 'n=%d (< %d windows)' % (v[3], cp.MIN_STRATUM)))
    # A
    ax = axes[0]; bars(ax, pos, act[:, 0], conds, act[:, 1], act[:, 2]); ax.set_ylim(0, 7)
    F.row_title(ax, 'A  Activity differs more between days than between spout and no spout'); ax.set_ylabel('shared axon fluctuation,\n% of brightness')
    # B
    ax = axes[1]; bars(ax, pos, runv[:, 0], conds, runv[:, 1], runv[:, 2]); ax.set_ylim(0, 7)
    F.row_title(ax, 'B  While running (the same behaviour) the no-spout bars are alike or somewhat lower than spout bars of the same day')
    ax.set_ylabel('activity while\nrunning, %')
    note_missing(ax, pos, runv[:, 0], names, {'AnimalRB24_261104_1651': 'never ran', 'AnimalRB24_261112_1408': 'no behaviour'}, 0.2)
    # C
    ax = axes[2]; bars(ax, pos, run_share, conds); ax.set_ylim(0, 1.05)
    F.row_title(ax, 'C  Running: the early no-spout recordings rest more; from 11-06 every recording runs 76-100 % of the time'); ax.set_ylabel('share of time running')
    note_missing(ax, pos, run_share, names, {'AnimalRB24_261112_1408': 'no behaviour'}, 0.03)
    # D
    ax = axes[3]; bars(ax, pos, pupil, conds); ax.set_ylim(0, 62)
    F.row_title(ax, 'D  Pupil: both passive-square recordings are larger than every task recording, the visual-stimulus ones smaller'); ax.set_ylabel('pupil diameter,\ncamera pixels')
    note_missing(ax, pos, pupil, names, {'AnimalRB24_261112_1408': 'no behaviour'}, 1.0)
    # E
    ax = axes[4]; bars(ax, pos, r2, conds); ax.set_ylim(-0.05, 0.8)
    F.row_title(ax, 'E  How well behaviour predicts the axons is set by the day (about 0 on 11-06 whatever the context)'); ax.set_ylabel('R$^2$ of behaviour\nmodel (cross-validated)')
    ax.axhline(0, color=INK2, lw=0.5, zorder=1)
    note_missing(ax, pos, r2, names, {'AnimalRB24_261112_1408': 'no behaviour'}, 0.02)
    for ax in axes:
        ax.grid(axis='y', color=GRID, lw=0.5, zorder=0); ax.set_axisbelow(True); ax.set_xlim(pos[0] - 0.7, pos[-1] + 0.7)
    ax = axes[-1]; ax.set_xticks(pos); ax.set_xticklabels([n.split('_')[-1][:2] + ':' + n.split('_')[-1][2:] for n in names], rotation=90, fontsize=5.8)
    days = [groups.date(n) for n in names]
    for d in sorted(set(days)):
        xs = pos[[i for i, dd in enumerate(days) if dd == d]]
        ax.annotate('%s-%s' % (d[2:4], d[4:6]), xy=((xs.min() + xs.max()) / 2, 0), xycoords=('data', 'axes fraction'), xytext=(0, -33), textcoords='offset points', ha='center', fontsize=7, fontweight='bold', color=INK)
    h = [plt.Rectangle((0, 0), 1, 1, color=s['c'], label=s['label']) for s in STYLE.values()]
    H = fig.get_size_inches()[1]
    fig.text(0.01, 1 - 0.07 / H, 'Spout vs no spout: overall activity and behaviour, one bar per recording (RB24, from 2026-10-30)', fontsize=9, fontweight='bold', va='top')
    fig.text(0.01, 1 - 0.28 / H, 'Black lines = 95 % interval from resampling windows and fibres (not recording-to-recording differences).  A, B: best 8 fibres, stimulus-free 10 s windows.', fontsize=6.3, color=INK2, va='top')
    fig.text(0.01, 1 - 0.41 / H, 'B shows a recording only where it has at least 4 running windows.  11-12 14:08: behaviour lost.  Two short recordings (11-04 16:40, 11-06 15:55) are left out: under 10 windows.', fontsize=6.3, color=INK2, va='top')
    fig.legend(handles=h, loc='upper center', bbox_to_anchor=(0.55, 1 - 0.62 / H), ncol=3, handlelength=1.1, handletextpad=0.5, columnspacing=1.6)
    F.save(fig, 'Figure1_bars_per_recording')
    return runv


def page2(results):
    rows = [('same day', '2026-11-05', '11-05\nspout 2, no spout 1'), ('same day', '2026-11-06', '11-06\nspout 1, no spout 2'), ('regime', 'early', 'all early days\n(<= 11-05)'), ('regime', 'late', 'all late days\n(>= 11-06)')]
    R = {(r['kind'], r['label']): r for r in results if r['setting'] == 'top8_free'}
    pc.style(); fig, ax = plt.subplots(figsize=(7.0, 3.9)); fig.subplots_adjust(left=0.09, right=0.985, top=0.68, bottom=0.2)
    w = 0.34; ticks = []
    for i, (kind, lab, txt) in enumerate(rows):
        r = R[(kind, lab)]; ticks.append(txt)
        raw_key = 'raw' if r['K_b'] == r['K'] and r['N_b'] == r['N'] else 'rawb'
        for dx, key, col, hatch in ((-w / 2, raw_key, '#9aa4ae', None), (w / 2, 'match', '#6a4ce2', None)):
            if not np.isfinite(r[key]): continue
            ax.bar(i + dx, r[key], width=w * 0.95, color=col, zorder=2, linewidth=0)
            ax.plot([i + dx] * 2, [max(r[key + '_lo'], 0), min(r[key + '_hi'], 3.6)], color=INK, lw=0.8, zorder=3)
            ax.annotate('%.2f' % r[key], (i + dx, min(r[key + '_hi'], 3.6)), xytext=(0, 2), textcoords='offset points', ha='center', fontsize=5.8, color=INK)
    ax.axhline(1, color=INK, lw=0.9, ls=(0, (4, 2)), zorder=4)
    ax.set_xticks(range(len(rows))); ax.set_xticklabels(ticks, fontsize=6.6); ax.set_ylim(0, 3.8); ax.set_xlim(-0.6, 3.6)
    ax.set_ylabel('no spout / spout\n(shared axon fluctuation)'); ax.grid(axis='y', color=GRID, lw=0.5, zorder=0); ax.set_axisbelow(True)
    h = [plt.Rectangle((0, 0), 1, 1, color='#9aa4ae', label='as recorded'), plt.Rectangle((0, 0), 1, 1, color='#6a4ce2', label='after matching behaviour (same running / face-movement state)'), plt.Line2D([], [], color=INK, lw=0.9, ls=(0, (4, 2)), label='1 = no difference')]
    fig.legend(handles=h, loc='upper center', bbox_to_anchor=(0.55, 0.795), ncol=3, handlelength=1.4, columnspacing=1.2)
    fig.text(0.01, 0.985, 'Matching behaviour changes none of the ratios, and none differs from 1', fontsize=9, fontweight='bold', va='top')
    fig.text(0.01, 0.925, 'Every interval includes 1, but the intervals are wide (one or two recordings per side): a difference of about 1.5x either way cannot be excluded.', fontsize=6.3, color=INK2, va='top')
    fig.text(0.01, 0.897, '11-04 is missing: the passive recording only rested and the task only ran, so their behaviour does not overlap.', fontsize=6.3, color=INK2, va='top')
    fig.text(0.01, 0.869, 'Late days, "as recorded": only recordings that have behaviour.  Black lines = 95 % interval (windows and fibres resampled).  Best 8 fibres, stimulus-free windows.', fontsize=6.3, color=INK2, va='top')
    F.save(fig, 'Figure2_ratio_bars')


if __name__ == '__main__':
    top, allf, names, conds = F.load_all()
    ex = {r['name']: r for r in pickle.load(open(os.path.join(RES, 'extras.pkl'), 'rb'))}
    results = pickle.load(open(os.path.join(RES, 'compare.pkl'), 'rb'))
    page1(top, allf, names, conds, ex)
    page2(results)
