"""Figure of the bleaching quantification  (axon analysis/same_field_days)   python figs_bleaching.py   (after bleaching.py)"""
import os, csv, math
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import textwrap
import sets as SS
import bleaching as bl

INK, INK2, GRID_C, BLUE, ORANGE = '#0b0b0b', '#52514e', '#d8d7d0', '#2a78d6', '#eb6834'
plt.rcParams.update({'font.size': 9, 'axes.titlesize': 9.5, 'axes.titleweight': 'bold', 'axes.edgecolor': INK2, 'axes.labelcolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2,
                     'axes.spines.top': False, 'axes.spines.right': False, 'savefig.dpi': 130})


def f(x): return float(x) if x not in ('', 'nan', None) else np.nan


def main():
    rows = list(csv.DictReader(open(os.path.join(bl.OUTB, 'bleaching.csv'))))
    days = list(csv.DictReader(open(os.path.join(bl.OUTB, 'bleaching_day_model.csv'))))
    five = {'AnimalRB24_261104_1640', 'AnimalRB24_261104_1651'}          # 5-plane recordings (summed planes): other units, left out
    rows = [r for r in rows if r['session'] not in five]
    nov = [r for r in rows if r['date'] >= '261104' and f(r['minutes']) >= 20]
    octo = [r for r in rows if r['date'] < '261104' and f(r['minutes']) >= 20]
    fig = plt.figure(figsize=(16, 10.5)); gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.15], hspace=0.38)
    # ---- row 1: RB24 November days, neuropil vs cumulative imaging time
    nd = ['261104', '261105', '261106', '261109', '261111', '261112', '261123']
    g1 = gs[0].subgridspec(1, len(nd), wspace=0.12); data = {}
    for s in {r['session'] for r in rows}:
        t = bl.traces(s)
        if t is not None: data[s] = t
    for j, d in enumerate(nd):
        a = fig.add_subplot(g1[j]); rs = sorted([r for r in rows if r['animal'] == 'RB24' and r['date'] == d], key=lambda r: f(r['start_clock']))
        T0 = 0.0; Ts, Ys = [], []
        for k, r in enumerate(rs):
            t, neu, roi = data[r['session']]; a.plot(t + T0, neu / f(r['neu_start']) * 0 + neu, color=(INK if k % 2 == 0 else BLUE), lw=1.0); Ts.append(t + T0); Ys.append(neu); T0 += f(r['minutes'])
        T, Y = np.concatenate(Ts), np.concatenate(Ys); fit = bl.fit(T, Y); tt = np.linspace(0, T.max(), 100)
        if not fit['flat']: a.plot(tt, bl.model(tt, fit['floor'], fit['start'] - fit['floor'], fit['tau']), color=ORANGE, lw=1.6, ls='--')
        a.set_ylim(0, 70); a.set_xlim(0, 150 if d == '261106' else 140); a.grid(color=GRID_C, lw=0.5)
        a.set_title('11-%s  %d rec.\n%s' % (d[4:], len(rs), ('start %.0f, floor %.0f (%.0f %%),\ntau %.0f min' % (fit['start'], fit['floor'], 100 * fit['floor_frac'], fit['tau'])) if not fit['flat'] else 'no decline'), fontsize=8)
        a.set_xlabel('imaging time (min, gaps removed)', fontsize=7.5)
        if j == 0: a.set_ylabel('neuropil brightness\n(raw counts above dark)')
        else: a.set_yticklabels([])
    # ---- row 2
    g2 = gs[1].subgridspec(1, 3, wspace=0.28)
    a = fig.add_subplot(g2[0])
    for grp, col, nm in ((octo, '#8a8a86', 'October'), (nov, BLUE, 'from 11-04')):
        x = [f(r['zoom']) for r in grp]; y = [100 * (1 - f(r['neu_floor_frac'])) for r in grp]
        a.scatter(x, y, s=34, color=col, alpha=0.85, label='%s (%d recordings)' % (nm, len(grp)), edgecolor='none')
    a.set_xlabel('zoom'); a.set_ylabel('decline of the neuropil brightness\n(% of the start level lost by the end of the fit)'); a.legend(frameon=False, fontsize=8); a.grid(color=GRID_C, lw=0.5)
    mo = np.median([100 * (1 - f(r['neu_floor_frac'])) for r in octo]); mn = np.median([100 * (1 - f(r['neu_floor_frac'])) for r in nov])
    a.set_title(textwrap.fill('Recordings from 11-04 lose %.0f %% (median), October ones %.0f %%' % (mn, mo), 42))
    b = fig.add_subplot(g2[1])
    long_nov = [r for r in nov if r['neu_flat'] != 'True' and f(r['neu_tau']) < 399 and f(r['minutes']) >= 40]
    b.scatter([f(r['minutes']) for r in long_nov], [f(r['neu_tau']) for r in long_nov], s=34, color=BLUE, edgecolor='none')
    for r in long_nov: b.annotate(r['label'][:5], (f(r['minutes']), f(r['neu_tau'])), fontsize=6.5, color=INK2, xytext=(3, 3), textcoords='offset points')
    taus = [f(r['neu_tau']) for r in long_nov]; lost = [100 * (1 - f(r['neu_floor_frac'])) for r in long_nov]
    b.set_xlabel('recording length (min)'); b.set_ylabel('time constant tau (min)'); b.grid(color=GRID_C, lw=0.5)
    b.set_title(textwrap.fill('Long recordings from 11-04: tau %.0f-%.0f min (median %.0f), lose %.0f-%.0f %%' % (min(taus), max(taus), np.median(taus), min(lost), max(lost)), 42))
    c = fig.add_subplot(g2[2])
    gap = [(f(r['gap_min']), f(r['start_vs_prev_end'])) for r in rows if f(r['gap_min']) == f(r['gap_min']) and f(r['start_vs_prev_end']) < 3 and r['date'] >= '261104']
    gap2 = [(f(r['gap_min']), f(r['start_vs_prev_end'])) for r in rows if f(r['gap_min']) == f(r['gap_min']) and f(r['start_vs_prev_end']) < 3 and r['date'] < '261104']
    c.scatter([g[0] for g in gap2], [g[1] for g in gap2], s=34, color='#8a8a86', edgecolor='none', label='October'); c.scatter([g[0] for g in gap], [g[1] for g in gap], s=34, color=BLUE, edgecolor='none', label='from 11-04')
    c.axhline(1, color=INK2, lw=0.8); c.set_xlabel('gap between the recordings (min, laser off)'); c.set_ylabel('level at the start of the next recording /\nlevel at the end of the previous one'); c.legend(frameon=False, fontsize=8); c.grid(color=GRID_C, lw=0.5)
    allg = [g[1] for g in gap + gap2]
    c.set_title(textwrap.fill('Partial recovery in the gaps: median %.2f (range %.2f-%.2f), not related to gap length' % (np.median(allg), min(allg), max(allg)), 42), fontsize=9)
    fig.suptitle('How much does the fluorescence decline with imaging time?  (neuropil of the accepted ROIs, raw counts, so independent of the detector gain)', fontsize=11, fontweight='bold', color=INK, x=0.02, ha='left', y=0.985)
    fig.text(0.02, 0.945, 'Top: every RB24 November day; orange = fit floor + A exp(-t / tau) of the whole day on cumulative imaging time. Bottom: all single-plane recordings with traces (5-plane sums left out).', fontsize=8.5, color=INK2, ha='left')
    p = os.path.join(bl.OUTB, '1_bleaching.png'); fig.savefig(p, bbox_inches='tight'); plt.close(fig); print('written', p)


if __name__ == '__main__':
    main()
