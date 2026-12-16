"""Coupling of max-projection fibre 2 (visible part) with the behaviour state in EVERY recording where the fibre was accepted and behaviour is usable, grouped by day.  (axon analysis/state_by_field)

    miniforge3\\python.exe -B fibre2_all_recordings.py       (needs core_rank2_geom.pkl; Z: only read; cache 2P_cache/state_by_field/fibre2_all.pkl)
Same measure as maxproj_fibre_coupling.py / fibre2_three_days_figure.py (ROIs on the visible part, r of 1-s bins with the behaviour state at the best lag -2..+3 s, chance = 95th percentile
of circular shifts >= 60 s).  Recording types: lick task, passive square, looming / flashes ('open-loop visual').  Recordings shorter than 8 min are marked (chance is large).
Output  plots/state_by_field/maxproj_fibres/fibre2_all_recordings.png / .csv
"""
import os, sys, csv, pickle
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.transforms import blended_transform_factory
import sbf
import sets as SS
import maxproj_fibres as MF
import maxproj_fibre_coupling as CP

OUT, A24 = MF.OUT, MF.A24
CACHE = os.path.join(sbf.CACHE, 'fibre2_all.pkl')
TYPECOL = {'lick task': '#2b4a7a', 'passive square': '#e69f00', 'open-loop visual': '#56b4e9'}
INK, INK2 = CP.INK, CP.INK2


def main():
    z = pickle.load(open(MF.CACHE, 'rb')); tab = SS.sessions_table(); c = MF.summarise(None, z['cands'], z['names'], tab)[1]['rep']
    M = pickle.load(open(os.path.join(sbf.CACHE, 'core_rank2_geom.pkl'), 'rb'))['M']
    names = [n for n in z['names'] if n == c['src'] or (c['res'].get(n) is not None and c['res'][n]['status'] == 'ok')]
    names = sorted(names, key=lambda n: n.split('_')[1:])
    if '--figure' in sys.argv: figure(pickle.load(open(CACHE.replace('.pkl', '_rows.pkl'), 'rb'))); return
    if os.path.isfile(CACHE) and '--cached' in sys.argv: res = pickle.load(open(CACHE, 'rb'))
    else:
        res = {}
        for k, n in enumerate(names): res[n] = CP.one(c, M, n, k); print('done', SS.label(n), flush=True)
        pickle.dump(res, open(CACHE, 'wb'))
    rows = []
    print('recording      type               min   ROIs   r     chance  running %  note')
    for n in names:
        o = res[n]; typ = tab[n]['task_type'].split('+')[0].strip(); mins = float(tab[n]['minutes'] or 0)
        if 'skip' in o: print('%-13s %-18s %4.0f   %s' % (SS.label(n), typ, mins, o['skip'])); continue
        print('%-13s %-18s %4.0f   %3d   %+.2f  %.2f    %3.0f' % (SS.label(n), typ, mins, len(o['rois']), o['r'], o['chance'], o['pct_run']))
        rows.append((n, typ, mins, o))
    with open(os.path.join(OUT, 'fibre2_all_recordings.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['recording', 'type', 'minutes', 'n_roi', 'r', 'chance', 'lag_s', 'pct_running'])
        for n, typ, mins, o in rows: w.writerow([SS.label(n), typ, '%.0f' % mins, len(o['rois']), '%.3f' % o['r'], '%.3f' % o['chance'], o['lag'], '%.0f' % o['pct_run']])
    pickle.dump(rows, open(CACHE.replace('.pkl', '_rows.pkl'), 'wb')); figure(rows)


def draw(ax, rows, legend_ncol=2):
    """one bar per recording, grouped by day, colour = recording type, black tick = chance; also panel e of fibre2_three_days_figure.py"""
    days = []
    for r in rows:
        d = r[0][11:17]
        if d not in days: days.append(d)
    below = blended_transform_factory(ax.transData, ax.transAxes); x = 0.0; gap = 0.9; centres = []
    for d in days:
        grp = [r for r in rows if r[0][11:17] == d]; x0 = x
        for n, typ, mins, o in grp:
            short = mins < 8
            ax.bar(x, o['r'], 0.8, color=TYPECOL.get(typ, '#999999'), alpha=0.45 if short else 1.0, hatch='//' if short else None, edgecolor='white' if short else 'none', lw=0)
            ax.plot([x - 0.4, x + 0.4], [o['chance']] * 2, color=INK, lw=1.8)
            ax.text(x, max(o['r'], o['chance']) + 0.02 if o['r'] >= 0 else o['r'] - 0.02, '%+.2f' % o['r'], ha='center', va='bottom' if o['r'] >= 0 else 'top', fontsize=8.5)
            ax.text(x, -0.03, '%s\n%.0f min\nrun %.0f %%' % (SS.label(n)[6:], mins, o['pct_run']), transform=below, ha='center', va='top', fontsize=7.2, color=INK2)
            x += 1.0
        centres.append((x0 + x - 1.0) / 2); x += gap
    ax.axhline(0, color=INK2, lw=0.6); ax.set_ylim(-0.3, 0.95); ax.set_xlim(-0.8, x - gap + 0.3); ax.set_xticks(centres); ax.set_xticklabels(['%s-%s' % (d[2:4], d[4:6]) for d in days], fontsize=10, fontweight='bold'); ax.tick_params(axis='x', pad=36, length=0)
    ax.set_ylabel('r with behaviour state'); [ax.spines[sp].set_visible(False) for sp in ('top', 'right')]
    for typ, col in TYPECOL.items(): ax.bar([0], [0], color=col, label={'open-loop visual': 'looming discs / flashes'}.get(typ, typ))
    ax.plot([], [], color=INK, lw=1.8, label='chance (95th percentile after shifting the behaviour in time)'); ax.legend(loc='upper right', fontsize=8, frameon=False, ncol=legend_ncol)


def figure(rows):
    fig, ax = plt.subplots(figsize=(12.0, 5.6))
    plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'DejaVu Sans']})
    draw(ax, rows)
    ax.set_title('The same axon couples to behaviour in every usable recording of 11-04, 11-05 and 11-09, and in none of the four recordings of 11-06 (lick task, passive square, looming);\n11-11 is at or barely above chance.  Hatched = only 4 min (chance 0.43, uninformative).', fontsize=10, fontweight='bold', loc='left')
    fig.text(0.01, 0.01, 'Fibre 2 (visible part, suite2p ROIs on it). 11-12 14:08 (passive square) has no usable behaviour record (camera frame drops). Mouse ran 98 % of the time on 11-06 13:17 and 11-11 14:52.', fontsize=7.5, color=INK2)
    fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(os.path.join(OUT, 'fibre2_all_recordings.png'), dpi=140); plt.close(fig)


if __name__ == '__main__':
    main()
