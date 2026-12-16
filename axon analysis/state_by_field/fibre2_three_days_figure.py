"""Figure: one axon (max-projection fibre 2, the part visible on every recording) coupled / not coupled / coupled to behaviour on three days.  (axon analysis/state_by_field)

    miniforge3\\python.exe -B fibre2_three_days_figure.py        (needs core_rank2*.pkl from maxproj_fibre_core.py and fibre2_all_rows.pkl from fibre2_all_recordings.py; Z: only read)

a  the axon, zoomed: max projection of the part visible on every recording, found again on each day by local matching (no whole-field registration), with the suite2p ROIs used
b  one 5-min stretch per day (the stretch with the largest spread of the behaviour state in the first 30 min: behaviour only, same rule on all days): axon in % of its brightness
   (same scale on all days), behaviour state (what r is computed against), whisker-pad motion, pupil; grey = running
c  axon activity by decile of the behaviour state over the whole recording (mean minus recording mean; thin line = 95 % interval, bootstrap over 60-s blocks)
d  rolling r over 5-min windows (lag fixed from day 1) with the chance band
e  every recording of this fibre with usable behaviour (lick task, passive square, looming), colour = recording type, black tick = chance (fibre2_all_recordings.draw)
Output  plots/state_by_field/maxproj_fibres/fibre2_three_days.png (+ .pdf)
"""
import os, sys, pickle
import numpy as np
from scipy import ndimage as ndi
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sbf
import sets as SS
import same_axon_three_days as SA
import maxproj_fibre_coupling as CP

plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'DejaVu Sans'], 'font.size': 8, 'axes.linewidth': 0.8, 'pdf.fonttype': 42})
OUT, A24 = CP.OUT, CP.A24
INK, INK2, BAND, GREYBAR = '#1a1a1a', '#666666', '#d9d9d9', '#c4c4c4'
RUNGREY = '#e4e4e4'
DAYS = [A24 + '261105_1520', A24 + '261106_1317', A24 + '261109_1506']
COL = [CP.DAYCOL[n[11:17]] for n in DAYS]
RECS = CP.RECS
CORE = os.path.join(sbf.CACHE, 'core_rank2.pkl')
HX, HY = 13.0, 7.0                    # crop half sizes (um): 26 x 14 um
STRETCH_S = 300


def label(n): return SS.label(n)


def load():
    res = pickle.load(open(CORE, 'rb')); geom = pickle.load(open(CORE.replace('.pkl', '_geom.pkl'), 'rb'))
    days = []
    for name in DAYS:
        o = res[name]; assert 'skip' not in o, name
        b = SA.behaviour(name, o['n'])
        days.append(dict(name=name, o=o, n=o['n'], x1=o['x1'], good=np.isfinite(o['x1']), beh=b, d=geom['Ds'][name]))
    return res, geom, days


def crop(S, centre, n=(200, 372)):
    ys = centre[0] + np.linspace(-HY, HY, n[0]); xs = centre[1] + np.linspace(-HX, HX, n[1]); yy, xx = np.meshgrid(ys / S.py, xs / S.px, indexing='ij')
    valid = ndi.map_coordinates(S.valid.astype(float), [yy, xx], order=0, mode='constant', cval=0.0) > 0.5
    im = ndi.map_coordinates(np.nan_to_num(np.asarray(S.max_proj, float), nan=0.0), [yy, xx], order=1, mode='constant', cval=0.0)
    return np.where(valid, im, np.nan), (yy, xx)


def roi_image(S, rois):
    pix = SA.roi_pixels(S); lab = np.zeros(S.shape, float)
    for i in rois: lab[pix[i][0], pix[i][1]] = 1.0
    return lab


def style_empty(ax):
    ax.set_xticks([]); ax.set_yticks([]); ax.patch.set_alpha(0)
    for sp in ax.spines.values(): sp.set_visible(False)


def head(fig, ax_top, text, letter, dy=0.012):
    pos = ax_top.get_position()
    fig.text(0.012, pos.y1 + dy, letter, fontsize=15, fontweight='bold', va='bottom', ha='left')
    fig.text(0.045, pos.y1 + dy + 0.002, text, fontsize=10.5, fontweight='bold', va='bottom', ha='left')


def deciles(x, st, lag, rng, nb=300, relative=True):
    """mean of x in each tenth of the state (minus the recording mean if `relative`), with a 95 % interval from resampling 60-s blocks"""
    y = np.roll(st, -int(lag)); ok = np.isfinite(x) & np.isfinite(y)
    q = np.nanpercentile(y[ok], np.linspace(0, 100, 11)); idx = np.clip(np.digitize(y, q[1:-1]), 0, 9); idx = np.where(ok, idx, -1)
    blk = (np.arange(len(x)) // 60).astype(int); nbk = blk.max() + 1
    S = np.zeros((nbk, 10)); N = np.zeros((nbk, 10)); T = np.zeros(nbk); M = np.zeros(nbk)
    for k in range(10):
        m = idx == k; np.add.at(S[:, k], blk[m], x[m]); np.add.at(N[:, k], blk[m], 1)
    np.add.at(T, blk[ok], x[ok]); np.add.at(M, blk[ok], 1)
    def est(w):
        mean = (w @ T) / max((w @ M), 1) if relative else 0.0; return ((w @ S) / np.maximum(w @ N, 1)) - mean
    w0 = np.ones(nbk); mid = est(w0); boot = np.array([est(np.bincount(rng.integers(0, nbk, nbk), minlength=nbk).astype(float)) for _ in range(nb)])
    return mid, np.percentile(boot, 2.5, 0), np.percentile(boot, 97.5, 0)


def main():
    res, geom, days = load(); tab = SS.sessions_table(); rng = np.random.default_rng(3)
    lag1 = days[0]['o']['lag']
    fig = plt.figure(figsize=(13, 17.8))
    hr = [1.95, 1.95, 0.5, 1.65, 0.55, 0.55, 0.55, 0.55, 1.5, 0.55, 1.45, 0.55, 2.1]
    gs = fig.add_gridspec(len(hr), 3, height_ratios=hr, hspace=0.12, wspace=0.10, left=0.085, right=0.975, top=0.905, bottom=0.078)

    # ------------------------------------------------------------------ a: zoomed axon
    ax_a = []
    for d, day in enumerate(days):
        S = SA.C.Sess(day['name'], SA.INV, rois=True); centre = geom['cen'] + day['d']; im, (yy, xx) = crop(S, centre)
        lab = roi_image(S, day['o']['rois']); mk = ndi.map_coordinates(lab, [yy, xx], order=1, mode='constant')
        cm = plt.get_cmap('gray').copy(); cm.set_bad('black'); vmin, vmax = np.nanpercentile(im, 1), np.nanpercentile(im, 99.8)
        ext = [-HX, HX, HY, -HY]
        for row in (0, 1):
            ax = fig.add_subplot(gs[row, d]); style_empty(ax); ax.imshow(im, cmap=cm, vmin=vmin, vmax=vmax, extent=ext, aspect='equal', interpolation='bilinear')
            if row == 1: ax.contour(np.linspace(-HX, HX, im.shape[1]), np.linspace(-HY, HY, im.shape[0]), mk, [0.5], colors='#ffd400', linewidths=1.0)
            if row == 0: ax_a.append(ax)
            if d == 0: ax.annotate(['max projection', '+ suite2p ROIs\nused (yellow)'][row], xy=(0, 0.5), xycoords='axes fraction', xytext=(-6, 0), textcoords='offset points', ha='right', va='center', fontsize=7.5, color=INK2)
            if row == 0: ax.plot([HX - 7, HX - 2], [HY - 1.2, HY - 1.2], color='w', lw=2); ax.text(HX - 4.5, HY - 1.8, '5 um', color='w', ha='center', va='bottom', fontsize=7)
        o = day['o']; coupled = o['r'] > o['chance']
        ax_a[-1].set_title('%s\n%s' % (label(day['name']) + ('  -  coupled' if coupled else '  -  not coupled'), 'r = %+.2f  (chance <= %.2f%s)' % (o['r'], o['chance'], '' if o['lag'] == 0 else ', lag %+d s' % o['lag'])),
                           fontsize=10, fontweight='bold', color=COL[d], linespacing=1.5, pad=5)
    head(fig, ax_a[0], 'The same axon on three days: its suite2p ROIs sit on the same bright swelling and beaded arm (each crop on its own contrast; found again by local matching)', 'a', dy=0.046)

    # ------------------------------------------------------------------ b: 5-min stretches
    stretches = [SA.pick_stretch(dict(n=dd['n'], good=dd['good'], beh=dd['beh'])) for dd in days]
    xs = [dd['x1'][s:s + STRETCH_S] for dd, s in zip(days, stretches)]
    lo, hi = min(np.nanmin(x) for x in xs), max(np.nanmax(x) for x in xs); bar = 10 if hi - lo > 25 else 5
    t = np.arange(STRETCH_S); first_b = None; stretch_r = []
    for d, day in enumerate(days):
        s = stretches[d]; sl = slice(s, s + STRETCH_S); b = day['beh']; run = np.nan_to_num(b['run'][sl]) > 0.5; edges = np.flatnonzero(np.diff(np.r_[0, run.astype(int), 0]))
        ax = fig.add_subplot(gs[3, d]); style_empty(ax)
        for e0, e1 in zip(edges[::2], edges[1::2]): ax.axvspan(e0 - 0.5, e1 - 0.5, color=RUNGREY, lw=0, zorder=0)
        ax.plot(t, day['x1'][sl], color=COL[d], lw=0.9); ax.set_xlim(0, STRETCH_S); ax.set_ylim(lo - 0.05 * (hi - lo), hi + 0.08 * (hi - lo))
        ys_ = np.roll(b['state'], -int(lag1))[sl]; xx_ = day['x1'][sl]; okk = np.isfinite(xx_) & np.isfinite(ys_); rs = float(np.corrcoef(xx_[okk], ys_[okk])[0, 1]); stretch_r.append(rs)
        ax.text(0.01, 0.98, 'r = %+.2f in this stretch' % rs, transform=ax.transAxes, fontsize=8, color=COL[d], fontweight='bold', va='top', bbox=dict(facecolor='white', edgecolor='none', alpha=0.85, pad=1.5), zorder=5)
        if d == 0: first_b = ax; ax.annotate('axon', xy=(0, 0.5), xycoords='axes fraction', xytext=(-6, 0), textcoords='offset points', ha='right', va='center', fontsize=8, fontweight='bold')
        if d == 2: ax.plot([STRETCH_S * 1.012] * 2, [lo, lo + bar], color=INK, lw=1.5, clip_on=False); ax.annotate('%d %%' % bar, xy=(STRETCH_S * 1.02, lo + bar / 2), va='center', fontsize=7.5, annotation_clip=False)
        for row, (key, nm) in enumerate((('state', 'behaviour\nstate'), ('face', 'whisker pad\nmotion (log)'), ('pupil', 'pupil'))):
            ax = fig.add_subplot(gs[4 + row, d]); style_empty(ax)
            for e0, e1 in zip(edges[::2], edges[1::2]): ax.axvspan(e0 - 0.5, e1 - 0.5, color=RUNGREY, lw=0, zorder=0)
            ax.plot(t, b[key][sl], color=INK if key == 'state' else INK2, lw=0.9 if key == 'state' else 0.7); ax.set_xlim(0, STRETCH_S)
            if d == 0: ax.annotate(nm, xy=(0, 0.5), xycoords='axes fraction', xytext=(-6, 0), textcoords='offset points', ha='right', va='center', fontsize=7.5)
            if row == 2:
                ax.plot([STRETCH_S - 60, STRETCH_S], [-0.18, -0.18], color=INK, lw=1.5, transform=ax.get_xaxis_transform(), clip_on=False)
                ax.annotate('1 min', xy=(STRETCH_S - 30, -0.32), xycoords=ax.get_xaxis_transform(), ha='center', va='top', fontsize=7.5, annotation_clip=False)
                ax.annotate('minute %.0f-%.0f of the recording' % (s / 60, s / 60 + 5), xy=(0, -0.32), xycoords=ax.get_xaxis_transform(), ha='left', va='top', fontsize=7, color=INK2, annotation_clip=False)
    head(fig, first_b, 'The axon rises and falls with the behaviour state on 11-05 and 11-09 but not on 11-06 (5-min stretch per day, grey = running; same % scale on all days)', 'b', dy=0.006)

    # ------------------------------------------------------------------ c: deciles
    dec = [deciles(dd['x1'], dd['beh']['state'], lag1, rng) for dd in days]
    ylo = min(np.min(m[1]) for m in dec); yhi = max(np.max(m[2]) for m in dec); pad = 0.08 * (yhi - ylo); first_c = None
    for d, day in enumerate(days):
        ax = fig.add_subplot(gs[8, d]); mid, lo_, hi_ = dec[d]; k = np.arange(10)
        ax.bar(k, mid, 0.78, color=COL[d]); ax.vlines(k, lo_, hi_, color=INK, lw=0.9)
        ax.axhline(0, color=INK2, lw=0.6); ax.set_ylim(ylo - pad, yhi + pad); ax.set_xlim(-0.7, 9.7)
        ax.set_xticks([0, 9]); ax.set_xticklabels(['low', 'high'], fontsize=7.5); ax.tick_params(length=2.5, width=0.7)
        ax.set_xlabel('behaviour state (deciles of the recording)', fontsize=7.5, labelpad=1)
        for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
        if d == 0: first_c = ax; ax.set_ylabel('axon, relative to\nrecording mean (%)', fontsize=7.5)
        else: ax.set_yticklabels([]); ax.spines['left'].set_visible(False); ax.tick_params(axis='y', length=0)
    tb = [float(m[0][-2:].mean() - m[0][:2].mean()) for m in dec]
    head(fig, first_c, 'Over each whole recording the axon is %.0f %% higher in the top than in the bottom fifth of the behaviour state on 11-05, %.0f %% on 11-09, %.0f %% on 11-06' % (tb[0], tb[2], tb[1]), 'c', dy=0.006)

    # ------------------------------------------------------------------ d: rolling r
    ax = fig.add_subplot(gs[10, :]); x0 = 0.0; gap = 900.0; rr = np.random.default_rng(5); wins = []
    for d, day in enumerate(days):
        tt, r = SA.rolling(day['x1'], day['beh']['state'], lag1); ch = SA.rolling_chance(day['x1'], day['beh']['state'], lag1, rr)
        okw = np.isfinite(r); wins.append((int((r[okw] > ch).sum()), int(okw.sum()), float(np.nanmedian(r))))
        ax.fill_between([x0, x0 + day['n']], -ch, ch, color=BAND, lw=0); ax.plot(x0 + tt, r, color=COL[d], lw=1.8)
        ax.text(x0 + day['n'] / 2, 0.93, '%s   (%.0f min)' % (label(day['name']), day['n'] / 60), ha='center', va='top', fontsize=8.5, color=COL[d], fontweight='bold')
        x0 += day['n'] + gap
    ax.axhline(0, color=INK2, lw=0.6); ax.set_ylim(-0.6, 1.0); ax.set_xlim(-200, x0 - gap + 200); ax.set_xticks([]); ax.set_yticks([-0.5, 0, 0.5, 1.0])
    ax.set_ylabel('r with behaviour state\n(5-min windows)', fontsize=7.5)
    for sp in ('top', 'right', 'bottom'): ax.spines[sp].set_visible(False)
    ax.plot([x0 - gap - 1800, x0 - gap], [-0.52, -0.52], color=INK, lw=1.5); ax.text(x0 - gap - 900, -0.55, '30 min', ha='center', va='top', fontsize=7.5)
    ax.text(0.005, 0.04, 'grey band = chance (95th percentile after shifting the behaviour in time); lag fixed at %+d s from day 1' % lag1, transform=ax.transAxes, fontsize=7, color=INK2)
    head(fig, ax, 'Coupling lasts through the whole of 11-05 (r above chance in %d of %d 5-min windows), is intermittent on 11-09 (%d of %d) and mostly absent on 11-06 (%d of %d)' % (wins[0][0], wins[0][1], wins[2][0], wins[2][1], wins[1][0], wins[1][1]), 'd', dy=0.006)

    # ------------------------------------------------------------------ e: all recordings, any type
    import fibre2_all_recordings as ALL
    ax = fig.add_subplot(gs[12, :])
    ALL.draw(ax, pickle.load(open(ALL.CACHE.replace('.pkl', '_rows.pkl'), 'rb')), legend_ncol=4)
    ax.yaxis.label.set_size(7.5)
    head(fig, ax, 'The same split in lick task, passive square and looming: coupled on 11-04, 11-05 and 11-09, not on 11-06, at or barely above chance on 11-11', 'e', dy=0.006)

    rn = [days[d]['o'] for d in range(3)]
    fig.text(0.085, 0.004, 'Panels a-d: lick task with spout, adaptive level 2.5 on all three days. Panel e: hatched = 4 min only (uninformative). Axon = mean of %s suite2p ROIs (all accepted) on the visible part of the fibre. r = correlation of 1-s bins with the behaviour state '
             '(PC1 of running, whisker-pad motion, pupil), best lag -2..+3 s. Panel c: bars = mean axon per state decile minus the recording mean, line = 95 %% interval (bootstrap over 60-s blocks). Only seconds with the mouse running: r = %s (chance %s) - the day differences are smaller than over all seconds.' % (
                 ' / '.join(str(len(o['rois'])) for o in rn), ' / '.join('%+.2f' % o['r_run'] for o in rn), ' / '.join('%.2f' % o['chance_run'] for o in rn)), fontsize=7, color=INK2, wrap=True, va='bottom')
    fig.suptitle('One axon is coupled to behaviour on 11-05, not coupled on 11-06 and coupled again, more weakly, on 11-09 (same task)', fontsize=14, fontweight='bold', y=0.985)
    p = os.path.join(OUT, 'fibre2_three_days.png'); fig.savefig(p, dpi=170); fig.savefig(p.replace('.png', '.pdf')); plt.close(fig)
    print(p); print('r inside the shown 5-min stretches', ['%+.2f' % v for v in stretch_r])
    for d, day in enumerate(days): print(label(day['name']), 'stretch from minute %.0f' % (stretches[d] / 60), 'r %+.2f chance %.2f' % (day['o']['r'], day['o']['chance']))


if __name__ == '__main__':
    main()
