"""One-page figure: the chosen LC axon (max-projection fibre 2), its traces on three days, and its coupling to behaviour.  (axon analysis/state_by_field)

    miniforge3\\python.exe -B fibre2_summary_figure.py     (needs core_rank2*.pkl from maxproj_fibre_core.py; Z: only read)

a  which axon: full-field max projection (11-05 15:20) with the outline of the ROIs used, and a zoom without / with the outline
b  one column per day (11-05, 11-06, 11-09; same lick task): the axon zoomed, then a 5-min stretch of the axon (% of brightness, same scale), behaviour state, whisker pad, pupil
c  under each column: correlation plot over the whole recording (1-s dots, mean per tenth of the state with 95 % interval, straight fit, r at that day's lag)
d  cross-correlogram of the three days on one pair of axes (axon against behaviour state shifted by -30..+30 s)
Output  plots/state_by_field/maxproj_fibres/fibre2_summary.png (+ .pdf)
"""
import os
import numpy as np
from scipy import ndimage as ndi
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import sbf                                  # puts the folder of `sets` on the path: keep first
import sets as SS
import same_axon_three_days as SA
import maxproj_fibre_coupling as CP
import fibre2_three_days_figure as T3

OUT = CP.OUT
INK, INK2, RUNGREY = T3.INK, T3.INK2, T3.RUNGREY
YEL = '#ffd400'
W_IN, H_IN = 13.0, 20.75


def ax_in(fig, left, top, w, h):
    return fig.add_axes([left / W_IN, 1 - (top + h) / H_IN, w / W_IN, h / H_IN])


def txt(fig, left, top, s, **kw):
    kw.setdefault('va', 'top')
    return fig.text(left / W_IN, 1 - top / H_IN, s, **kw)


def head(fig, top, letter, title):
    txt(fig, 0.14, top, letter, fontsize=16, fontweight='bold')
    txt(fig, 0.5, top + 0.035, title, fontsize=11.5, fontweight='bold')


def gray():
    cm = plt.get_cmap('gray').copy(); cm.set_bad('black'); return cm


def scalebar(ax, x1, y, length, text):
    ax.plot([x1 - length, x1], [y, y], color='white', lw=2.2); ax.text(x1 - length / 2, y - 0.6, text, color='white', ha='center', va='bottom', fontsize=8)


def zoom(ax, z, outline, bar=False):
    im, mk = z; ext = [-T3.HX, T3.HX, T3.HY, -T3.HY]
    ax.imshow(im, cmap=gray(), vmin=np.nanpercentile(im, 1), vmax=np.nanpercentile(im, 99.8), extent=ext, aspect='auto', interpolation='bilinear')
    if outline: ax.contour(np.linspace(-T3.HX, T3.HX, im.shape[1]), np.linspace(-T3.HY, T3.HY, im.shape[0]), mk, [0.5], colors=YEL, linewidths=1.1)
    T3.style_empty(ax)
    if bar: scalebar(ax, T3.HX - 1.2, T3.HY - 1.2, 5.0, '5 µm')


def main():
    res, geom, days = T3.load(); rng = np.random.default_rng(3)
    lag1 = days[0]['o']['lag']
    fig = plt.figure(figsize=(W_IN, H_IN))
    txt(fig, W_IN / 2, 0.16, 'The same LC axon in superior colliculus follows the behavioural state on 11-05 and 11-09, but not on 11-06', ha='center', fontsize=14.5, fontweight='bold')

    sess = [SA.C.Sess(d['name'], SA.INV, rois=True) for d in days]; zooms = []
    for S, day in zip(sess, days):
        im, (yy, xx) = T3.crop(S, geom['cen'] + day['d'])
        mk = ndi.map_coordinates(T3.roi_image(S, day['o']['rois']), [yy, xx], order=1, mode='constant'); zooms.append((im, mk))

    # ------------------------------------------------------------------ a: which axon
    head(fig, 0.66, 'a', 'The chosen axon: one beaded LC fibre in the upper left of the field (max projection, 11-05 15:20; yellow = the part that is measured)')
    S = sess[0]; full = np.where(S.valid, np.asarray(S.max_proj, float), np.nan); h, w = S.shape
    vy = np.flatnonzero(S.valid.mean(1) > 0.5); vx = np.flatnonzero(S.valid.mean(0) > 0.5)        # imaged part only, no registration border
    ax = ax_in(fig, 0.5, 1.02, 8.1, 4.05)
    ax.imshow(full, cmap=gray(), vmin=np.nanpercentile(full, 1), vmax=np.nanpercentile(full, 99.5), extent=[0, w * S.px, h * S.py, 0], aspect='auto', interpolation='bilinear')
    ax.set_xlim((vx[0] + 1) * S.px, vx[-1] * S.px); ax.set_ylim(vy[-1] * S.py, (vy[0] + 1) * S.py)
    ax.contour(np.arange(w) * S.px, np.arange(h) * S.py, ndi.gaussian_filter(T3.roi_image(S, days[0]['o']['rois']), 1.0), [0.5], colors=YEL, linewidths=1.1)
    cen = geom['cen'] + days[0]['d']; ax.add_patch(Rectangle((cen[1] - T3.HX, cen[0] - T3.HY), 2 * T3.HX, 2 * T3.HY, fill=False, ec='white', lw=1.0, ls='--'))
    scalebar(ax, vx[-1] * S.px - 4, vy[-1] * S.py - 3, 20.0, '20 µm'); T3.style_empty(ax)
    for i, outline in enumerate((False, True)):
        ax = ax_in(fig, 8.75, 1.02 + i * 2.05, 3.72, 2.0); zoom(ax, zooms[0], outline, bar=not outline)
        ax.text(0.02, 0.96, 'zoom of the box' if not outline else '+ outline', transform=ax.transAxes, color='white', fontsize=8.5, va='top', bbox=dict(facecolor='black', edgecolor='none', alpha=0.65, pad=1.5))

    # ------------------------------------------------------------------ b: one column per day
    head(fig, 5.32, 'b', 'Its activity rises and falls with the behaviour on 11-05 and 11-09, not on 11-06 (same lick task on all three days)')
    LEFT, GAP = 1.15, 0.16; CW = (12.45 - LEFT - 2 * GAP) / 3; cols = [LEFT + i * (CW + GAP) for i in range(3)]
    stretches = [SA.pick_stretch(dict(n=d['n'], good=d['good'], beh=d['beh'])) for d in days]; n_st = T3.STRETCH_S
    xs = [d['x1'][s:s + n_st] for d, s in zip(days, stretches)]; lo, hi = min(np.nanmin(x) for x in xs), max(np.nanmax(x) for x in xs); bar = 10 if hi - lo > 25 else 5
    t = np.arange(n_st)
    ROWS = [('x', 'axon\n(% of its\nbrightness)', 8.18, 1.6), ('state', 'behaviour\nstate', 9.86, 0.52), ('face', 'whisker pad\nmotion', 10.45, 0.48), ('pupil', 'pupil', 11.0, 0.48)]
    for i, (day, s) in enumerate(zip(days, stretches)):
        o = day['o']; coupled = o['r'] > o['chance']; col = T3.COL[i]; left = cols[i]
        txt(fig, left + CW / 2, 5.66, '%s  ·  %s' % (SS.label(day['name']), 'coupled' if coupled else 'not coupled'), ha='center', fontsize=11, fontweight='bold', color=col)
        txt(fig, left + CW / 2, 5.89, 'whole recording r = %+.2f  (chance %.2f)' % (o['r'], o['chance']), ha='center', fontsize=9.5, color=col)
        zoom(ax_in(fig, left, 6.11, CW, CW * T3.HY / T3.HX), zooms[i], True, bar=(i == 0))
        sl = slice(s, s + n_st); b = day['beh']; run = np.nan_to_num(b['run'][sl]) > 0.5; edges = np.flatnonzero(np.diff(np.r_[0, run.astype(int), 0]))
        ys = np.roll(b['state'], -int(lag1))[sl]; ok = np.isfinite(day['x1'][sl]) & np.isfinite(ys); rs = float(np.corrcoef(day['x1'][sl][ok], ys[ok])[0, 1])
        for key, name, top, hh in ROWS:
            ax = ax_in(fig, left, top, CW, hh); T3.style_empty(ax)
            for e0, e1 in zip(edges[::2], edges[1::2]): ax.axvspan(e0 - 0.5, e1 - 0.5, color=RUNGREY, lw=0, zorder=0)
            v = day['x1'][sl] if key == 'x' else b[key][sl]
            ax.plot(t, v, color={'x': col, 'state': INK}.get(key, INK2), lw={'x': 1.0, 'state': 0.9}.get(key, 0.7)); ax.set_xlim(0, n_st)
            if key == 'x':
                ax.set_ylim(lo - 0.05 * (hi - lo), hi + 0.16 * (hi - lo))
                ax.text(0.012, 0.975, 'this 5 min: r = %+.2f' % rs, transform=ax.transAxes, fontsize=7.8, color=INK2, va='top', bbox=dict(facecolor='white', edgecolor='none', alpha=0.85, pad=1.2), zorder=5)
                if i == 2: ax.plot([n_st * 1.015] * 2, [lo, lo + bar], color=INK, lw=1.6, clip_on=False); ax.annotate('%d %%' % bar, xy=(n_st * 1.025, lo + bar / 2), va='center', fontsize=8, annotation_clip=False)
            if i == 0: ax.annotate(name, xy=(0, 0.5), xycoords='axes fraction', xytext=(-7, 0), textcoords='offset points', ha='right', va='center', fontsize=8.5, fontweight='bold' if key == 'x' else 'normal')
        txt(fig, left, 11.57, 'minute %.0f-%.0f' % (s / 60, s / 60 + 5), fontsize=7.5, color=INK2)
        ax.plot([n_st - 60, n_st], [-0.14, -0.14], color=INK, lw=1.6, transform=ax.get_xaxis_transform(), clip_on=False)
        ax.annotate('1 min', xy=(n_st - 30, -0.24), xycoords=ax.get_xaxis_transform(), ha='center', va='top', fontsize=7.5, annotation_clip=False)
    txt(fig, cols[1] + CW / 2, 11.57, 'grey = mouse running', ha='center', fontsize=8, color=INK2)

    # ------------------------------------------------------------------ c: correlation plots
    head(fig, 11.92, 'c', 'Over the whole recording the axon is more active when the mouse is more active on 11-05 and 11-09, not on 11-06 (same axes)')
    pts = []
    for d in days:
        o = d['o']; x = np.roll(d['beh']['state'], -int(o['lag'])); y = d['x1']; ok = np.isfinite(x) & np.isfinite(y)
        r = float(np.corrcoef(x[ok], y[ok])[0, 1]); assert abs(r - o['r']) < 0.005, (d['name'], r, o['r'])       # the plotted points give the quoted r
        pts.append((x, y, ok))
    xlim = [min(np.percentile(x[ok], 1.0) for x, y, ok in pts) - 0.2, max(np.percentile(x[ok], 99.5) for x, y, ok in pts) + 0.2]
    ylim = [min(np.percentile(y[ok], 0.5) for x, y, ok in pts) - 2, max(np.percentile(y[ok], 99.5) for x, y, ok in pts) + 6]
    n_out = sum(int(((x[ok] < xlim[0]) | (x[ok] > xlim[1]) | (y[ok] < ylim[0]) | (y[ok] > ylim[1])).sum()) for x, y, ok in pts)
    out_pct = 100.0 * n_out / sum(int(ok.sum()) for x, y, ok in pts); spans = []
    for i, (day, (x, y, ok)) in enumerate(zip(days, pts)):
        o = day['o']; col = T3.COL[i]; ax = ax_in(fig, cols[i], 12.34, CW, 2.9)
        ax.scatter(x[ok], y[ok], s=5, color=col, alpha=min(0.4, 1200.0 / ok.sum()), lw=0, rasterized=True)
        q = np.percentile(x[ok], np.linspace(0, 100, 11)); idx = np.where(ok, np.clip(np.digitize(x, q[1:-1]), 0, 9), -1)
        mx = np.array([x[idx == k].mean() for k in range(10)])
        my, lo_, hi_ = T3.deciles(y, day['beh']['state'], o['lag'], rng, relative=False); spans.append(float(my[-2:].mean() - my[:2].mean()))
        slope, icpt = np.polyfit(x[ok], y[ok], 1); xf = np.percentile(x[ok], [0.5, 99.5])
        ax.plot(xf, icpt + slope * xf, color=INK, lw=1.5, zorder=3)
        ax.errorbar(mx, my, yerr=[my - lo_, hi_ - my], fmt='o', ms=5.5, mfc=INK, mec='white', mew=0.6, ecolor=INK, elinewidth=1.0, capsize=0, zorder=4)
        ax.set_xlim(*xlim); ax.set_ylim(*ylim)
        ax.text(0.03, 0.965, 'r = %+.2f' % o['r'], transform=ax.transAxes, fontsize=13, fontweight='bold', color=col, va='top')
        ax.text(0.03, 0.885, 'chance %.2f' % o['chance'], transform=ax.transAxes, fontsize=8.5, color=INK2, va='top')
        ax.tick_params(length=2.5, width=0.7, labelsize=8); ax.set_xlabel('behaviour state (quiet to active)', fontsize=8.5)
        for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
        if i == 0: ax.set_ylabel('axon activity (% of its brightness)', fontsize=8.5)
        else: ax.set_yticklabels([])
    txt(fig, W_IN / 2, 15.74, 'each dot = one second   ·   black circles = mean of each tenth of the seconds, with 95 % interval   ·   black line = straight-line fit', ha='center', fontsize=8.5)

    # ------------------------------------------------------------------ d: cross-correlogram, all days on one pair of axes
    head(fig, 16.04, 'd', 'On one pair of axes: a clear peak at zero time shift on 11-05 and 11-09, none on 11-06')
    lags = np.arange(-30, 31); ax = ax_in(fig, LEFT, 16.45, 7.6, 3.0); r0 = []
    for i, day in enumerate(days):
        o = day['o']; a = day['x1']; st = day['beh']['state']; n = len(a); cc = []
        for L in lags:                                            # axon at t against behaviour at t + L
            xa = a[max(0, -L): n - max(0, L)]; sb = st[max(0, L): n - max(0, -L)]; f = np.isfinite(xa) & np.isfinite(sb); cc.append(np.corrcoef(xa[f], sb[f])[0, 1])
        cc = np.array(cc); assert abs(cc[lags == o['lag']][0] - o['r']) < 0.005, (day['name'], cc[lags == o['lag']][0], o['r'])
        r0.append(float(cc[lags == 0][0])); ax.plot(lags, cc, color=T3.COL[i], lw=2.2)
        ax.text(31, cc[-1], SS.label(day['name'])[:5], color=T3.COL[i], va='center', fontsize=10, fontweight='bold')
    for i, (dx, dy, ha, va) in enumerate(((-1.6, 0.0, 'right', 'center'), (0.0, -0.058, 'center', 'top'), (-1.6, 0.0, 'right', 'center'))):
        ax.text(dx, r0[i] + dy, 'r = %.2f' % r0[i], color=T3.COL[i], ha=ha, va=va, fontsize=9.5, fontweight='bold')
    ax.axhline(0, color=INK2, lw=0.6); ax.set_xlim(-30, 34.5); ax.set_ylim(-0.2, 0.36); ax.set_xticks([-30, -20, -10, 0, 10, 20, 30])
    ax.tick_params(length=2.5, width=0.7, labelsize=8); ax.set_xlabel('time of the behaviour relative to the axon (s)', fontsize=8.5); ax.set_ylabel('correlation r', fontsize=8.5)
    for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
    txt(fig, 9.35, 16.75, 'How to read it', fontsize=10, fontweight='bold')
    txt(fig, 9.35, 17.05, 'Each point is the correlation between the\naxon and the behaviour state, with the\nbehaviour shifted by that many seconds.\n\n'
        '0 = same second\nright of 0 = behaviour that comes later\nleft of 0 = behaviour that came earlier\n\n'
        'A peak at 0 means the axon and the\nbehaviour change together.\n\nThe numbers are r at 0. The -0.05 for\n11-06 above is its value at +3 s.', fontsize=9, linespacing=1.45)

    rn = [d['o'] for d in days]
    foot = ['Mouse RB24. One axon, picked by eye on the max projection. Outline = the suite2p ROIs whose signal is used (%s ROIs on 11-05 / 11-06 / 11-09), on the stretch of the axon seen on every day; the axon continues beyond it.' % ' / '.join(str(len(o['rois'])) for o in rn),
            'Behaviour state = first principal component of running, whisker-pad motion and pupil. r = correlation of 1-s values, best lag -2 to +3 s. Chance = 95th percentile after shifting the behaviour in time.',
            '5-min stretch = the most varied behaviour in the first 30 min of each recording. Using running seconds only, r = %s (chance %s): the days then differ much less.' % (
                ' / '.join('%+.2f' % o['r_run'] for o in rn), ' / '.join('%.2f' % o['chance_run'] for o in rn)),
            'All recordings of this axon (8 min or more, with behaviour): above chance on 11-04, 11-05 and 11-09, not on 11-06, at or barely above chance on 11-11. 11-09 is hazier; only the thick part of the axon shows there.',
            'c: %.1f %% of the dots lie outside the axes. Intervals from resampling 60-s blocks. On 11-06 the best lag is %+d s (0 s on the other days).' % (out_pct, days[1]['o']['lag']),
            'd: chance level of |r| is %s on 11-05 / 11-06 / 11-09. On 11-06 the curve dips below zero (about -0.14) for behaviour 10-30 s later, which is beyond that level.' % ' / '.join('%.2f' % o['chance'] for o in rn)]
    for i, line in enumerate(foot): txt(fig, 0.5, 19.95 + i * 0.14, line, fontsize=7.6, color=INK2)

    p = os.path.join(OUT, 'fibre2_summary.png'); fig.savefig(p, dpi=170); fig.savefig(p.replace('.png', '.pdf')); plt.close(fig)
    print(p); print('top-minus-bottom fifth', ['%.1f' % v for v in spans], 'outside axes %.1f %%' % out_pct)


if __name__ == '__main__':
    main()
