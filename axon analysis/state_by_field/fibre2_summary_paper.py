"""Paper version of fibre2_summary_figure.py: the same panels a-d and data at page size, no titles or comments, only labels.  (axon analysis/state_by_field)

    miniforge3\\python.exe -B fibre2_summary_paper.py          whole recordings   (same inputs as fibre2_summary_figure.py; Z: only read)
    miniforge3\\python.exe -B fibre2_summary_paper.py equal    every day cut to the length of the shortest (its first 22.9 min), output ..._23min
    ... add  nopupil  to build the behaviour state from running and whisker-pad motion only, output ..._nopupil
DEFAULT = NO time shifts: panel c / d and every r at lag 0 on the recorded clocks, the pupil (if in the state) at its own time; outputs end in _lag0.
    ... add  bars  to draw panel c as bars (r of the axon with running / whisker pad / pupil / state on their own, all seconds and running seconds only, at lag 0; chance ticks) instead of the scatter plots
    ... add  legacy  for the old assumptions (state with the pupil advanced by 1 s, r at the best lag of -2..+3 s per day); only on the user's explicit request; outputs without _lag0

c (three small scatter plots) and d (cross-correlogram) share the bottom row.  Size 7.1 x 7.7 in (double column).
Output  plots/state_by_field/maxproj_fibres/fibre2_summary_paper.png (450 dpi) + .pdf (editable text)
"""
import os, sys
import numpy as np
from scipy import ndimage as ndi
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import csv
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, Patch

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'paper'))
import paper_common as PC                      # puts the analysis folders on the path: keep before the next imports
import sets as SS
import same_axon_three_days as SA
import maxproj_fibre_coupling as CP
import fibre2_three_days_figure as T3

YEL, RUNGREY = '#ffd400', T3.RUNGREY
W_IN, H_IN = 7.1, 7.7
LEFT, RIGHT, GAP = 0.72, 0.32, 0.08            # b: margins and gap between the day columns (in)
SW, SGAP = 1.0, 0.06                           # c: width of one scatter plot and gap between them (in)
CW = (W_IN - LEFT - RIGHT - 2 * GAP) / 3
COLX = [LEFT + i * (CW + GAP) for i in range(3)]


def box(fig, x, y, w, h):
    """axes placed in inches, y counted from the top of the page"""
    return fig.add_axes([x / W_IN, 1 - (y + h) / H_IN, w / W_IN, h / H_IN])


def text(fig, x, y, s, **kw):
    kw.setdefault('ha', 'center'); kw.setdefault('va', 'center')
    return fig.text(x / W_IN, 1 - y / H_IN, s, **kw)


def gray():
    cm = plt.get_cmap('gray').copy(); cm.set_bad('black'); return cm


def scalebar(ax, x1, y, length, label):
    ax.plot([x1 - length, x1], [y, y], color='white', lw=1.6, solid_capstyle='butt'); ax.text(x1 - length / 2, y - 0.5, label, color='white', ha='center', va='bottom', fontsize=6.5)


def zoom(ax, z, outline, bar=False):
    im, mk = z; ext = [-T3.HX, T3.HX, T3.HY, -T3.HY]
    ax.imshow(im, cmap=gray(), vmin=np.nanpercentile(im, 1), vmax=np.nanpercentile(im, 99.8), extent=ext, aspect='auto', interpolation='bilinear')
    if outline: ax.contour(np.linspace(-T3.HX, T3.HX, im.shape[1]), np.linspace(-T3.HY, T3.HY, im.shape[0]), mk, [0.5], colors=YEL, linewidths=0.8)
    T3.style_empty(ax)
    if bar: scalebar(ax, T3.HX - 1.2, T3.HY - 1.2, 5.0, '5 µm')


def state_run_face(name, n, pupil=False, advance=0):
    """behaviour state without the pupil: recipe of why_1106_blocks_analysis.state_trace on running and whisker-pad motion only (1-s values, each minus its running median over +-150 s, z-scored, PC1 over the
    WHOLE recording; with two z-scored variables PC1 is their average).  pupil=True adds the pupil, shifted earlier by `advance` s (0 = no shift; advance=1 reproduces the old stored state, used to test this function).
    -> state (first n s), weights"""
    B = SA.FB.usable(name); tc = B['tc']; X = SA.sbf.xs_vars(name, ['FacePadME', 'PupilArea', 'PupilBad']); nn = int(tc[-1])
    face = np.log(np.maximum(np.asarray(X['FacePadME'], float), 1e-6)); pup = np.asarray(X['PupilArea'], float); pup = np.where((np.asarray(X['PupilBad'], float) > 0) | (pup <= 0), np.nan, pup)
    parts = [SA.PL.slow_removed(SA.PL.bins(B['run'].astype(float), tc, nn)), SA.PL.slow_removed(SA.PL.bins(face, tc, nn))]
    if pupil: p1 = SA.PL.bins(pup, tc, nn); parts.append(SA.PL.slow_removed(np.r_[p1[advance:], [np.nan] * advance] if advance else p1))
    Mx = np.array(parts); ok = np.isfinite(Mx).all(0)
    Z = np.where(ok, (Mx - Mx[:, ok].mean(1, keepdims=True)) / (Mx[:, ok].std(1, keepdims=True) + 1e-12), 0.0)
    u = np.linalg.svd(Z[:, ok], full_matrices=False)[0]; pc = u[:, 0] if u[0, 0] >= 0 else -u[:, 0]
    st = np.where(ok, pc @ Z, np.nan); out = np.full(n, np.nan); k = min(n, len(st)); out[:k] = st[:k]
    return out, pc


def link0(x, y, seed, n=500):
    """r at lag 0 and the 95th percentile of |r| at lag 0 after circular shifts of >= 60 s of the axon (pauses_look.link without the search over lags)"""
    ok = np.isfinite(x) & np.isfinite(y); x = np.where(ok, x - x[ok].mean(), 0.0); y = np.where(ok, y - y[ok].mean(), 0.0)
    x = x / (np.sqrt((x ** 2).sum()) + 1e-12); y = y / (np.sqrt((y ** 2).sum()) + 1e-12); rng = np.random.default_rng(seed)
    return float(np.dot(x, y)), float(np.percentile([abs(np.dot(np.roll(x, int(rng.integers(60, len(x) - 60))), y)) for _ in range(n)], 95))


def first_part(days, n0, lag0=False):
    """every day cut to its first n0 seconds (n0 = None: whole recording); r, chance and lag computed again on what is left (same function as maxproj_fibre_coupling.one); lag0: r at lag 0 only, no search over lags"""
    out = []
    for k, d in enumerate(days):
        m = n0 if n0 else d['n']
        x1 = d['x1'][:m]; beh = {key: v[:m] for key, v in d['beh'].items()}; run = np.nan_to_num(beh['run']) > 0.5
        if lag0:
            r, ch = link0(x1, beh['state'], k); lag = 0; rr, rch = link0(np.where(run, x1, np.nan), np.where(run, beh['state'], np.nan), k + 100)
        else: r, ch, lag = SA.link_stats(x1, beh['state'], seed=k); rr, rch, _ = SA.link_stats(x1, beh['state'], mask=run, seed=k + 100)
        out.append(dict(d, n=m, x1=x1, good=d['good'][:m], beh=beh, o=dict(d['o'], r=r, chance=ch, lag=lag, r_run=rr, chance_run=rch, pct_run=100 * float(run.mean()))))
    return out


BARS = [('Running', 'hp_run'), ('Whisker pad', 'hp_face'), ('Pupil', 'hp_pupil'), ('State', 'state')]


def draw_bars(fig, days, yc, hc, cx):
    """panel c as bars: r (lag 0) of the axon with each behaviour on its own, over all seconds and over the running seconds only; ticks = +-chance (95th percentile of |r| after circular shifts)"""
    vals, rows = [], [['day', 'behaviour', 'seconds', 'n', 'r', 'chance']]
    for k, d in enumerate(days):
        x = d['x1']; run = np.nan_to_num(d['beh']['run']) > 0.5; one = []
        for g, (name, key) in enumerate(BARS):
            v = d['beh'][key]; fin = np.isfinite(x) & np.isfinite(v)
            r, ch = link0(x, v, 40 * k + 4 * g); rr, rch = link0(np.where(run, x, np.nan), np.where(run, v, np.nan), 40 * k + 4 * g + 1)
            one.append((name, r, ch, rr, rch)); lab = SS.label(d['name'])[:5]
            rows += [[lab, name, 'all', int(fin.sum()), '%.3f' % r, '%.3f' % ch], [lab, name, 'running only', int((fin & run).sum()), '%.3f' % rr, '%.3f' % rch]]
        assert d['o']['lag'] != 0 or abs(one[-1][1] - d['o']['r']) < 0.005, (d['name'], one[-1][1], d['o']['r'])         # the state bar is the r of the old panel c
        vals.append(one)
    for i, one in enumerate(vals):
        col = T3.COL[i]; ax = box(fig, cx[i], yc, SW, hc); text(fig, cx[i] + SW / 2, yc - 0.08, SS.label(days[i]['name'])[:5], fontsize=7, fontweight='bold', color=col)
        for g, (name, r, ch, rr, rch) in enumerate(one):
            for j, (rv, cv, a) in enumerate(((r, ch, 1.0), (rr, rch, 0.4))):
                y = 3 * g + j; ax.barh(y, rv, height=0.85, color=col, alpha=a, lw=0)
                for sg in (-cv, cv): ax.plot([sg, sg], [y - 0.42, y + 0.42], color=PC.INK, lw=0.7, zorder=3)
        ax.axvline(0, color=PC.INK2, lw=0.5); ax.set_xlim(-0.3, 0.7); ax.set_ylim(3 * len(one) - 0.3, -0.7); ax.set_xticks([0, 0.3, 0.6]); ax.tick_params(axis='y', length=0)
        if i == 0: ax.set_yticks([3 * g + 0.5 for g in range(len(one))]); ax.set_yticklabels([o[0] for o in one], fontsize=6.5)
        else: ax.set_yticks([])
    text(fig, cx[1] + SW / 2, yc + hc + 0.27, 'Correlation with the axon (r)')
    fig.legend(handles=[Patch(fc='#555555', label='All seconds'), Patch(fc='#555555', alpha=0.4, label='Running only'), Line2D([], [], color=PC.INK, marker='|', ls='', ms=5, label='Chance (±)')], loc='lower left',
               bbox_to_anchor=(LEFT / W_IN, 0.004), ncol=3, fontsize=6, handlelength=0.9, columnspacing=0.8, borderaxespad=0, frameon=False)
    with open(os.path.join(CP.OUT, 'fibre2_summary_c_bars_numbers.csv'), 'w', newline='') as fh: csv.writer(fh).writerows(rows)


def main(equal=False, nopupil=False, legacy=False, bars=False):
    PC.style()                                  # after the imports: T3 sets its own rcParams
    res, geom, days = T3.load(); rng = np.random.default_rng(3)
    if nopupil or not legacy:                                   # a state other than the stored one (which has the pupil advanced by 1 s)
        for d in days: d['beh'] = dict(d['beh'], state=state_run_face(d['name'], d['n'], pupil=not nopupil, advance=0)[0])
    if bars:                                                    # the behaviours on their own (high-passed over the whole recording like the state), cut together with everything else
        for d in days: d['beh'] = dict(d['beh'], hp_run=SA.PL.slow_removed(d['beh']['run']), hp_face=SA.PL.slow_removed(d['beh']['face']), hp_pupil=SA.PL.slow_removed(d['beh']['pupil']))
    if equal or nopupil or not legacy: days = first_part(days, min(d['n'] for d in days) if equal else None, lag0=not legacy)
    fig = plt.figure(figsize=(W_IN, H_IN))
    letter = lambda s, y: text(fig, 0.03, y, s, fontsize=10, fontweight='bold', ha='left', va='top')
    sess = [SA.C.Sess(d['name'], SA.INV, rois=True) for d in days]; zooms = []
    for S, day in zip(sess, days):
        im, (yy, xx) = T3.crop(S, geom['cen'] + day['d'])
        zooms.append((im, ndi.map_coordinates(T3.roi_image(S, day['o']['rois']), [yy, xx], order=1, mode='constant')))

    # ------------------------------------------------------------------ a: which axon
    S = sess[0]; full = np.where(S.valid, np.asarray(S.max_proj, float), np.nan); h, w = S.shape
    vy = np.flatnonzero(S.valid.mean(1) > 0.5); vx = np.flatnonzero(S.valid.mean(0) > 0.5)        # imaged part only, no registration border
    x0, x1, y0, y1 = (vx[0] + 1) * S.px, vx[-1] * S.px, (vy[0] + 1) * S.py, vy[-1] * S.py
    aspect, k, g = (x1 - x0) / (y1 - y0), T3.HX / T3.HY, 0.04
    xa, ya, sep = 0.22, 0.05, 0.05
    wf = (W_IN - xa - 0.05 - sep + k * g / 2) / (1 + k / (2 * aspect)); hf = wf / aspect; hz = (hf - g) / 2; wz = hz * k      # both zooms end level with the full field
    ax = box(fig, xa, ya, wf, hf)
    ax.imshow(full, cmap=gray(), vmin=np.nanpercentile(full, 1), vmax=np.nanpercentile(full, 99.5), extent=[0, w * S.px, h * S.py, 0], aspect='auto', interpolation='bilinear')
    ax.set_xlim(x0, x1); ax.set_ylim(y1, y0)
    ax.contour(np.arange(w) * S.px, np.arange(h) * S.py, ndi.gaussian_filter(T3.roi_image(S, days[0]['o']['rois']), 1.0), [0.5], colors=YEL, linewidths=0.7)
    cen = geom['cen'] + days[0]['d']; ax.add_patch(Rectangle((cen[1] - T3.HX, cen[0] - T3.HY), 2 * T3.HX, 2 * T3.HY, fill=False, ec='white', lw=0.7, ls='--'))
    scalebar(ax, x1 - 4, y1 - 3, 20.0, '20 µm'); T3.style_empty(ax)
    for i, outline in enumerate((False, True)):
        zoom(box(fig, xa + wf + sep, ya + i * (hz + g), wz, hz), zooms[0], outline, bar=not outline)
    letter('a', ya)

    # ------------------------------------------------------------------ b: one column per day
    yb = ya + hf + 0.12                                      # top of the day names
    yi = yb + 0.18; hi_img = CW / k
    stretches = [SA.pick_stretch(dict(n=d['n'], good=d['good'], beh=d['beh'])) for d in days]; n_st = T3.STRETCH_S
    xs = [d['x1'][s:s + n_st] for d, s in zip(days, stretches)]; lo, hi = min(np.nanmin(x) for x in xs), max(np.nanmax(x) for x in xs); bar = 10 if hi - lo > 25 else 5
    t = np.arange(n_st)
    yt = yi + hi_img + 0.04
    ROWS = [('x', 'Axon', yt, 0.78), ('state', 'Behaviour\nstate', yt + 0.83, 0.30), ('face', 'Whisker\npad', yt + 1.17, 0.30), ('pupil', 'Pupil', yt + 1.51, 0.30)]
    for i, (day, s) in enumerate(zip(days, stretches)):
        col = T3.COL[i]; left = COLX[i]; sl = slice(s, s + n_st); b = day['beh']
        text(fig, left + CW / 2, yb + 0.08, SS.label(day['name'])[:5], fontsize=8, fontweight='bold', color=col)
        zoom(box(fig, left, yi, CW, hi_img), zooms[i], True, bar=(i == 0))
        run = np.nan_to_num(b['run'][sl]) > 0.5; edges = np.flatnonzero(np.diff(np.r_[0, run.astype(int), 0]))
        for key, name, top, hh in ROWS:
            ax = box(fig, left, top, CW, hh); T3.style_empty(ax)
            for e0, e1 in zip(edges[::2], edges[1::2]): ax.axvspan(e0 - 0.5, e1 - 0.5, color=RUNGREY, lw=0, zorder=0)
            ax.plot(t, day['x1'][sl] if key == 'x' else b[key][sl], color={'x': col, 'state': PC.INK}.get(key, PC.INK2), lw={'x': 0.7, 'state': 0.6}.get(key, 0.45)); ax.set_xlim(0, n_st)
            if key == 'x':
                ax.set_ylim(lo - 0.05 * (hi - lo), hi + 0.05 * (hi - lo))
                if i == 2:
                    ax.plot([n_st * 1.025] * 2, [lo, lo + bar], color=PC.INK, lw=1.2, clip_on=False, solid_capstyle='butt')
                    ax.annotate('%d %%' % bar, xy=(n_st * 1.045, lo + bar / 2), va='center', fontsize=6.5, annotation_clip=False)
            if i == 0: text(fig, LEFT - 0.07, top + hh / 2, name, ha='right', linespacing=1.1)
    yend = ROWS[-1][2] + ROWS[-1][3]
    ax.plot([n_st - 60, n_st], [-0.13, -0.13], color=PC.INK, lw=1.2, transform=ax.get_xaxis_transform(), clip_on=False, solid_capstyle='butt')
    text(fig, COLX[2] + CW * (1 - 30 / n_st), yend + 0.13, '1 min', fontsize=6.5)
    fig.legend(handles=[Patch(fc=RUNGREY, label='Running')], loc='center left', bbox_to_anchor=(LEFT / W_IN, 1 - (yend + 0.09) / H_IN), handlelength=1.2, handletextpad=0.5, borderaxespad=0, borderpad=0)
    letter('b', yb)

    # ------------------------------------------------------------------ c: correlation plots
    yc = yend + 0.42; hc = H_IN - yc - (0.62 if bars else 0.38); cx = [LEFT + i * (SW + SGAP) for i in range(3)]      # c and d: one row
    pts = []
    for d in days:
        o = d['o']; x = np.roll(d['beh']['state'], -int(o['lag'])); y = d['x1']; ok = np.isfinite(x) & np.isfinite(y)
        r = float(np.corrcoef(x[ok], y[ok])[0, 1]); assert abs(r - o['r']) < 0.005, (d['name'], r, o['r'])       # the plotted points give the quoted r
        pts.append((x, y, ok))
    xlim = [min(np.percentile(x[ok], 1.0) for x, y, ok in pts) - 0.2, max(np.percentile(x[ok], 99.5) for x, y, ok in pts) + 0.2]
    ylim = [min(np.percentile(y[ok], 0.5) for x, y, ok in pts) - 2, max(np.percentile(y[ok], 99.5) for x, y, ok in pts) + 6]
    for i, (day, (x, y, ok)) in (enumerate(zip(days, pts)) if not bars else []):
        o = day['o']; col = T3.COL[i]; ax = box(fig, cx[i], yc, SW, hc)
        text(fig, cx[i] + SW / 2, yc - 0.08, SS.label(day['name'])[:5], fontsize=7, fontweight='bold', color=col)
        ax.scatter(x[ok], y[ok], s=1.0, color=col, alpha=min(0.4, 1200.0 / ok.sum()), lw=0, rasterized=True)
        q = np.percentile(x[ok], np.linspace(0, 100, 11)); idx = np.where(ok, np.clip(np.digitize(x, q[1:-1]), 0, 9), -1)
        mx = np.array([x[idx == n].mean() for n in range(10)])
        my, lo_, hi_ = T3.deciles(y, day['beh']['state'], o['lag'], rng, relative=False)
        slope, icpt = np.polyfit(x[ok], y[ok], 1); xf = np.percentile(x[ok], [0.5, 99.5])
        ax.plot(xf, icpt + slope * xf, color=PC.INK, lw=0.8, zorder=3)
        ax.errorbar(mx, my, yerr=[my - lo_, hi_ - my], fmt='o', ms=2.6, mfc=PC.INK, mec='white', mew=0.3, ecolor=PC.INK, elinewidth=0.6, capsize=0, zorder=4)
        ax.set_xlim(*xlim); ax.set_ylim(*ylim); ax.set_xticks([-6, -3, 0])
        ax.text(0.04, 0.97, ('r = %.2f' % o['r']).replace('-', '−'), transform=ax.transAxes, fontsize=7, color=col, va='top')
        if i == 0: ax.set_ylabel('Axon activity\n(% of brightness)')
        else: ax.set_yticklabels([])
    if not bars: text(fig, cx[1] + SW / 2, yc + hc + 0.27, 'Behaviour state (a.u.)')
    letter('c', yc - 0.22)
    if bars: draw_bars(fig, days, yc, hc, cx)

    # ------------------------------------------------------------------ d: cross-correlogram
    xd = cx[2] + SW + 0.52
    lags = np.arange(-30, 31); ax = box(fig, xd, yc, W_IN - xd - 0.02, hc); curves = []
    for i, day in enumerate(days):
        o = day['o']; a = day['x1']; st = day['beh']['state']; n = len(a); cc = []
        for L in lags:                                            # axon at t against behaviour at t + L
            xa_ = a[max(0, -L): n - max(0, L)]; sb = st[max(0, L): n - max(0, -L)]; f = np.isfinite(xa_) & np.isfinite(sb); cc.append(np.corrcoef(xa_[f], sb[f])[0, 1])
        cc = np.array(cc); assert abs(cc[lags == o['lag']][0] - o['r']) < 0.005, (day['name'], cc[lags == o['lag']][0], o['r'])
        ax.plot(lags, cc, color=T3.COL[i], lw=1.3); curves.append(cc)
    at = [c[-1] for c in curves]; order = np.argsort(at)
    for lower, upper in zip(order[:-1], order[1:]): at[upper] = max(at[upper], at[lower] + 0.045)      # day names at the line ends must not overlap
    for i, day in enumerate(days): ax.text(31, at[i], SS.label(day['name'])[:5], color=T3.COL[i], va='center', fontsize=7, fontweight='bold')
    ax.axhline(0, color=PC.INK2, lw=0.5); ax.set_xlim(-30, 40); ax.spines['bottom'].set_bounds(-30, 30); ax.set_ylim(min(-0.2, np.min(curves) - 0.02), max(0.34, np.max(curves) + 0.02)); ax.set_xticks([-30, -20, -10, 0, 10, 20, 30]); ax.set_yticks([-0.2, 0, 0.2])
    ax.set_xlabel('Behaviour time relative to axon (s)', x=30 / 70); ax.set_ylabel('Correlation (r)', labelpad=1)
    text(fig, xd - 0.44, yc - 0.22, 'd', fontsize=10, fontweight='bold', ha='left', va='top')

    p = os.path.join(CP.OUT, 'fibre2_summary_paper%s%s%s%s.png' % ('_23min' if equal else '', '_nopupil' if nopupil else '', '' if legacy else '_lag0', '_bars' if bars else '')); fig.savefig(p, dpi=450); fig.savefig(p.replace('.png', '.pdf'), dpi=450); plt.close(fig); print(p)
    for d, s0 in zip(days, stretches):
        o = d['o']; x, st = d['x1'], d['beh']['state']; ok = np.isfinite(x) & np.isfinite(st); prof = []
        for L in range(-2, 4):
            a_, b_ = np.roll(st, -L), x; g = np.isfinite(a_) & np.isfinite(b_); prof.append(float(np.corrcoef(a_[g], b_[g])[0, 1]))
        print(SS.label(d['name']), '%.1f min | r %+.2f chance %.2f lag %+d | running only %+.2f (%.2f) | running %.0f %% | 5-min stretch from minute %.1f | r at lags -2..+3: %s' % (
            d['n'] / 60, o['r'], o['chance'], o['lag'], o['r_run'], o['chance_run'], 100 * np.nanmean(np.nan_to_num(d['beh']['run']) > 0.5), s0 / 60, ' '.join('%+.2f' % v for v in prof)))


if __name__ == '__main__':
    main(equal='equal' in sys.argv[1:], nopupil='nopupil' in sys.argv[1:], legacy='legacy' in sys.argv[1:], bars='bars' in sys.argv[1:])
