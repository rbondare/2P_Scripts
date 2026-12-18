"""Summary figure with ONE outline on all three days and the whisker pad as the only behaviour.  (axon analysis/state_by_field)

    miniforge3\\python.exe -B fibre2_fixed_roi.py [roiunion|core|thincore] [bars]     (needs fixed_roi_extract.py (core) or fixed_roi_tight.py (roiunion, thincore) to have run; Z: only read)
    roiunion = the 11-05 suite2p ROI union carried to the other days (21 um2, DEFAULT);  core = the common outline of the fibre (56 um2);  thincore = the core without its 1 um dilation
    default panel c = dots (one per second: whisker pad against axon, black = mean of each tenth of the whisker pad with a 95 % interval from 60-s blocks, line = least-squares fit, r at lag 0) and a pupil row under the whisker pad
    (pupil area, unshifted, minus its +-150 s running median like the whisker pad; shown only, it is not used in any r of the figure).  `bars` = panel c as bars instead: one group per behaviour (running, whisker pad, pupil, and the behaviour state = PC1 of the three, 1-s values, each minus its +-150 s median, z-scored, unshifted),
    r of the axon with each at lag 0 over all seconds (ONE bar per behaviour), ticks = chance; b then also shows the state, d is the axon against the state.  `runbars` = also a light bar per behaviour for the running seconds only.

Axon      = fluorescence of the SAME outline (core outline of fibre 2, placed on each day by its local-match displacement) read from the registered movie (fixed_roi_extract.py), then the standard trace:
            F - 0.5 Fneu (Fneu = surround of the outline), minus the running median over +-150 s, / local brightness x 100, Gaussian sigma 0.5 s, 1-s means.  Nothing is averaged over ROIs.
Behaviour = whisker pad only: log motion energy, 1-s means, minus its running median over +-150 s (no z-score, no pupil, no running, no PCA).  Running only marks the running seconds.
Panel a, right column (default): the max projections of the three days subtracted from each other in the window of b (11-05 - 11-06, 11-05 - 11-09, 11-06 - 11-09; red = first day only, blue = second day only),
same recipe as why_1106_images.py: image smoothed 0.4 um (invalid area filled with the median), z-scored with median / MAD over the valid area of the whole field, clipped at +-3 SD; the crops are the ones of b, placed on each day by
the displacement of the fibre (local match), not by the whole-field shift.  Flag `zoom` = the old two zoom-in tiles instead.
All at lag 0, first 22.9 min of each day.  Panel b: the 5-min stretch with the largest spread of the whisker pad (same rule as before, behaviour only).
a  where the outline sits   b  traces   c  correlation of axon and whisker pad, all seconds and running seconds only (ticks = chance)   d  the same correlation for behaviour shifted -30..+30 s (description)
Output  plots/state_by_field/maxproj_fibres/fibre2_fixed_roi[_variant][_dots].png (+ .pdf) and fibre2_fixed_roi[_variant]_numbers.csv
Checks printed: how the trace of the fixed outline compares with the mean of the suite2p ROIs; how r changes with the neuropil handling (surround of the outline / none / suite2p's Fneu of its ROIs).
"""
import os, sys, csv
import numpy as np
from scipy import ndimage as ndi
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
import fibre2_summary_paper as M
from fibre2_summary_paper import PC, SS, SA, CP, T3, YEL, RUNGREY, box, text, gray, scalebar, zoom, link0, LEFT, SW, SGAP, CW, COLX
import sbf
import within as W
import pauses_look as PL

ZOOMS = 'zoom' in sys.argv[1:]; BARS = 'bars' in sys.argv[1:]; RUNBARS = 'runbars' in sys.argv[1:]; BARS = BARS or RUNBARS; H_IN = 8.55 if BARS else 8.15
VARIANT = next((a for a in sys.argv[1:] if a in ('core', 'roiunion', 'thincore')), 'roiunion'); SUFFIX = '' if VARIANT == 'core' else '_' + VARIANT
M.H_IN = H_IN                                      # the helpers of fibre2_summary_paper place things on a page of this height


def axon_1s(name, F, Fn, t, R, n0):
    """standard trace (30 Hz) of F and Fn and its 1-s means for the first n0 s; NaN in flagged 5-min windows"""
    fs = R['fs']; x = sbf.trace(F, Fn, fs, sbf.dark_level(name)); n = int(t[-1])
    good = ~R['bad5'][np.minimum((np.arange(n) // 300).astype(int), len(R['bad5']) - 1)]
    return np.where(good, PL.bins(x, t, n), np.nan)[:n0]


def draw_dots(fig, D, yc, hc):
    """panel c: one scatter plot per day, x = whisker pad (1-s means minus +-150 s median), y = axon (1-s means), lag 0.  Black dots = mean of each tenth of the whisker pad (95 % interval: resampling 60-s blocks,
    300 times), line = least-squares fit through all seconds, r = Pearson r of all seconds.  Same recipe as the dots of the earlier panel c, with the whisker pad as the x variable."""
    rng = np.random.default_rng(3); pts = [(s['wh'], s['x1']) for s in D]; oks = [np.isfinite(x) & np.isfinite(y) for x, y in pts]
    xlim = [min(np.percentile(x[o], 0.2) for (x, y), o in zip(pts, oks)) - 0.15, max(np.percentile(x[o], 99.8) for (x, y), o in zip(pts, oks)) + 0.15]
    ylim = [min(np.percentile(y[o], 0.2) for (x, y), o in zip(pts, oks)) - 2, max(np.percentile(y[o], 99.8) for (x, y), o in zip(pts, oks)) + 4]
    cx = [LEFT + i * (SW + SGAP) for i in range(3)]
    for i, (s, (x, y), ok) in enumerate(zip(D, pts, oks)):
        col = T3.COL[i]; ax = box(fig, cx[i], yc, SW, hc); r = float(np.corrcoef(x[ok], y[ok])[0, 1]); assert abs(r - s['r']) < 0.005, (s['name'], r, s['r'])       # the dots give the quoted r
        text(fig, cx[i] + SW / 2, yc - 0.08, SS.label(s['name'])[:5], fontsize=7, fontweight='bold', color=col)
        ax.scatter(x[ok], y[ok], s=1.0, color=col, alpha=min(0.4, 1200.0 / ok.sum()), lw=0, rasterized=True)
        q = np.percentile(x[ok], np.linspace(0, 100, 11)); idx = np.where(ok, np.clip(np.digitize(x, q[1:-1]), 0, 9), -1); mx = np.array([x[idx == n].mean() for n in range(10)])
        my, lo_, hi_ = T3.deciles(y, x, 0, rng, relative=False)
        slope, icpt = np.polyfit(x[ok], y[ok], 1); xf = np.percentile(x[ok], [0.5, 99.5])
        ax.plot(xf, icpt + slope * xf, color=PC.INK, lw=0.8, zorder=3)
        ax.errorbar(mx, my, yerr=[my - lo_, hi_ - my], fmt='o', ms=2.6, mfc=PC.INK, mec='white', mew=0.3, ecolor=PC.INK, elinewidth=0.6, capsize=0, zorder=4)
        ax.set_xlim(*xlim); ax.set_ylim(*ylim); ax.set_xticks([t_ for t_ in range(int(np.ceil(xlim[0])), int(np.floor(xlim[1])) + 1)])
        ax.text(0.04, 0.97, ('r = %.2f' % r).replace('-', '−'), transform=ax.transAxes, fontsize=7, color=col, va='top')
        n_out = int((ok & ((x < xlim[0]) | (x > xlim[1]) | (y < ylim[0]) | (y > ylim[1]))).sum())
        print('  c %s: %d dots, %d outside the axes (not drawn); slope %+.2f %%/unit; whisker pad x range %.2f..%.2f, axon y range %.1f..%.1f' % (SS.label(s['name'])[:5], ok.sum(), n_out, slope, np.min(x[ok]), np.max(x[ok]), np.min(y[ok]), np.max(y[ok])))
        if i == 0: ax.set_ylabel('Axon activity\n(% of brightness)')
        else: ax.set_yticklabels([])
    text(fig, cx[1] + SW / 2, yc + hc + 0.27, 'Whisker pad (log motion, a.u.)')


PAIRS = [(0, 1), (0, 2), (1, 2)]                  # indices of the days subtracted in panel a: first minus second


def day_z(S, yy, xx):
    """max projection of one day for the difference tiles: invalid area filled with the median, smoothed 0.4 um (anti-alias, as in why_1106_images.py), z-scored with median / MAD over the valid area of the WHOLE field,
    clipped at +-3 SD, then read at the crop coordinates (yy, xx) of panel b; NaN outside the valid area"""
    a = np.asarray(S.max_proj, float); v = S.valid & np.isfinite(a); a = np.where(v, a, np.median(a[v])); a = ndi.gaussian_filter(a, (0.4 / S.py, 0.4 / S.px), mode='nearest')
    z = np.clip(SA.C.robust_z(a, v), -3.0, 3.0); ok = ndi.map_coordinates(v.astype(float), [yy, xx], order=0, mode='constant', cval=0.0) > 0.5
    return np.where(ok, ndi.map_coordinates(z, [yy, xx], order=1, mode='constant', cval=0.0), np.nan)


def diff_tiles(fig, sess, zooms, coords, x0, y0, wz, hz, g):
    """panel a, right column: first day minus second day for the three pairs, in the window of b.  Red = in the first day's image only, blue = in the second's only (z units, +-3).  Dark outline = the fixed outline."""
    z = [day_z(S, yy, xx) for S, (yy, xx) in zip(sess, coords)]; mk = zooms[0][1]; ext = [-T3.HX, T3.HX, T3.HY, -T3.HY]; cm = plt.get_cmap('RdBu_r').copy(); cm.set_bad('white')
    lab = [SS.label(S.name)[:5] if hasattr(S, 'name') else '' for S in sess]; rows = [['pair', 'r over the window', 'SD of the difference', 'r inside the outline', 'pixels window', 'pixels outline']]
    for t_, (a, b) in enumerate(PAIRS):
        dz = z[a] - z[b]; ok = np.isfinite(z[a]) & np.isfinite(z[b]); ins = ok & (mk > 0.5)
        r_all = float(np.corrcoef(z[a][ok], z[b][ok])[0, 1]); r_in = float(np.corrcoef(z[a][ins], z[b][ins])[0, 1])
        ax = box(fig, x0, y0 + t_ * (hz + g), wz, hz); im_ = ax.imshow(dz, cmap=cm, vmin=-3, vmax=3, extent=ext, aspect='auto', interpolation='bilinear')
        ax.contour(np.linspace(-T3.HX, T3.HX, dz.shape[1]), np.linspace(-T3.HY, T3.HY, dz.shape[0]), mk, [0.5], colors=PC.INK, linewidths=0.5); T3.style_empty(ax)
        ax.text(0.03, 0.95, '%s − %s' % (lab[a], lab[b]), transform=ax.transAxes, fontsize=6.5, va='top', ha='left', color=PC.INK)
        rows.append(['%s - %s' % (lab[a], lab[b]), '%.3f' % r_all, '%.3f' % np.nanstd(dz), '%.3f' % r_in, int(ok.sum()), int(ins.sum())])
        print('  image difference %s - %s: r %.2f over the window, %.2f inside the outline; SD of the difference %.2f' % (lab[a], lab[b], r_all, r_in, np.nanstd(dz)))
    top = y0 + (3 * hz + 2 * g) / 2 - 0.45; cax = box(fig, x0 + wz + 0.08, top, 0.07, 0.9); cb = fig.colorbar(im_, cax=cax, ticks=[-3, 0, 3]); cb.ax.set_yticklabels(['−3', '0', '+3']); cb.ax.tick_params(labelsize=6, length=2, pad=1); cb.outline.set_visible(False)
    text(fig, x0 + wz + 0.115, top - 0.09, 'SD', fontsize=6)
    return rows


BEH = [('Running', 'hp_run'), ('Whisker pad', 'wh'), ('Pupil', 'pu'), ('State', 'state')]      # hp_run = running share minus its +-150 s median; state = PC1 of the three (pupil unshifted)


def draw_bars4(fig, D, yc, hc):
    """panel c as bars: r (lag 0) of the axon (fixed outline) with each behaviour on its own over all seconds (one bar each; with `runbars` a second, light bar over the running seconds only); ticks = +-chance (95th percentile of |r| after circular shifts)"""
    step, hb = (3, 0.85) if RUNBARS else (1, 0.62)
    cx = [LEFT + i * (SW + SGAP) for i in range(3)]
    for i, s in enumerate(D):
        col = T3.COL[i]; ax = box(fig, cx[i], yc, SW, hc); text(fig, cx[i] + SW / 2, yc - 0.08, SS.label(s['name'])[:5], fontsize=7, fontweight='bold', color=col); one = s['bars']
        for g, (name, r, ch, rr, rch) in enumerate(one):
            for j, (rv, cv, a) in enumerate(((r, ch, 1.0), (rr, rch, 0.4))[:2 if RUNBARS else 1]):
                y = step * g + j; ax.barh(y, rv, height=hb, color=col, alpha=a, lw=0)
                for sg in (-cv, cv): ax.plot([sg, sg], [y - hb / 2, y + hb / 2], color=PC.INK, lw=0.7, zorder=3)
        ax.axvline(0, color=PC.INK2, lw=0.5); ax.set_xlim(-0.3, 0.7); ax.set_ylim(step * len(one) - (0.3 if RUNBARS else 0.5), -(0.7 if RUNBARS else 0.5)); ax.set_xticks([0, 0.3, 0.6]); ax.tick_params(axis='y', length=0)
        if i == 0: ax.set_yticks([step * g + (0.5 if RUNBARS else 0) for g in range(len(one))]); ax.set_yticklabels([o[0] for o in one], fontsize=6.5)
        else: ax.set_yticks([])
    text(fig, cx[1] + SW / 2, yc + hc + 0.27, 'Correlation with the axon (r)')
    fig.legend(handles=([Patch(fc='#555555', label='All seconds'), Patch(fc='#555555', alpha=0.4, label='Running only')] if RUNBARS else []) + [Line2D([], [], color=PC.INK, marker='|', ls='', ms=5, label='Chance (±)')], loc='lower left',
               bbox_to_anchor=(LEFT / M.W_IN, 0.004), ncol=3, fontsize=6, handlelength=0.9, columnspacing=0.8, borderaxespad=0, frameon=False)


def main():
    PC.style(); res, geom, days = T3.load(); n0 = min(d['n'] for d in days)
    D = []
    for d in days:
        name = d['name']; z = np.load(os.path.join(sbf.CACHE, ('fixed_mask_%s.npz' % name) if VARIANT == 'core' else ('fixed_mask_%s_%s.npz' % (VARIANT, name)))); R = W.load(name); t = z['t']; nu = len(t)
        dd = sbf.bq.s2p_dir(name); Fall = np.load(os.path.join(dd, 'Fneu.npy'), mmap_mode='r'); roi_fneu = np.mean([np.asarray(Fall[i, :nu], float) for i in d['o']['rois']], 0)
        F, Fn = z['F'].astype(float), z['Fneu'].astype(float)
        x1 = axon_1s(name, F, Fn, t, R, n0)                                                      # primary: surround of the outline
        alt = {'no neuropil subtraction': axon_1s(name, F, np.zeros(nu), t, R, n0), "suite2p's Fneu of its ROIs": axon_1s(name, F, roi_fneu, t, R, n0)}
        wh = SA.PL.slow_removed(d['beh']['face'])[:n0]; pu = SA.PL.slow_removed(d['beh']['pupil'])[:n0]; run = np.nan_to_num(d['beh']['run'][:n0]) > 0.5
        extra = {}
        if BARS: st_, wts = M.state_run_face(name, d['n'], pupil=True, advance=0); extra = dict(state=st_[:n0], weights=wts, hp_run=SA.PL.slow_removed(d['beh']['run'])[:n0])       # pupil at its own time (advance 0)
        D.append(dict(d=d, name=name, x1=x1, alt=alt, wh=wh, pu=pu, run=run, mask=z['mask'], area=float(z['area']), n_px=int(z['n_px']), roi_mean=d['x1'][:n0], **extra))
    stretches = [SA.pick_stretch(dict(n=n0, good=np.isfinite(s['x1']), beh=dict(state=s['wh']))) for s in D]
    rows = [['day', 'axon', 'seconds', 'n', 'r', 'chance']]; stats = []
    for k, s in enumerate(D):
        lab = SS.label(s['name'])[:5]; fin = np.isfinite(s['x1']) & np.isfinite(s['wh'])
        r, ch = link0(s['x1'], s['wh'], 7 * k); rr, rch = link0(np.where(s['run'], s['x1'], np.nan), np.where(s['run'], s['wh'], np.nan), 7 * k + 1)
        s['r'], s['ch'], s['rr'], s['rch'] = r, ch, rr, rch
        rows += [[lab, 'fixed outline', 'all', int(fin.sum()), '%.3f' % r, '%.3f' % ch], [lab, 'fixed outline', 'running only', int((fin & s['run']).sum()), '%.3f' % rr, '%.3f' % rch]]
        ro = s['roi_mean']; r_roi, ch_roi = link0(ro, s['wh'], 7 * k + 2); rr_roi, rch_roi = link0(np.where(s['run'], ro, np.nan), np.where(s['run'], s['wh'], np.nan), 7 * k + 3)
        rows += [[lab, 'mean of the suite2p ROIs', 'all', int(fin.sum()), '%.3f' % r_roi, '%.3f' % ch_roi], [lab, 'mean of the suite2p ROIs', 'running only', int((fin & s['run']).sum()), '%.3f' % rr_roi, '%.3f' % rch_roi]]
        ok = np.isfinite(s['x1']) & np.isfinite(ro)
        print('%s: outline %d px = %.1f um2 | whisker pad: r %+.2f (chance %.2f), running only %+.2f (%.2f) || suite2p ROI mean: %+.2f (%.2f), %+.2f (%.2f) || corr(trace of the outline, ROI mean) %.2f, SD %.1f vs %.1f %%' % (
            lab, s['n_px'], s['area'], r, ch, rr, rch, r_roi, ch_roi, rr_roi, rch_roi, np.corrcoef(s['x1'][ok], ro[ok])[0, 1], np.nanstd(s['x1']), np.nanstd(ro)))
        for nm, a in s['alt'].items():
            ra, ca = link0(a, s['wh'], 7 * k + 4); rra, rca = link0(np.where(s['run'], a, np.nan), np.where(s['run'], s['wh'], np.nan), 7 * k + 5)
            print('      neuropil = %-28s r %+.2f (%.2f), running only %+.2f (%.2f)' % (nm, ra, ca, rra, rca)); rows += [[lab, nm, 'all', int(fin.sum()), '%.3f' % ra, '%.3f' % ca], [lab, nm, 'running only', int((fin & s['run']).sum()), '%.3f' % rra, '%.3f' % rca]]
    if BARS:
        for k, s in enumerate(D):
            lab = SS.label(s['name'])[:5]; one = []
            for g, (bn, key) in enumerate(BEH):
                v = s[key]; fin = np.isfinite(s['x1']) & np.isfinite(v)
                r_, c_ = link0(s['x1'], v, 40 * k + 4 * g); rr_, rc_ = link0(np.where(s['run'], s['x1'], np.nan), np.where(s['run'], v, np.nan), 40 * k + 4 * g + 1)
                one.append((bn, r_, c_, rr_, rc_)); rows += [[lab, 'fixed outline, ' + bn, 'all', int(fin.sum()), '%.3f' % r_, '%.3f' % c_], [lab, 'fixed outline, ' + bn, 'running only', int((fin & s['run']).sum()), '%.3f' % rr_, '%.3f' % rc_]]
            s['bars'] = one; print('%s: %s' % (lab, ' | '.join('%s %+.2f (%.2f), running only %+.2f (%.2f)' % o for o in one))); print('      state weights (running / whisker pad / pupil): %s' % np.round(s['weights'], 2))
    with open(os.path.join(CP.OUT, 'fibre2_fixed_roi%s%s_numbers.csv' % (SUFFIX, '_bars' if BARS else '')), 'w', newline='') as fh: csv.writer(fh).writerows(rows)

    fig = plt.figure(figsize=(M.W_IN, H_IN)); letter = lambda s_, y: text(fig, 0.03, y, s_, fontsize=10, fontweight='bold', ha='left', va='top')
    sess = [SA.C.Sess(s['name'], SA.INV, rois=True) for s in D]; zooms = []; coords = []
    for S, s in zip(sess, D):
        im, (yy, xx) = T3.crop(S, geom['cen'] + s['d']['d']); coords.append((yy, xx)); zooms.append((im, ndi.map_coordinates(s['mask'].astype(float), [yy, xx], order=1, mode='constant')))
    # ------------------------------------------------------------------ a
    S = sess[0]; full = np.where(S.valid, np.asarray(S.max_proj, float), np.nan); h, w = S.shape
    vy = np.flatnonzero(S.valid.mean(1) > 0.5); vx = np.flatnonzero(S.valid.mean(0) > 0.5)
    x0, x1_, y0, y1 = (vx[0] + 1) * S.px, vx[-1] * S.px, (vy[0] + 1) * S.py, vy[-1] * S.py
    aspect, k_, g = (x1_ - x0) / (y1 - y0), T3.HX / T3.HY, 0.04; xa, ya, sep = 0.22, 0.05, 0.05
    n_t, cbw = (2, 0.0) if ZOOMS else (3, 0.36)                  # tiles in the right column (zoom-ins or difference images) and the width kept free for the colour bar
    wf = (M.W_IN - xa - 0.05 - sep - cbw + (n_t - 1) * k_ * g / n_t) / (1 + k_ / (n_t * aspect)); hf = wf / aspect; hz = (hf - (n_t - 1) * g) / n_t; wz = hz * k_
    ax = box(fig, xa, ya, wf, hf)
    ax.imshow(full, cmap=gray(), vmin=np.nanpercentile(full, 1), vmax=np.nanpercentile(full, 99.5), extent=[0, w * S.px, h * S.py, 0], aspect='auto', interpolation='bilinear'); ax.set_xlim(x0, x1_); ax.set_ylim(y1, y0)
    ax.contour(np.arange(w) * S.px, np.arange(h) * S.py, ndi.gaussian_filter(D[0]['mask'].astype(float), 1.0), [0.5], colors=YEL, linewidths=0.7)
    cen = geom['cen'] + D[0]['d']['d']; ax.add_patch(Rectangle((cen[1] - T3.HX, cen[0] - T3.HY), 2 * T3.HX, 2 * T3.HY, fill=False, ec='white', lw=0.7, ls='--'))
    scalebar(ax, x1_ - 4, y1 - 3, 20.0, '20 µm'); T3.style_empty(ax)
    if ZOOMS:
        for i, outline in enumerate((False, True)): zoom(box(fig, xa + wf + sep, ya + i * (hz + g), wz, hz), zooms[0], outline, bar=not outline)
    else:
        for S, s in zip(sess, D): S.name = s['name']
        drows = diff_tiles(fig, sess, zooms, coords, xa + wf + sep, ya, wz, hz, g)
        with open(os.path.join(CP.OUT, 'fibre2_fixed_roi%s_image_diff.csv' % SUFFIX), 'w', newline='') as fh: csv.writer(fh).writerows(drows)
    letter('a', ya)
    # ------------------------------------------------------------------ b
    yb = ya + hf + 0.12; yi = yb + 0.18; hi_img = CW / k_; n_st = T3.STRETCH_S; xs = [s['x1'][a:a + n_st] for s, a in zip(D, stretches)]
    lo, hi = min(np.nanmin(v) for v in xs), max(np.nanmax(v) for v in xs); bar = 10 if hi - lo > 25 else 5; t = np.arange(n_st); yt = yi + hi_img + 0.04
    ROWS = [('x1', 'Axon', yt, 0.95)] + ([('state', 'Behaviour\nstate', yt + 1.0, 0.42), ('wh', 'Whisker\npad', yt + 1.47, 0.42), ('pu', 'Pupil', yt + 1.94, 0.42)] if BARS else [('wh', 'Whisker\npad', yt + 1.0, 0.5), ('pu', 'Pupil', yt + 1.55, 0.5)])
    for i, (s, a) in enumerate(zip(D, stretches)):
        col = T3.COL[i]; left = COLX[i]; sl = slice(a, a + n_st)
        text(fig, left + CW / 2, yb + 0.08, SS.label(s['name'])[:5], fontsize=8, fontweight='bold', color=col); zoom(box(fig, left, yi, CW, hi_img), zooms[i], True, bar=(i == 0))
        run = s['run'][sl]; edges = np.flatnonzero(np.diff(np.r_[0, run.astype(int), 0]))
        for key, name, top, hh in ROWS:
            ax = box(fig, left, top, CW, hh); T3.style_empty(ax)
            for e0, e1 in zip(edges[::2], edges[1::2]): ax.axvspan(e0 - 0.5, e1 - 0.5, color=RUNGREY, lw=0, zorder=0)
            ax.plot(t, s[key][sl], color=col if key == 'x1' else PC.INK, lw=0.7 if key == 'x1' else 0.5); ax.set_xlim(0, n_st)
            if key == 'x1':
                ax.set_ylim(lo - 0.05 * (hi - lo), hi + 0.05 * (hi - lo))
                if i == 2: ax.plot([n_st * 1.025] * 2, [lo, lo + bar], color=PC.INK, lw=1.2, clip_on=False, solid_capstyle='butt'); ax.annotate('%d %%' % bar, xy=(n_st * 1.045, lo + bar / 2), va='center', fontsize=6.5, annotation_clip=False)
            if i == 0: text(fig, LEFT - 0.07, top + hh / 2, name, ha='right', linespacing=1.1)
    yend = ROWS[-1][2] + ROWS[-1][3]
    ax.plot([n_st - 60, n_st], [-0.13, -0.13], color=PC.INK, lw=1.2, transform=ax.get_xaxis_transform(), clip_on=False, solid_capstyle='butt'); text(fig, COLX[2] + CW * (1 - 30 / n_st), yend + 0.13, '1 min', fontsize=6.5)
    fig.legend(handles=[Patch(fc=RUNGREY, label='Running')], loc='center left', bbox_to_anchor=(LEFT / M.W_IN, 1 - (yend + 0.09) / H_IN), handlelength=1.2, handletextpad=0.5, borderaxespad=0, borderpad=0)
    letter('b', yb)
    # ------------------------------------------------------------------ c: dots (default) or bars (one group per behaviour)
    yc = yend + 0.42; hc = H_IN - yc - (0.62 if BARS else 0.38)
    (draw_bars4 if BARS else draw_dots)(fig, D, yc, hc)
    letter('c', yc - 0.22)
    # ------------------------------------------------------------------ d: cross-correlogram
    xd = COLX[0] + 3 * SW + 2 * SGAP + 0.52 - LEFT + LEFT; xd = LEFT + 3 * SW + 2 * SGAP + 0.52; lags = np.arange(-30, 31); ax = box(fig, xd, yc, M.W_IN - xd - 0.02, hc); curves = []
    for i, s in enumerate(D):
        a_, st = s['x1'], s['state' if BARS else 'wh']; n = len(a_); cc = []
        for L in lags:
            xa_ = a_[max(0, -L): n - max(0, L)]; sb = st[max(0, L): n - max(0, -L)]; f = np.isfinite(xa_) & np.isfinite(sb); cc.append(np.corrcoef(xa_[f], sb[f])[0, 1])
        cc = np.array(cc); assert abs(cc[lags == 0][0] - (s['bars'][3][1] if BARS else s['r'])) < 0.005; ax.plot(lags, cc, color=T3.COL[i], lw=1.3); curves.append(cc)
    at = [c_[-1] for c_ in curves]; order = np.argsort(at)
    for lower, upper in zip(order[:-1], order[1:]): at[upper] = max(at[upper], at[lower] + 0.045)
    for i, s in enumerate(D): ax.text(31, at[i], SS.label(s['name'])[:5], color=T3.COL[i], va='center', fontsize=7, fontweight='bold')
    ax.axhline(0, color=PC.INK2, lw=0.5); ax.set_xlim(-30, 40); ax.spines['bottom'].set_bounds(-30, 30); ax.set_ylim(min(-0.2, np.min(curves) - 0.02), max(0.34, np.max(curves) + 0.02))
    ax.set_xticks([-30, -20, -10, 0, 10, 20, 30]); ax.set_yticks([-0.2, 0, 0.2]); ax.set_xlabel(('Behaviour' if BARS else 'Whisker pad') + ' time relative to axon (s)', x=30 / 70); ax.set_ylabel('Correlation (r)', labelpad=1)
    text(fig, xd - 0.44, yc - 0.22, 'd', fontsize=10, fontweight='bold', ha='left', va='top')
    p = os.path.join(CP.OUT, 'fibre2_fixed_roi%s%s.png' % (SUFFIX, ('_bars' + ('_running' if RUNBARS else '')) if BARS else '_dots')); fig.savefig(p, dpi=450); fig.savefig(p.replace('.png', '.pdf'), dpi=450); plt.close(fig); print(p)
    print('5-min stretches start at minute', ['%.1f' % (a / 60) for a in stretches])


if __name__ == '__main__':
    main()
