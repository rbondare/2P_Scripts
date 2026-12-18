"""The summary figure WITHOUT the 1-s bins: every sample at the 30 Hz imaging rate.  (axon analysis/state_by_field)

    miniforge3\\python.exe -B fibre2_summary_nobins.py      (same inputs as fibre2_summary_paper.py; Z: only read)

Same as `fibre2_summary_paper.py equal` (default = lag 0, pupil in the state but not shifted, first 22.9 min of each day) EXCEPT that nothing is averaged into 1-s bins:
  axon       = mean over the ROIs of the fibre of the standard ROI trace (F - 0.5 Fneu, minus its running median over +-150 s, / local brightness, x 100, Gaussian sigma 0.5 s), at every imaging frame
  behaviour  = value of the NEAREST camera frame (50 Hz) at every imaging frame (no averaging), each minus its running median over +-150 s, z-scored over the whole recording, PC1 of running /
               whisker pad / pupil (weights from the whole recording)
The 5-min stretch of panel b is the one of the 1-s figure.  r = Pearson over all samples at lag 0; chance = 95th percentile of |r| after 500 circular shifts (>= 60 s) of the axon.
Checks: the 1-s means of the 30 Hz axon trace reproduce the 1-s trace of the other figure exactly.
Output  plots/state_by_field/maxproj_fibres/fibre2_summary_paper_23min_lag0_nobins.png (+ .pdf)
"""
import os
import numpy as np
from scipy import ndimage as ndi
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
import fibre2_summary_paper as M
from fibre2_summary_paper import PC, SS, SA, CP, T3, YEL, RUNGREY, box, text, gray, scalebar, zoom, W_IN, H_IN, LEFT, SW, SGAP, CW, COLX
import sbf
import within as W
import pauses_look as PL
import pupil_timing_check as P

RATE = 30                                                   # samples per second (the imaging rate of these recordings: checked below)


def link0(x, y, seed, n=500):
    """r at lag 0 and the 95th percentile of |r| at lag 0 after circular shifts of >= 60 s of x"""
    ok = np.isfinite(x) & np.isfinite(y); x = np.where(ok, x - x[ok].mean(), 0.0); y = np.where(ok, y - y[ok].mean(), 0.0)
    x = x / (np.sqrt((x ** 2).sum()) + 1e-12); y = y / (np.sqrt((y ** 2).sum()) + 1e-12); rng = np.random.default_rng(seed); edge = 60 * RATE
    return float(np.dot(x, y)), float(np.percentile([abs(np.dot(np.roll(x, int(rng.integers(edge, len(x) - edge))), y)) for _ in range(n)], 95))


def series30(d, n0):
    """axon, behaviours and behaviour state at every imaging frame, first n0 seconds"""
    name, rois = d['name'], d['o']['rois']; R = W.load(name); fs, t = R['fs'], R['t']; nfr = len(t); dark = sbf.dark_level(name); dd = sbf.bq.s2p_dir(name)
    assert abs(fs - RATE) < 0.05, 'imaging rate %.3f Hz' % fs
    F = np.load(os.path.join(dd, 'F.npy'), mmap_mode='r'); Fn = np.load(os.path.join(dd, 'Fneu.npy'), mmap_mode='r')
    x = np.mean([sbf.trace(F[i, :nfr], Fn[i, :nfr], fs, dark) for i in rois], 0)
    n_full = int(t[-1]); good_s = ~R['bad5'][np.minimum((np.arange(n_full) // 300).astype(int), len(R['bad5']) - 1)]
    b1 = np.where(good_s, PL.bins(x, t, n_full), np.nan)[:n0]; ok = np.isfinite(b1) & np.isfinite(d['x1'][:n0])
    assert np.allclose(b1[ok], d['x1'][:n0][ok], atol=1e-4), 'the 1-s means of the 30 Hz trace differ from the 1-s trace'
    good = ~R['bad5'][np.minimum((t // 300).astype(int), len(R['bad5']) - 1)]; x = np.where(good, x, np.nan)
    raw, _ = P.behaviours(name, t)                                                              # nearest camera frame, no averaging
    parts = np.array([np.where(good, PL.slow_removed(raw[k], 1.0 / fs), np.nan) for k in ('run', 'whisker', 'pupil')]); okp = np.isfinite(parts).all(0)
    Z = np.where(okp, (parts - parts[:, okp].mean(1, keepdims=True)) / (parts[:, okp].std(1, keepdims=True) + 1e-12), 0.0)
    u = np.linalg.svd(Z[:, okp], full_matrices=False)[0]; pc = u[:, 0] if u[0, 0] >= 0 else -u[:, 0]; state = np.where(okp, pc @ Z, np.nan)
    m = int(np.searchsorted(t, n0)); cut = lambda v: np.asarray(v)[:m]
    return dict(t=cut(t), x=cut(x), state=cut(state), run=cut(raw['run']), whisker=cut(raw['whisker']), pupil=cut(raw['pupil']), weights=pc, dark=dark, frame_s=float(np.median(np.diff(t))))


def deciles(x, y, rng, nb=300):
    """mean axon in each tenth of the state with a 95 % interval from resampling 60-s blocks"""
    ok = np.isfinite(x) & np.isfinite(y); q = np.percentile(x[ok], np.linspace(0, 100, 11)); idx = np.where(ok, np.clip(np.digitize(x, q[1:-1]), 0, 9), -1)
    blk = (np.arange(len(x)) // (60 * RATE)).astype(int); nbk = blk.max() + 1; S = np.zeros((nbk, 10)); N = np.zeros((nbk, 10))
    for k in range(10):
        mk = idx == k; np.add.at(S[:, k], blk[mk], y[mk]); np.add.at(N[:, k], blk[mk], 1)
    est = lambda w: (w @ S) / np.maximum(w @ N, 1)
    boot = np.array([est(np.bincount(rng.integers(0, nbk, nbk), minlength=nbk).astype(float)) for _ in range(nb)])
    return est(np.ones(nbk)), np.percentile(boot, 2.5, 0), np.percentile(boot, 97.5, 0)


def main():
    PC.style(); res, geom, days = T3.load(); rng = np.random.default_rng(3)
    for d in days: d['beh'] = dict(d['beh'], state=M.state_run_face(d['name'], d['n'], pupil=True, advance=0)[0])       # the 1-s state of the lag-0 figure: only used to choose the 5-min stretch
    n0 = min(d['n'] for d in days); days1 = M.first_part(days, n0, lag0=True)
    stretches = [SA.pick_stretch(dict(n=d['n'], good=d['good'], beh=d['beh'])) for d in days1]
    D = [series30(d, n0) for d in days1]
    for k, (d, s) in enumerate(zip(days1, D)):
        run = np.nan_to_num(s['run']) > 0.5; s['r'], s['chance'] = link0(s['x'], s['state'], k); s['r_run'], s['chance_run'] = link0(np.where(run, s['x'], np.nan), np.where(run, s['state'], np.nan), k + 100)
        print('%s: frame period %.4f s | dark level %.2f counts | state weights run/whisker/pupil %s | 30 Hz: r %+.2f (chance %.2f), running only %+.2f (%.2f) | 1-s bins: r %+.2f (chance %.2f), running only %+.2f' % (
            SS.label(d['name']), s['frame_s'], s['dark'], np.round(s['weights'], 2), s['r'], s['chance'], s['r_run'], s['chance_run'], d['o']['r'], d['o']['chance'], d['o']['r_run']))
    fig = plt.figure(figsize=(W_IN, H_IN)); letter = lambda s, y: text(fig, 0.03, y, s, fontsize=10, fontweight='bold', ha='left', va='top')
    sess = [SA.C.Sess(d['name'], SA.INV, rois=True) for d in days1]; zooms = []
    for S, day in zip(sess, days1):
        im, (yy, xx) = T3.crop(S, geom['cen'] + day['d']); zooms.append((im, ndi.map_coordinates(T3.roi_image(S, day['o']['rois']), [yy, xx], order=1, mode='constant')))

    # ------------------------------------------------------------------ a: which axon (as in fibre2_summary_paper)
    S = sess[0]; full = np.where(S.valid, np.asarray(S.max_proj, float), np.nan); h, w = S.shape
    vy = np.flatnonzero(S.valid.mean(1) > 0.5); vx = np.flatnonzero(S.valid.mean(0) > 0.5)
    x0, x1, y0, y1 = (vx[0] + 1) * S.px, vx[-1] * S.px, (vy[0] + 1) * S.py, vy[-1] * S.py
    aspect, k, g = (x1 - x0) / (y1 - y0), T3.HX / T3.HY, 0.04; xa, ya, sep = 0.22, 0.05, 0.05
    wf = (W_IN - xa - 0.05 - sep + k * g / 2) / (1 + k / (2 * aspect)); hf = wf / aspect; hz = (hf - g) / 2; wz = hz * k
    ax = box(fig, xa, ya, wf, hf)
    ax.imshow(full, cmap=gray(), vmin=np.nanpercentile(full, 1), vmax=np.nanpercentile(full, 99.5), extent=[0, w * S.px, h * S.py, 0], aspect='auto', interpolation='bilinear')
    ax.set_xlim(x0, x1); ax.set_ylim(y1, y0)
    ax.contour(np.arange(w) * S.px, np.arange(h) * S.py, ndi.gaussian_filter(T3.roi_image(S, days1[0]['o']['rois']), 1.0), [0.5], colors=YEL, linewidths=0.7)
    cen = geom['cen'] + days1[0]['d']; ax.add_patch(Rectangle((cen[1] - T3.HX, cen[0] - T3.HY), 2 * T3.HX, 2 * T3.HY, fill=False, ec='white', lw=0.7, ls='--'))
    scalebar(ax, x1 - 4, y1 - 3, 20.0, '20 µm'); T3.style_empty(ax)
    for i, outline in enumerate((False, True)): zoom(box(fig, xa + wf + sep, ya + i * (hz + g), wz, hz), zooms[0], outline, bar=not outline)
    letter('a', ya)

    # ------------------------------------------------------------------ b: one column per day, 30 Hz
    yb = ya + hf + 0.12; yi = yb + 0.18; hi_img = CW / k; n_st = int(T3.STRETCH_S * RATE); sls = [slice(int(np.searchsorted(d30['t'], s)), int(np.searchsorted(d30['t'], s)) + n_st) for d30, s in zip(D, stretches)]      # the stretch of the 1-s figure, placed by the real frame times
    xs = [s['x'][sl] for s, sl in zip(D, sls)]; lo, hi = min(np.nanmin(v) for v in xs), max(np.nanmax(v) for v in xs); bar = 10 if hi - lo > 25 else 5
    t = np.arange(n_st); yt = yi + hi_img + 0.04
    ROWS = [('x', 'Axon', yt, 0.78), ('state', 'Behaviour\nstate', yt + 0.83, 0.30), ('whisker', 'Whisker\npad', yt + 1.17, 0.30), ('pupil', 'Pupil', yt + 1.51, 0.30)]
    for i, (day, s, sl) in enumerate(zip(days1, D, sls)):
        col = T3.COL[i]; left = COLX[i]
        text(fig, left + CW / 2, yb + 0.08, SS.label(day['name'])[:5], fontsize=8, fontweight='bold', color=col)
        zoom(box(fig, left, yi, CW, hi_img), zooms[i], True, bar=(i == 0))
        run = np.nan_to_num(s['run'][sl]) > 0.5; edges = np.flatnonzero(np.diff(np.r_[0, run.astype(int), 0]))
        for key, name, top, hh in ROWS:
            ax = box(fig, left, top, CW, hh); T3.style_empty(ax)
            for e0, e1 in zip(edges[::2], edges[1::2]): ax.axvspan(e0 - 0.5, e1 - 0.5, color=RUNGREY, lw=0, zorder=0)
            ax.plot(t, s[{'x': 'x'}.get(key, key)][sl], color={'x': col, 'state': PC.INK}.get(key, PC.INK2), lw={'x': 0.5, 'state': 0.3}.get(key, 0.3)); ax.set_xlim(0, n_st)
            if key == 'x':
                ax.set_ylim(lo - 0.05 * (hi - lo), hi + 0.05 * (hi - lo))
                if i == 2:
                    ax.plot([n_st * 1.025] * 2, [lo, lo + bar], color=PC.INK, lw=1.2, clip_on=False, solid_capstyle='butt'); ax.annotate('%d %%' % bar, xy=(n_st * 1.045, lo + bar / 2), va='center', fontsize=6.5, annotation_clip=False)
            if i == 0: text(fig, LEFT - 0.07, top + hh / 2, name, ha='right', linespacing=1.1)
    yend = ROWS[-1][2] + ROWS[-1][3]
    ax.plot([n_st - 60 * RATE, n_st], [-0.13, -0.13], color=PC.INK, lw=1.2, transform=ax.get_xaxis_transform(), clip_on=False, solid_capstyle='butt'); text(fig, COLX[2] + CW * (1 - 30.0 / T3.STRETCH_S), yend + 0.13, '1 min', fontsize=6.5)
    fig.legend(handles=[Patch(fc=RUNGREY, label='Running')], loc='center left', bbox_to_anchor=(LEFT / W_IN, 1 - (yend + 0.09) / H_IN), handlelength=1.2, handletextpad=0.5, borderaxespad=0, borderpad=0)
    letter('b', yb)

    # ------------------------------------------------------------------ c: every 30 Hz sample
    yc = yend + 0.42; hc = H_IN - yc - 0.38; cx = [LEFT + i * (SW + SGAP) for i in range(3)]; pts = []
    for s in D:
        x, y = s['state'], s['x']; ok = np.isfinite(x) & np.isfinite(y); r = float(np.corrcoef(x[ok], y[ok])[0, 1]); assert abs(r - s['r']) < 0.005, (r, s['r']); pts.append((x, y, ok))
    xlim = [min(np.percentile(x[ok], 1.0) for x, y, ok in pts) - 0.2, max(np.percentile(x[ok], 99.5) for x, y, ok in pts) + 0.2]
    ylim = [min(np.percentile(y[ok], 0.5) for x, y, ok in pts) - 2, max(np.percentile(y[ok], 99.5) for x, y, ok in pts) + 6]
    for i, (day, s, (x, y, ok)) in enumerate(zip(days1, D, pts)):
        col = T3.COL[i]; ax = box(fig, cx[i], yc, SW, hc); text(fig, cx[i] + SW / 2, yc - 0.08, SS.label(day['name'])[:5], fontsize=7, fontweight='bold', color=col)
        ax.scatter(x[ok], y[ok], s=0.5, color=col, alpha=0.06, lw=0, rasterized=True)
        q = np.percentile(x[ok], np.linspace(0, 100, 11)); idx = np.where(ok, np.clip(np.digitize(x, q[1:-1]), 0, 9), -1); mx = np.array([x[idx == n].mean() for n in range(10)])
        my, lo_, hi_ = deciles(x, y, rng); slope, icpt = np.polyfit(x[ok], y[ok], 1); xf = np.percentile(x[ok], [0.5, 99.5])
        ax.plot(xf, icpt + slope * xf, color=PC.INK, lw=0.8, zorder=3)
        ax.errorbar(mx, my, yerr=[my - lo_, hi_ - my], fmt='o', ms=2.6, mfc=PC.INK, mec='white', mew=0.3, ecolor=PC.INK, elinewidth=0.6, capsize=0, zorder=4)
        ax.set_xlim(*xlim); ax.set_ylim(*ylim); ax.set_xticks([-6, -3, 0]); ax.text(0.04, 0.97, ('r = %.2f' % s['r']).replace('-', '−'), transform=ax.transAxes, fontsize=7, color=col, va='top')
        if i == 0: ax.set_ylabel('Axon activity\n(% of brightness)')
        else: ax.set_yticklabels([])
    text(fig, cx[1] + SW / 2, yc + hc + 0.27, 'Behaviour state (a.u.)'); letter('c', yc - 0.22)

    # ------------------------------------------------------------------ d: cross-correlogram at 30 Hz resolution
    xd = cx[2] + SW + 0.52; Ls = np.arange(-30 * RATE, 30 * RATE + 1); ax = box(fig, xd, yc, W_IN - xd - 0.02, hc); curves = []
    for i, (day, s) in enumerate(zip(days1, D)):
        a, st = s['x'], s['state']; n = len(a); cc = []
        for L in Ls:
            xa_ = a[max(0, -L): n - max(0, L)]; sb = st[max(0, L): n - max(0, -L)]; f = np.isfinite(xa_) & np.isfinite(sb); cc.append(np.corrcoef(xa_[f], sb[f])[0, 1])
        cc = np.array(cc); assert abs(cc[Ls == 0][0] - s['r']) < 0.005; ax.plot(Ls / RATE, cc, color=T3.COL[i], lw=1.0); curves.append(cc)
    at = [c[-1] for c in curves]; order = np.argsort(at)
    for lower, upper in zip(order[:-1], order[1:]): at[upper] = max(at[upper], at[lower] + 0.045)
    for i, day in enumerate(days1): ax.text(31, at[i], SS.label(day['name'])[:5], color=T3.COL[i], va='center', fontsize=7, fontweight='bold')
    ax.axhline(0, color=PC.INK2, lw=0.5); ax.set_xlim(-30, 40); ax.spines['bottom'].set_bounds(-30, 30); ax.set_ylim(min(-0.2, np.min(curves) - 0.02), max(0.34, np.max(curves) + 0.02))
    ax.set_xticks([-30, -20, -10, 0, 10, 20, 30]); ax.set_yticks([-0.2, 0, 0.2]); ax.set_xlabel('Behaviour time relative to axon (s)', x=30 / 70); ax.set_ylabel('Correlation (r)', labelpad=1)
    text(fig, xd - 0.44, yc - 0.22, 'd', fontsize=10, fontweight='bold', ha='left', va='top')
    p = os.path.join(CP.OUT, 'fibre2_summary_paper_23min_lag0_nobins.png'); fig.savefig(p, dpi=300); fig.savefig(p.replace('.png', '.pdf'), dpi=300); plt.close(fig); print(p)
    for d, s in zip(days1, D):
        b1 = d['beh']['state']; xb = PL.bins(s['state'], s['t'], n0); ok = np.isfinite(xb) & np.isfinite(b1[:len(xb)])
        print(SS.label(d['name']), 'correlation of the 1-s means of the 30 Hz state with the 1-s state: %.2f' % np.corrcoef(xb[ok], b1[:len(xb)][ok])[0, 1])


if __name__ == '__main__':
    main()
