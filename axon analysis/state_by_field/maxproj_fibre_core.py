"""The part of a max-projection fibre that is visible on EVERY recording, zoomed in, and its coupling with behaviour.  (axon analysis/state_by_field)

    RANK=2 miniforge3\\python.exe -B maxproj_fibre_core.py        (needs maxproj_fibres.pkl; Z: only read)

Why: fibre 2 is clear on 11-04 / 11-05 / 11-06 / 11-11 but on 11-09 only its bright swelling and the first few um of the arm can be seen, so a number from the whole outline may
mostly come from invisible ground.  The outline of maxproj_fibres (ridge mask of the source recording) is cut down to the pixels where the ridge strength, moved onto every recording with
the local match shift (+-1 um tolerance), is at least VIS_MIN (50 %) of the source strength on ALL recordings (smoothed over 3.5 um); stretches shorter than 3 um are dropped.  suite2p ROIs with >= 50 % of their pixels inside that
core (dilated 1 um) are the fibre; trace, behaviour state, r, chance exactly as in maxproj_fibre_coupling.py.
Output  plots/state_by_field/maxproj_fibres/  core_rank<k>.txt, core_rank<k>_zoom.png (the crops, check them), core_rank<k>_coupling.png (visibility along the fibre + r whole fibre vs core)
"""
import os, sys, csv, pickle
import numpy as np
from scipy import ndimage as ndi
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sbf
import sets as SS
import same_axon_three_days as SA
import maxproj_fibres as MF
import maxproj_fibre_coupling as CP

OUT, G = MF.OUT, MF.G
RANK = int(os.environ.get('RANK', '2')); TAG = 'core_rank%d' % RANK
RECS = CP.RECS
VIS_MIN, SMOOTH_PX, DIL_PX = 0.5, 7, 2           # 7 grid px = 3.5 um; 2 px = 1 um
MIN_SEG_UM = 3.0                                  # a visible stretch shorter than this (a stray piece far along the outline) is dropped
INK, INK2 = CP.INK, CP.INK2
CACHE = os.path.join(sbf.CACHE, TAG + '.pkl')


def log(t):
    print(t, flush=True); open(os.path.join(OUT, TAG + '.txt'), 'a').write(t + '\n')


def ratio_along(c, Pt, d):
    """ridge strength (max within +-1 um) at every outline pixel moved by d in recording Pt, as a fraction of the source's mean ridge strength; NaN outside the imaged field"""
    Rt = ndi.maximum_filter(Pt['ridge'], size=5)
    i2 = np.round(c['ii'] + d[0] / G).astype(int); j2 = np.round(c['jj'] + d[1] / G).astype(int)
    ok = (i2 >= 0) & (j2 >= 0) & (i2 < Rt.shape[0]) & (j2 < Rt.shape[1])
    out = np.full(len(i2), np.nan); out[ok] = Rt[i2[ok], j2[ok]] / c['vis']
    inside = np.zeros(len(i2), bool); inside[ok] = Pt['m'][i2[ok], j2[ok]]
    out[~inside] = np.nan
    return out


def core_of(c, ratios):
    """boolean per outline pixel: visible (>= VIS_MIN, smoothed) on every recording"""
    score = np.nanmin(np.vstack([np.nan_to_num(r, nan=0.0) for r in ratios.values()]), 0)
    shp = (c['ii'].max() + 4, c['jj'].max() + 4); sc = np.zeros(shp); cnt = np.zeros(shp); sc[c['ii'], c['jj']] = score; cnt[c['ii'], c['jj']] = 1.0
    sm = ndi.uniform_filter(sc, SMOOTH_PX) / np.maximum(ndi.uniform_filter(cnt, SMOOTH_PX), 1e-9)
    keep = sm[c['ii'], c['jj']] >= VIS_MIN
    a = along(c); idx = np.flatnonzero(keep); idx = idx[np.argsort(a[idx])]; cut = np.flatnonzero(np.diff(a[idx]) > 1.5); st = np.r_[0, cut + 1]; en = np.r_[cut, len(idx) - 1]
    for i, j in zip(st, en):
        if a[idx[j]] - a[idx[i]] + G < MIN_SEG_UM: keep[idx[i:j + 1]] = False
    return keep


def segments(c):
    """stretches (um along the outline) that contain visible-on-every-recording pixels, gaps > 1.5 um split them"""
    a = np.sort(along(c)[KEEP]); cut = np.flatnonzero(np.diff(a) > 1.5); st = np.r_[0, cut + 1]; en = np.r_[cut, len(a) - 1]
    return [(float(a[i]), float(a[j])) for i, j in zip(st, en)]


def along(c):
    """position along the outline's long axis (um, 0 = one end) and the principal axis"""
    pts = np.c_[c['ii'], c['jj']] * G; pts = pts - pts.mean(0); w, v = np.linalg.eigh(np.cov(pts.T)); a = pts @ v[:, 1]
    return a - a.min()


def zoom_figure(c, M_core, res, Ds, half=11.0, n=240):
    cen_src = np.array([c['ii'][KEEP].mean() * G, c['jj'][KEEP].mean() * G])
    cm = plt.get_cmap('gray').copy(); cm.set_bad('black'); ext = [-half, half, half, -half]
    fig, axs = plt.subplots(3, len(RECS), figsize=(2.75 * len(RECS), 9.6)); tab = SS.sessions_table()
    for j, name in enumerate(RECS):
        S = SA.C.Sess(name, SA.INV, rois=True); d = Ds[name]; centre = cen_src + d
        ys = centre[0] + np.linspace(-half, half, n); xs = centre[1] + np.linspace(-half, half, n); yy, xx = np.meshgrid(ys / S.py, xs / S.px, indexing='ij')
        valid = ndi.map_coordinates(S.valid.astype(float), [yy, xx], order=0, mode='constant', cval=0.0) > 0.5
        im = ndi.map_coordinates(np.nan_to_num(np.asarray(S.max_proj, float), nan=0.0), [yy, xx], order=1, mode='constant', cval=0.0); im = np.where(valid, im, np.nan)
        vmin, vmax = np.nanpercentile(im, 1), np.nanpercentile(im, 99.7)
        gi = (ys[:, None] - d[0]) / G + 0 * xs[None, :]; gj = (xs[None, :] - d[1]) / G + 0 * ys[:, None]
        core = ndi.map_coordinates(M_core.astype(float), [gi, gj], order=0, mode='constant', cval=0.0)
        o = res[name]; ok = 'skip' not in o
        for i in range(3):
            ax = axs[i, j]; ax.set_xticks([]); ax.set_yticks([]); ax.imshow(im, cmap=cm, vmin=vmin, vmax=vmax, extent=ext)
            if i == 1 and core.max() > 0: ax.contour(np.linspace(-half, half, n), np.linspace(-half, half, n), core, [0.5], colors='#ffd400', linewidths=1.0)
            if i == 2 and ok:
                m = SA.mask_crop(dict(S=S), o['rois'], centre, half, n)
                if m.max() > 0: ax.contour(np.linspace(-half, half, n), np.linspace(-half, half, n), m, [0.5], colors='#00e5ff', linewidths=0.9)
            if i == 0: ax.set_title('%s\n%s' % (SS.label(name), ('%d ROIs, r %+.2f (chance %.2f)' % (len(o['rois']), o['r'], o['chance'])) if ok else o['skip'][:40]), fontsize=8.5)
            if j == 0: ax.set_ylabel(['max projection', 'max projection + visible part (yellow)', 'max projection + suite2p ROIs used (cyan)'][i], fontsize=8.5)
            if i == 2 and j == 0: ax.plot([half - 12, half - 2], [half - 1.5, half - 1.5], color='w', lw=2); ax.text(half - 7, half - 2.5, '10 um', color='w', ha='center', va='bottom', fontsize=8)
    fig.suptitle('Fibre %d, the part visible on every recording (ridge >= %.0f %% of the source on all of them): %.0f um crops, each on its own contrast, black = outside the imaged field' % (RANK, 100 * VIS_MIN, 2 * half), fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.96)); fig.savefig(os.path.join(OUT, TAG + '_zoom.png'), dpi=85); plt.close(fig)


def coupling_figure(c, ratios, res, whole):
    a = along(c); edges = np.arange(0, a.max() + 1.0, 1.0); mid = edges[:-1] + 0.5
    fig, axs = plt.subplots(2, 1, figsize=(12.5, 9.2), gridspec_kw=dict(height_ratios=[1, 1.15]))
    ax = axs[0]
    for name in RECS:
        r = ratios[name]; prof = [np.nanmean(r[(a >= lo) & (a < lo + 1.0)]) if np.isfinite(r[(a >= lo) & (a < lo + 1.0)]).any() else np.nan for lo in edges[:-1]]
        ax.plot(mid, prof, color=CP.DAYCOL[name[11:17]], lw=1.4, label=SS.label(name), ls='-' if name != RECS[0] else '-')
    kp = a[KEEP]
    for lo, hi in segments(c): ax.axvspan(lo, hi + G, color='#ffd400', alpha=0.25, lw=0)
    ax.axhline(VIS_MIN, color=INK2, lw=0.8, ls='--'); ax.set_xlabel('position along the outline (um)'); ax.set_ylabel('ridge strength / source')
    ax.set_title('Visible on every recording (yellow, ridge >= %.0f %% of the source): %s of the %.0f um outline.\nOn 11-09 (pink) the arm beyond ~10 um is gone' % (100 * VIS_MIN, ' + '.join('%.0f-%.0f um' % sg for sg in segments(c)), np.ptp(a) + G), fontsize=9.5, loc='left')
    ax.legend(fontsize=7.5, ncol=4, frameon=False); [ax.spines[s].set_visible(False) for s in ('top', 'right')]
    ax = axs[1]
    for i, name in enumerate(RECS):
        o, w = res[name], whole.get(name)
        if w is not None and 'skip' not in w: ax.bar(i - 0.2, w['r'], 0.36, color='#bdbdbd'); ax.text(i - 0.2, w['r'] + (0.015 if w['r'] >= 0 else -0.015), '%+.2f' % w['r'], ha='center', va='bottom' if w['r'] >= 0 else 'top', fontsize=7.5, color=INK2)
        if 'skip' in o: ax.text(i + 0.2, 0.02, 'no ROI', ha='center', fontsize=8, color=INK2); continue
        ax.bar(i + 0.2, o['r'], 0.36, color=CP.DAYCOL[name[11:17]]); ax.plot([i + 0.02, i + 0.38], [o['chance']] * 2, color=INK, lw=1.8)
        ax.text(i + 0.2, o['r'] + (0.015 if o['r'] >= 0 else -0.015), '%+.2f' % o['r'], ha='center', va='bottom' if o['r'] >= 0 else 'top', fontsize=8.5)
    ax.axhline(0, color=INK2, lw=0.6); ax.set_xticks(range(len(RECS))); ax.set_ylim(-0.25, 0.85)
    ax.set_xticklabels(['%s\n%s' % (SS.label(n), '%d ROIs, running %.0f %%' % (len(res[n]['rois']), res[n]['pct_run']) if 'skip' not in res[n] else 'no ROI in the visible part') for n in RECS], fontsize=8)
    ax.set_ylabel('r with behaviour state'); [ax.spines[s].set_visible(False) for s in ('top', 'right')]
    ax.set_title(TITLE, fontsize=9.5, loc='left', wrap=True)
    fig.suptitle('Grey = whole outline (as before), colour = visible part only; black tick = chance (95th percentile after shifting the behaviour in time)', fontsize=9, y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.97)); fig.savefig(os.path.join(OUT, TAG + '_coupling.png'), dpi=110); plt.close(fig)


TITLE = 'r of the visible part with behaviour'
KEEP = None


def main():
    global KEEP, TITLE
    open(os.path.join(OUT, TAG + '.txt'), 'w').write('')
    z = pickle.load(open(MF.CACHE, 'rb')); tab = SS.sessions_table()
    rows = MF.summarise(None, z['cands'], z['names'], tab); c = rows[RANK - 1]['rep']
    Ds = {n: CP.shift_for(c, n)[0] for n in RECS}
    ratios = {}
    for n in RECS:
        Pt = MF.prep(n); ratios[n] = ratio_along(c, Pt, Ds[n]); print('visibility along the outline', SS.label(n), flush=True)
    KEEP = core_of(c, ratios)
    M_core = np.zeros((c['ii'].max() + 4, c['jj'].max() + 4), bool); M_core[c['ii'][KEEP], c['jj'][KEEP]] = True; M_core = ndi.binary_dilation(M_core, iterations=DIL_PX)
    log('fibre %d (%.0f um outline of %s): %d of %d outline pixels visible on all %d recordings (%.0f um long)' % (RANK, c['length'], SS.label(c['src']), KEEP.sum(), len(KEEP), len(RECS), np.ptp(along(c)[KEEP]) + G))
    if os.path.isfile(CACHE) and '--cached' in sys.argv: res = pickle.load(open(CACHE, 'rb'))
    else:
        res = {n: CP.one(c, M_core, n, k) for k, n in enumerate(RECS)}; pickle.dump(res, open(CACHE, 'wb'))
    whole = pickle.load(open(CP.CACHE, 'rb')).get(RANK, {})
    log('recording      ROIs(acc)  area   r      chance  lag  r run   chance  %run  axon SD  per-ROI r median [min, max]      whole outline: r (chance)')
    for n in RECS:
        o, w = res[n], whole.get(n)
        wt = '%+.2f (%.2f)' % (w['r'], w['chance']) if w is not None and 'skip' not in w else '-'
        if 'skip' in o: log('%-13s %s     %s' % (SS.label(n), o['skip'], wt)); continue
        rr = np.array(o['roi_r'], float)
        log('%-13s %3d(%2d)  %5.1f  %+.2f  %.2f   %+d   %+.2f  %.2f   %3.0f   %5.1f %%   %+.2f [%+.2f, %+.2f]            %s' % (SS.label(n), len(o['rois']), sum(o['accepted']), o['area'], o['r'], o['chance'], o['lag'], o['r_run'], o['chance_run'], o['pct_run'], o['sd_pct'],
                                                                                                      np.nanmedian(rr), np.nanmin(rr), np.nanmax(rr), wt))
    pickle.dump(dict(cen=np.array([c['ii'][KEEP].mean() * G, c['jj'][KEEP].mean() * G]), Ds=Ds, M=M_core), open(CACHE.replace('.pkl', '_geom.pkl'), 'wb'))
    log('visible part = outline stretches %s um (of %.0f um)' % (', '.join('%.0f-%.0f' % sg for sg in segments(c)), np.ptp(along(c)) + G))
    TITLE = 'r of the visible part (colour) next to the whole outline (grey): ' + ', '.join('%s %+.2f' % (SS.label(n)[:5] if n[11:17] != RECS[0][11:17] or True else '', res[n]['r']) for n in RECS if 'skip' not in res[n])
    zoom_figure(c, M_core, res, Ds); coupling_figure(c, ratios, res, whole)


if __name__ == '__main__':
    main()
