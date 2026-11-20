"""ROI outlines + FOV images of one recording (axon analysis/recording_figures).
The aggregated / xs ROI rows (accepted ROIs, in the order of the dF/F matrix) are matched to suite2p ROIs by position: xs 'centroid' = (y, x, plane) of the ROI, suite2p stat[i]['med'] = (y, x).
Outlines are drawn from the suite2p footprints (stat ypix / xpix), accepted ROIs coloured by class, every other suite2p ROI faint grey.  No movie is read.
"""
import os, csv, numpy as np
import xs_common_path  # noqa  (adds the cross_session folder)
import xs_common as xc
from contourpy import contour_generator

DB_SNAP = r'c:\Users\rbondarenko\projects\2P_Scripts\axon analysis\recordings_db\snapshot\sessions.csv'
DB = r'Z:\Group Members\Rima\Recordings_DB\sessions.csv'


def um_per_px(name):
    f = DB if os.path.exists(DB) else DB_SNAP
    for r in csv.DictReader(open(f, encoding='utf-8')):
        if r['session'] == name:
            try: return float(r['um_per_px_y']), float(r['um_per_px_x'])
            except Exception: return np.nan, np.nan
    return np.nan, np.nan


def roi_contour(ypix, xpix, pad=2):
    """closed outline(s) (list of (n,2) arrays in (x, y) pixel coordinates) of one footprint"""
    y0, x0 = ypix.min() - pad, xpix.min() - pad
    m = np.zeros((ypix.max() - ypix.min() + 1 + 2 * pad, xpix.max() - xpix.min() + 1 + 2 * pad), float)
    m[ypix - y0, xpix - x0] = 1.0
    lines = contour_generator(z=m).lines(0.5)
    return [np.column_stack([l[:, 0] + x0, l[:, 1] + y0]) for l in lines if len(l) > 2]


def load(name, centroid, tol=1.6):
    """-> dict(mean, maxp, vcorr (cropped to the valid area, origin = (y0, x0)), px (um per pixel y, x), acc (list of contour lists per xs row, None if unmatched), n_unmatched, rej (contours of the other ROIs),
              row_stat (suite2p index per xs row))"""
    p = os.path.join(xc.DATA_DIR, name, 'suite2p', 'plane0')
    ops = np.load(os.path.join(p, 'ops.npy'), allow_pickle=True).item()
    stat = np.load(os.path.join(p, 'stat.npy'), allow_pickle=True); ic = np.load(os.path.join(p, 'iscell.npy'))[:, 0] > 0
    yr, xr = [int(v) for v in ops['yrange']], [int(v) for v in ops['xrange']]
    full = np.asarray(ops['meanImg'], float); mx = ops.get('max_proj'); vc = ops.get('Vcorr')
    def crop_full(a):
        if a is None: return None
        a = np.asarray(a, float)
        if a.shape == full.shape: return a[yr[0]:yr[1], xr[0]:xr[1]]
        if a.shape == (yr[1] - yr[0], xr[1] - xr[0]): return a
        return None
    med = np.array([s['med'] for s in stat], float)              # (n, 2) y, x
    cen = np.asarray(centroid, float)[:, :2]
    row_stat = np.full(len(cen), -1, int); d_ = np.full(len(cen), np.nan)
    cand = np.where(ic)[0] if ic.sum() >= len(cen) else np.arange(len(stat))        # accepted ROIs first (curation may have added ROIs the iscell file does not know: then search all)
    for i, c in enumerate(cen):
        for pool in (cand, np.arange(len(stat))):
            dd = np.hypot(*(med[pool] - c).T); k = int(np.argmin(dd))
            if dd[k] <= tol: row_stat[i] = pool[k]; d_[i] = dd[k]; break
    # an ROI must not be claimed by two rows
    for k in np.unique(row_stat[row_stat >= 0]):
        rows = np.where(row_stat == k)[0]
        if len(rows) > 1:
            keep = rows[np.nanargmin(d_[rows])]
            for r in rows:
                if r != keep: row_stat[r] = -1
    oy, ox = yr[0], xr[0]
    def cont(i):
        s = stat[i]; cs = roi_contour(np.asarray(s['ypix'], int), np.asarray(s['xpix'], int))
        return [c - np.array([ox, oy]) for c in cs]
    acc = [cont(i) if i >= 0 else None for i in row_stat]
    used = set(row_stat[row_stat >= 0].tolist())
    rej = []
    for i in range(len(stat)):
        if i in used: continue
        if int(stat[i].get('inmerge', 0) or 0) > 0 and not ic[i]: continue      # constituents of a merged (accepted) ROI
        rej.append(cont(i))
    py, px = um_per_px(name)
    return dict(mean=full[yr[0]:yr[1], xr[0]:xr[1]], maxp=crop_full(mx), vcorr=crop_full(vc), px=(py, px), acc=acc, n_unmatched=int((row_stat < 0).sum()), rej=rej, row_stat=row_stat, d_match=d_,
                shape=(yr[1] - yr[0], xr[1] - xr[0]), n_stat=len(stat), n_iscell=int(ic.sum()))
