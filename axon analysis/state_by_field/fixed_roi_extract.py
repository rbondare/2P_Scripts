"""The SAME outline on every day: fluorescence of one fixed mask read from each day's registered movie.  (axon analysis/state_by_field)

    miniforge3\\python.exe -B fixed_roi_extract.py       (Z: only read; results cached in 2P_cache/state_by_field/fixed_mask_<recording>.npz)

Mask   = the core outline of maxproj_fibre_core.py (pixels of fibre 2 that are on the fibre on EVERY recording, 55.8 um2, grid of 0.5 um cells of the source recording), placed on each day with the
         displacement found by the local image matching of that day (`o['d']`, the one used for the crops and for choosing the suite2p ROIs).  Pixels of the day whose position falls into the mask.
F      = plain mean of the mask pixels in every frame of data.bin (the registered movie of suite2p); no pixel weighting.
Fneu   = mean of a surround of the mask, built as suite2p does for its own ROIs: pixels more than 2 px from the mask, not belonging to ANY suite2p ROI of that recording, inside the imaged area, the
         ring grown in steps of 1 px until it holds >= 350 pixels.
Frames = from the first imaging frame up to the end of the first 22.9 min + 160 s (so the +-150 s running medians at the end of the window see real data), or the end of the recording.
Validation (printed): the same code applied to an existing suite2p ROI, with suite2p's pixel weights, reproduces F.npy; with its ring it gives a Fneu that follows Fneu.npy.
"""
import os, sys, time
import numpy as np
from scipy import ndimage as ndi

import fibre2_summary_paper as M                 # puts the analysis folders on the path and loads the project modules
from fibre2_summary_paper import SA, SS, CP, T3
import sbf
import within as W

G = CP.G
EXTRA_S, MIN_NEU, INNER = 160.0, 350, 2
FRAME_BYTES_PER_PX = 2


def mask_on_day(S, Mc, d):
    """boolean (Ly, Lx) mask of the pixels of this recording whose position, moved by the day's displacement d (um), lies in the common outline Mc"""
    Ly, Lx = S.shape; yy, xx = np.indices((Ly, Lx))
    gi = np.round((yy * S.py - d[0]) / G).astype(int); gj = np.round((xx * S.px - d[1]) / G).astype(int)
    ok = (gi >= 0) & (gj >= 0) & (gi < Mc.shape[0]) & (gj < Mc.shape[1]); m = np.zeros((Ly, Lx), bool); m[ok] = Mc[gi[ok], gj[ok]]
    return m & S.valid


def ring_pixels(mask, taken, valid, min_px=MIN_NEU, inner=INNER):
    """surround as suite2p builds it: > inner px from the mask, not in `taken` (all ROI pixels), inside the imaged area, grown in 1 px steps until it holds >= min_px pixels"""
    dist = ndi.distance_transform_edt(~mask); r = inner + 1
    while True:
        ring = (dist > inner) & (dist <= r) & ~taken & valid
        if ring.sum() >= min_px or r > 80: return ring, r
        r += 1


def read_traces(binf, shape, n_use, regions, workers=8, chunk=500):
    """mean over each region (boolean = plain mean, float = weights) per frame of data.bin.  Only the band of rows that holds the regions is read, frame by frame with explicit reads,
    several chunks of frames in parallel (memory-mapping row slices over the network share was far too slow)"""
    from concurrent.futures import ThreadPoolExecutor
    Ly, Lx = shape; allm = np.zeros(shape, bool)
    for m in regions.values(): allm |= (m > 0)
    ys = np.where(allm.any(1))[0]; y0, y1 = int(ys.min()), int(ys.max()) + 1; h = y1 - y0; frame_bytes = Ly * Lx * 2
    sel = {k: (m[y0:y1] > 0) for k, m in regions.items()}; wts = {k: (m[y0:y1][sel[k]].astype(np.float64) if m.dtype != bool else None) for k, m in regions.items()}
    out = {k: np.zeros(n_use) for k in regions}

    def work(a):
        b = min(a + chunk, n_use); buf = np.empty((h, Lx), np.int16)
        with open(binf, 'rb', buffering=0) as f:
            for i in range(a, b):
                f.seek(i * frame_bytes + y0 * Lx * 2); f.readinto(buf)
                for k in regions:
                    v = buf[sel[k]]; out[k][i] = v.mean() if wts[k] is None else float(v @ wts[k])
        return a
    with ThreadPoolExecutor(workers) as ex: list(ex.map(work, range(0, n_use, chunk)))
    return out


def extract(d, S, Mc, n0):
    name = d['name']; dd = sbf.bq.s2p_dir(name); binf = os.path.join(dd, 'data.bin'); ops = np.load(os.path.join(dd, 'ops.npy'), allow_pickle=True).item()
    Ly, Lx = int(ops['Ly']), int(ops['Lx']); assert S.shape == (Ly, Lx), (S.shape, Ly, Lx)
    n_file = os.path.getsize(binf) // (Ly * Lx * FRAME_BYTES_PER_PX); F = np.load(os.path.join(dd, 'F.npy'), mmap_mode='r'); tca = np.asarray(sbf.xs_vars(name, ['tca'])['tca'], float)
    nfr = min(n_file, F.shape[1], len(tca)); t = tca[:nfr] - tca[0]; n_use = int(np.searchsorted(t, n0 + EXTRA_S))
    print('%s: frames in data.bin %d, F.npy %d, time base %d -> %d used (%.1f s)' % (name[-11:], n_file, F.shape[1], len(tca), n_use, t[min(n_use, nfr) - 1]), flush=True)
    n_use = min(n_use, nfr)
    stat = np.load(os.path.join(dd, 'stat.npy'), allow_pickle=True); taken = np.zeros((Ly, Lx), bool)
    for s in stat: taken[np.asarray(s['ypix'], int), np.asarray(s['xpix'], int)] = True
    mask = mask_on_day(S, Mc, d['o']['d']); neu, rad = ring_pixels(mask, taken, S.valid)
    print('   mask: %d px = %.1f um2 (pixel %.3f x %.3f um), surround: %d px (out to %d px)' % (mask.sum(), mask.sum() * S.px * S.py, S.px, S.py, neu.sum(), rad), flush=True)
    t0 = time.time(); tr = read_traces(binf, (Ly, Lx), n_use, {'F': mask, 'Fneu': neu}); print('   read in %.0f s' % (time.time() - t0), flush=True)
    # validation on an existing ROI of this recording
    r = d['o']['rois'][0]; s = stat[r]; pm = np.zeros((Ly, Lx), bool); pm[np.asarray(s['ypix'], int), np.asarray(s['xpix'], int)] = True
    lam = np.zeros((Ly, Lx), np.float32); lam[np.asarray(s['ypix'], int), np.asarray(s['xpix'], int)] = np.asarray(s['lam'], float) / np.asarray(s['lam'], float).sum()
    ringr, radr = ring_pixels(pm, taken, S.valid); nv = 4000
    v = read_traces(binf, (Ly, Lx), nv, {'w': lam, 'ring': ringr}); Fn = np.load(os.path.join(dd, 'Fneu.npy'), mmap_mode='r')
    print('   validation on ROI %d (first %d frames): own F with suite2p weights vs F.npy: r %.5f, max |difference| %.2f counts (F is %.1f); own surround vs Fneu.npy: r %.3f (mean %.1f vs %.1f)' % (
        r, nv, np.corrcoef(v['w'], F[r, :nv])[0, 1], np.abs(v['w'] - np.asarray(F[r, :nv])).max(), np.mean(F[r, :nv]), np.corrcoef(v['ring'], Fn[r, :nv])[0, 1], v['ring'].mean(), np.mean(Fn[r, :nv])), flush=True)
    np.savez(os.path.join(sbf.CACHE, 'fixed_mask_%s.npz' % name), F=tr['F'].astype(np.float32), Fneu=tr['Fneu'].astype(np.float32), t=t[:n_use], mask=mask, neu=neu, n_px=int(mask.sum()), area=float(mask.sum() * S.px * S.py))
    return tr


def main():
    res, geom, days = T3.load(); n0 = min(d['n'] for d in days); Mc = geom['M']
    for d in days:
        S = SA.C.Sess(d['name'], SA.INV, rois=True); extract(d, S, Mc, n0)


if __name__ == '__main__':
    main()
