"""Two TIGHTER fixed outlines for the same-outline analysis, extracted from the registered movies in one pass.  (axon analysis/state_by_field)

    miniforge3\\python.exe -B fixed_roi_tight.py       (needs fixed_roi_extract.py's functions; Z: only read; results cached in 2P_cache/state_by_field/fixed_mask_<variant>_<recording>.npz)

variant 'roiunion' : the union of the suite2p ROIs used on 11-05 (the yellow outline of the earlier figures), carried to 11-06 and 11-09 with the displacement between the days
                     (the displacements of the local matching, relative to each other) and the pixel sizes of the days.
variant 'thincore' : the common core outline of fixed_roi_extract.py (fibre 2, visible on every recording), eroded by 1 um (2 cells of the 0.5 um grid), so the 1 um dilation that was added to it is taken off.
Both use the same surround and trace recipe as fixed_roi_extract.py (Fneu: > 2 px away, no suite2p ROI pixels, >= 350 px).
"""
import os
import numpy as np
from scipy import ndimage as ndi
import fixed_roi_extract as X
from fixed_roi_extract import SA, SS, CP, T3, sbf

ERODE_CELLS = 2


def mask_from_day1(mask1, S1, d1, Sk, dk):
    """pixels of recording k whose position, moved back to the frame of day 1 by the difference of the displacements, lies in the day-1 mask"""
    Ly, Lx = Sk.shape; yy, xx = np.indices((Ly, Lx)); off = np.asarray(dk, float) - np.asarray(d1, float)
    py = np.round((yy * Sk.py - off[0]) / S1.py).astype(int); px = np.round((xx * Sk.px - off[1]) / S1.px).astype(int)
    ok = (py >= 0) & (px >= 0) & (py < S1.shape[0]) & (px < S1.shape[1]); m = np.zeros((Ly, Lx), bool); m[ok] = mask1[py[ok], px[ok]]
    return m & Sk.valid


def main():
    res, geom, days = T3.load(); n0 = min(d['n'] for d in days); Mc = geom['M']; Mthin = ndi.binary_erosion(Mc, iterations=ERODE_CELLS)
    print('core outline %d cells = %.1f um2; thin core %d cells = %.1f um2' % (Mc.sum(), Mc.sum() * X.G ** 2, Mthin.sum(), Mthin.sum() * X.G ** 2), flush=True)
    S1 = SA.C.Sess(days[0]['name'], SA.INV, rois=True); mask1 = np.zeros(S1.shape, bool)
    for r in days[0]['o']['rois']: mask1[np.asarray(S1.stat[r]['ypix'], int), np.asarray(S1.stat[r]['xpix'], int)] = True
    mask1 = ndi.binary_fill_holes(mask1)
    for d in days:
        S = SA.C.Sess(d['name'], SA.INV, rois=True); name = d['name']; dd = sbf.bq.s2p_dir(name); binf = os.path.join(dd, 'data.bin'); ops = np.load(os.path.join(dd, 'ops.npy'), allow_pickle=True).item()
        Ly, Lx = int(ops['Ly']), int(ops['Lx']); n_file = os.path.getsize(binf) // (Ly * Lx * 2); F = np.load(os.path.join(dd, 'F.npy'), mmap_mode='r'); tca = np.asarray(sbf.xs_vars(name, ['tca'])['tca'], float)
        nfr = min(n_file, F.shape[1], len(tca)); t = tca[:nfr] - tca[0]; n_use = min(int(np.searchsorted(t, n0 + X.EXTRA_S)), nfr)
        stat = np.load(os.path.join(dd, 'stat.npy'), allow_pickle=True); taken = np.zeros((Ly, Lx), bool)
        for s in stat: taken[np.asarray(s['ypix'], int), np.asarray(s['xpix'], int)] = True
        masks = {'roiunion': mask_from_day1(mask1, S1, days[0]['o']['d'], S, d['o']['d']), 'thincore': X.mask_on_day(S, Mthin, d['o']['d'])}; regions = {}; info = {}
        for v, m in masks.items():
            ring, rad = X.ring_pixels(m, taken, S.valid); regions['F_' + v] = m; regions['N_' + v] = ring; info[v] = (int(m.sum()), m.sum() * S.px * S.py, int(ring.sum()), rad)
            print('%s %-9s: %d px = %.1f um2, surround %d px (out to %d px)' % (name[-11:], v, *info[v]), flush=True)
        tr = X.read_traces(binf, (Ly, Lx), n_use, regions)
        for v, m in masks.items():
            np.savez(os.path.join(sbf.CACHE, 'fixed_mask_%s_%s.npz' % (v, name)), F=tr['F_' + v].astype(np.float32), Fneu=tr['N_' + v].astype(np.float32), t=t[:n_use], mask=m, neu=regions['N_' + v], n_px=info[v][0], area=float(info[v][1]))
        print('%s: done' % name[-11:], flush=True)


if __name__ == '__main__':
    main()
