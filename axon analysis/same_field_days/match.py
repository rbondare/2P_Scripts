"""Stage 1a: register the recordings of each set to the set's reference and match their accepted ROIs  (axon analysis/same_field_days)

    miniforge3\\envs\\suite2p_venv\\python.exe -B match.py [set ...]        no argument = all sets of sets.py
    miniforge3\\envs\\suite2p_venv\\python.exe -B match.py --similarity     every pair of recordings of one animal: how similar are the fields (fov_similarity.csv)

Differences from axon analysis/fov_matching (which is only read, not changed):
  * the feature images are clipped at +-3 SD before the correlation: one very bright blob decided the shift of the earlier registration, which put axons
    1-3 um off between recordings that are weeks apart (11-05 14:23 vs 11-12 14:08: 12 of 61 matched with the old shift, 31 of 59 with the clipped one);
  * after the global shift the shift is refined, and an affine correction is fitted to the matched ROI centroids; it is only kept when it increases the
    number of matches (and its linear part is close to the identity);
  * an axon counts only when it is matched to the reference in EVERY recording of the set and the matched ROIs of the other recordings overlap each other
    (IoU >= 0.1), so the chain through the reference is consistent.
Convention (as fov_register): p_ref = M p_B + t, p = (y, x) in um measured from the centre of the recording's pixel (0, 0).
Output  axon analysis/plots/same_field_days/<set>/  axons.csv, registration.csv, check_overlays.png;  cache C:\\Users\\rbondarenko\\2P_cache\\same_field_days\\<set>_match.pkl
"""
import os, sys, csv, math, pickle, itertools, argparse
import numpy as np
from scipy import ndimage as ndi
import sets as SS
import fov_common as fc, fov_register as fr, fov_roi_match as rm

CLIP, FG, DIL_UM, IOU_MIN = 3.0, rm.FG, 0.75, 0.2
N_NULL = 20
AGREE_IOU = 0.1                     # ROIs of one axon in two non-reference recordings must overlap (IoU) at least this much: the chain through the reference is consistent
BLOB_R = fc.BLOB_R


# ------------------------------------------------------------------------------------------------ one recording
class Rec:
    def __init__(self, name):
        self.name = name; self.S = fc.Sess(name, SS.inventory()); self.info = SS.info(name)
        f = fr.features(self.S)
        self.F = {k: (np.clip(v[0], -CLIP, CLIP), v[1]) for k, v in f.items()}
        self.M = np.eye(2); self.t = np.zeros(2)
        self.acc = np.flatnonzero(self.S.accepted)

    def masks(self, dil=DIL_UM):
        return rm.dilate(rasterise(self.S, self.M, self.t, self.acc), int(round(dil / FG)))

    def rect(self): return rm.fov_rect(self.S, self.t)


def rasterise(S, M, t, ids):
    """cell sets (absolute 0.25 um cell indices of the reference frame) of the ROIs `ids`: (roi, ci, cj, mask), like fov_roi_match.rasterise but for p_ref = M p_B + t"""
    Mi = np.linalg.inv(M); out = []
    for i in ids:
        yy, xx, _ = S.roi_pix(i)
        y0, y1, x0, x1 = yy.min(), yy.max(), xx.min(), xx.max()
        loc = np.zeros((y1 - y0 + 1, x1 - x0 + 1), bool); loc[yy - y0, xx - x0] = True
        corners = np.array([[(y0 - .5) * S.py, (x0 - .5) * S.px], [(y0 - .5) * S.py, (x1 + .5) * S.px], [(y1 + .5) * S.py, (x0 - .5) * S.px], [(y1 + .5) * S.py, (x1 + .5) * S.px]])
        cr = corners @ M.T + t
        ci = np.arange(int(np.ceil(cr[:, 0].min() / FG)), int(np.floor(cr[:, 0].max() / FG)) + 1); cj = np.arange(int(np.ceil(cr[:, 1].min() / FG)), int(np.floor(cr[:, 1].max() / FG)) + 1)
        m = None
        if len(ci) and len(cj):
            Y, X = np.meshgrid(ci * FG, cj * FG, indexing='ij'); P = np.stack([Y.ravel(), X.ravel()], 1)
            Pb = (P - t) @ Mi.T
            py_ = np.round(Pb[:, 0] / S.py).astype(int) - y0; px_ = np.round(Pb[:, 1] / S.px).astype(int) - x0
            ok = (py_ >= 0) & (py_ < loc.shape[0]) & (px_ >= 0) & (px_ < loc.shape[1])
            mm = np.zeros(len(P), bool); mm[ok] = loc[py_[ok], px_[ok]]; m = mm.reshape(len(ci), len(cj))
        if m is None or not m.any():                       # ROI smaller than one cell: its centroid cell
            c = M @ np.array([yy.mean() * S.py, xx.mean() * S.px]) + t
            ci = np.array([int(round(c[0] / FG))]); cj = np.array([int(round(c[1] / FG))]); m = np.ones((1, 1), bool)
        out.append((int(i), ci, cj, m))
    return out


def centroid(mk):
    """(y, x) um of a cell set"""
    i, ci, cj, m = mk; a, b = np.nonzero(m)
    return np.array([ci[a].mean() * FG, cj[b].mean() * FG])


def iou_cells(m1, m2):
    """intersection over union of two cell sets (same absolute grid)"""
    def box(mk):
        _, ci, cj, m = mk; a, b = np.nonzero(m); return set(zip((ci[a]).tolist(), (cj[b]).tolist()))
    s1, s2 = box(m1), box(m2); u = len(s1 | s2)
    return len(s1 & s2) / u if u else 0.0


# ------------------------------------------------------------------------------------------------ registration
def global_shift(FA, FB, min_overlap=0.4):
    """t (um): position of B's pixel (0, 0) in A's frame, from the axon-scale and vessel-scale features (masked NCC on the 0.5 um grid)"""
    rs = {}
    for k in fr.FEATS: rs[k], N = fr.masked_ncc(FA[k][0], FA[k][1], FB[k][0], FB[k][1])
    mA, mB = FA['axon'][1], FB['axon'][1]
    rc = 0.5 * (rs['axon'] + rs['vessel']); ok = N >= min_overlap * min(mA.sum(), mB.sum())
    pk = fr.top_peaks(rc, ok, mB.shape, fr.CG, k=2)
    (i, dy, dx, r) = pk[0]; Hb, Wb = mB.shape
    return dict(t=np.array([(i[0] - (Hb - 1) + dy) * fr.CG, (i[1] - (Wb - 1) + dx) * fr.CG]), r=float(r), r_axon=float(rs['axon'][i]), r_vessel=float(rs['vessel'][i]),
                overlap=float(N[i] / min(mA.sum(), mB.sum())), r2=float(pk[1][3]) if len(pk) > 1 else float('nan'))


def run(ma, ra, mb, rb, shift_um=(0.0, 0.0), iou_min=IOU_MIN):
    """Hungarian matching of two ROI mask lists (reference frame); ROIs must lie fully in the other recording's field. -> (evaluable A, evaluable B, [(a, b, iou)])"""
    shb = (rb[0] + shift_um[0], rb[1] + shift_um[0], rb[2] + shift_um[1], rb[3] + shift_um[1])
    ea = np.where(rm.in_rect(ma, shb))[0]; eb = np.where(rm.in_rect(mb, ra, shift_um=shift_um))[0]
    cv = rm.Canvas(min(ra[0], rb[0]) - 30, max(ra[1], rb[1]) + 30, min(ra[2], rb[2]) - 30, max(ra[3], rb[3]) + 30)
    sh = (int(round(shift_um[0] / FG)), int(round(shift_um[1] / FG)))
    Ma = cv.sparse([ma[k] for k in ea]); Mb = cv.sparse([mb[k] for k in eb], shift=sh)
    mt = rm.match(Ma, Mb, ea, eb, iou_min)
    return ea, eb, [(int(ea[a]), int(eb[b]), v) for a, b, v in mt]


def chance(ma, ra, mb, rb, n=N_NULL, seed=1):
    rng = np.random.default_rng(seed); out = []
    for _ in range(n):
        ang, rad = rng.uniform(0, 2 * np.pi), rng.uniform(6, 25)
        e1, e2, m2 = run(ma, ra, mb, rb, (rad * np.sin(ang), rad * np.cos(ang)))
        if min(len(e1), len(e2)): out.append(len(m2) / min(len(e1), len(e2)))
    return (float(np.mean(out)), float(np.std(out))) if out else (float('nan'), float('nan'))


def fit_affine(cB, cA, max_dev=0.05, min_pairs=12, min_spread_um=10.0):
    """cA ~ L cB + u by least squares with outlier rejection; returns (L, u, n, rms) or None when the linear part is not close to the identity / data too few"""
    cB, cA = np.asarray(cB), np.asarray(cA)
    keep = np.ones(len(cB), bool)
    for _ in range(4):
        if keep.sum() < min_pairs: return None
        X = np.c_[cB[keep], np.ones(keep.sum())]; sol, *_ = np.linalg.lstsq(X, cA[keep], rcond=None)
        L, u = sol[:2].T, sol[2]; res = np.linalg.norm(cA - (cB @ L.T + u), axis=1)
        keep = res < max(1.5, 3 * np.median(res[keep]))
    sd = cB[keep].std(0)
    if keep.sum() < min_pairs or sd.min() < min_spread_um or np.abs(L - np.eye(2)).max() > max_dev: return None
    return L, u, int(keep.sum()), float(np.sqrt(np.mean(res[keep] ** 2)))


def translation_fit(cB, cA):
    d = np.asarray(cA) - np.asarray(cB)
    return np.eye(2), np.median(d, 0), len(d), float(np.sqrt(np.mean((d - np.median(d, 0)) ** 2)))


def align(ref, rec, verbose=True):
    """global shift -> translation refinement -> affine; each step is kept only when it increases the number of matched ROIs"""
    g = global_shift(ref.F, rec.F); rec.M = np.eye(2); rec.t = g['t'].copy()
    ma, ra = ref.masks(), ref.rect(); steps = []

    def count():
        mb = rec.masks(); ea, eb, mt = run(ma, ra, mb, rec.rect())
        return len(mt), len(ea), len(eb), mt, mb

    n0, na, nb, mt, mb = count(); steps.append(('global shift', n0))
    for name, fit in (('translation', translation_fit), ('affine', fit_affine)):
        if len(mt) < 6: break
        cA = [centroid(ma[a]) for a, b, v in mt]; cB = [centroid(mb[b]) for a, b, v in mt]
        f = fit(cB, cA)
        if f is None: steps.append((name + ' (not fitted)', n0)); continue
        L, u, npair, rms = f
        old = (rec.M.copy(), rec.t.copy())
        rec.M = L @ rec.M; rec.t = L @ rec.t + u
        n1, na1, nb1, mt1, mb1 = count()
        if n1 >= n0 + max(1, int(0.02 * min(na1, nb1))):
            n0, na, nb, mt, mb = n1, na1, nb1, mt1, mb1; steps.append((name, n1))
        else:
            rec.M, rec.t = old; steps.append((name + ' (no gain: %d)' % n1, n0))
    if verbose: print('   %s -> ref: r %.2f, %s' % (rec.info['label'], g['r'], '; '.join('%s %d' % s for s in steps)), flush=True)
    return dict(g=g, steps=steps, n_match=n0, n_a=na, n_b=nb, matches=mt, masks=mb)


# ------------------------------------------------------------------------------------------------ independent check of the alignment (image only, no ROIs)
def feature_grid(rec, grid=0.25):
    f = fr.features(rec.S, grid=grid)['axon']
    return np.clip(f[0], -CLIP, CLIP), f[1]


def warp_grid(img, S, M, t, shape, grid, order=1, cval=0.0):
    """resample a recording's image (rows y with S.py um, cols x with S.px um) onto the reference grid (cell (i, j) at (i grid, j grid) um in the reference frame)"""
    Mi = np.linalg.inv(M)
    yy, xx = np.meshgrid(np.arange(shape[0]) * grid, np.arange(shape[1]) * grid, indexing='ij')
    py = Mi[0, 0] * (yy - t[0]) + Mi[0, 1] * (xx - t[1]); px = Mi[1, 0] * (yy - t[0]) + Mi[1, 1] * (xx - t[1])
    return ndi.map_coordinates(img, [py / S.py, px / S.px], order=order, mode='constant', cval=cval, prefilter=False)


def warp_feature(rec, shape, grid=0.25):
    """the feature image of `rec` on the reference grid (its own feature grid has the recording's pixel (0, 0) at the origin)"""
    A, m = feature_grid(rec, grid)
    Mi = np.linalg.inv(rec.M)
    yy, xx = np.meshgrid(np.arange(shape[0]) * grid, np.arange(shape[1]) * grid, indexing='ij')
    py = (Mi[0, 0] * (yy - rec.t[0]) + Mi[0, 1] * (xx - rec.t[1])) / grid; px = (Mi[1, 0] * (yy - rec.t[0]) + Mi[1, 1] * (xx - rec.t[1])) / grid
    w = ndi.map_coordinates(A, [py, px], order=1, mode='constant', cval=0.0, prefilter=False)
    mk = ndi.map_coordinates(m.astype(float), [py, px], order=1, mode='constant', cval=0.0, prefilter=False) > 0.99
    return w, mk


def tile_residual(A, mA, B, mB, ny=3, nx=5, search_um=3.0, grid=0.25, min_frac=0.7):
    """each tile of B is shifted by up to +-search_um to find its best correlation with A: residual local shifts (um) and correlations after the alignment"""
    H, W = A.shape; s = int(round(search_um / grid)); res = []
    for iy in range(ny):
        for ix in range(nx):
            y0, y1, x0, x1 = iy * H // ny, (iy + 1) * H // ny, ix * W // nx, (ix + 1) * W // nx
            tp, mk = B[y0:y1, x0:x1], mB[y0:y1, x0:x1] & mA[y0:y1, x0:x1]
            if mk.mean() < min_frac: continue
            best = (-2, 0, 0)
            for dy in range(-s, s + 1, 2):
                for dx in range(-s, s + 1, 2):
                    if y0 + dy < 0 or x0 + dx < 0 or y1 + dy > H or x1 + dx > W: continue
                    seg = A[y0 + dy:y1 + dy, x0 + dx:x1 + dx]; ms = mk & mA[y0 + dy:y1 + dy, x0 + dx:x1 + dx]
                    if ms.mean() < 0.8 * mk.mean(): continue
                    u, v = seg[ms], tp[ms]
                    if u.std() == 0 or v.std() == 0: continue
                    c = np.corrcoef(u, v)[0, 1]
                    if c > best[0]: best = (c, dy * grid, dx * grid)
            if best[0] > -2: res.append(best)
    return np.array(res)


# ------------------------------------------------------------------------------------------------ one set
def blob_in_ref(ref):
    """position (um) of the bright blob landmark of fov_matching in the reference frame of this set, or None (RB22: landmark not known)"""
    if not ref.name.startswith('AnimalRB24'): return None
    b = Rec(SS.REF1520) if ref.name != SS.REF1520 else ref
    if b is not ref:
        g = global_shift(b.F, ref.F)           # position of ref's pixel (0, 0) in the 1520 frame
        return np.array(fc.LM) - g['t']
    return np.array(fc.LM)


def match_set(key, verbose=True):
    S = SS.SETS[key]; names = SS.members(key); ref = Rec(S['ref'])
    recs = {S['ref']: ref}
    for n in names:
        if n not in recs: recs[n] = Rec(n)
    blob = blob_in_ref(ref)
    if verbose: print('== %s  reference %s  blob in reference frame %s' % (S['title'], ref.info['label'], 'none' if blob is None else '(%.1f, %.1f) um' % tuple(blob)), flush=True)
    ma, ra = ref.masks(), ref.rect()
    al = {}
    for n in names:
        if n == S['ref']: continue
        al[n] = align(ref, recs[n], verbose)
    # drop ROIs on the blob (reference ROIs) - it is not an axon
    cents = {i: centroid(m) for i, m in enumerate(ma)}
    on_blob = {i for i, c in cents.items() if blob is not None and np.hypot(*(c - blob)) < BLOB_R}
    # per-recording matches to the reference: ref mask index -> rec mask index
    mp = {n: {a: (b, v) for a, b, v in al[n]['matches']} for n in al}
    ref_ids = [m[0] for m in ma]
    members_ = [n for n in S['sessions'] if n != S['ref']]
    shared, lost = [], dict(not_in_view=0, not_matched=0, blob=0, disagree=0)
    for i in range(len(ma)):
        if i in on_blob: lost['blob'] += 1; continue
        if not all(rm.in_rect([ma[i]], recs[n].rect())[0] for n in members_): lost['not_in_view'] += 1; continue
        if not all(i in mp[n] for n in members_): lost['not_matched'] += 1; continue
        mbs = {n: al[n]['masks'][mp[n][i][0]] for n in members_}
        if any(iou_cells(mbs[p], mbs[q]) < AGREE_IOU for p, q in itertools.combinations(members_, 2)): lost['disagree'] += 1; continue
        shared.append(i)
    # same-day / chance numbers per recording
    stats = []
    for n in al:
        mb, rb = al[n]['masks'], recs[n].rect()
        cm, cs = chance(ma, ra, mb, rb)
        d = al[n]; nmin = min(d['n_a'], d['n_b'])
        stats.append(dict(session=n, label=recs[n].info['label'], r=d['g']['r'], r_axon=d['g']['r_axon'], r_vessel=d['g']['r_vessel'], r_second_peak=d['g']['r2'], overlap=d['g']['overlap'],
                          ty=recs[n].t[0], tx=recs[n].t[1], affine_dev=float(np.abs(recs[n].M - np.eye(2)).max()), n_acc=len(recs[n].acc), n_in_view_ref=d['n_a'], n_in_view_rec=d['n_b'],
                          n_matched=d['n_match'], frac_of_smaller=d['n_match'] / nmin if nmin else float('nan'), chance_mean=cm, chance_sd=cs, steps='; '.join('%s %d' % s for s in d['steps'])))
        if verbose: print('   %s: matched %d of %d / %d  (chance %.2f +- %.2f)' % (recs[n].info['label'], d['n_match'], d['n_a'], d['n_b'], cm, cs), flush=True)
    # sort axons left -> right (x), then y
    shared.sort(key=lambda i: (round(cents[i][1], 0), cents[i][0]))
    axons = []
    for k, i in enumerate(shared):
        row = dict(axon=k + 1, y_um=float(cents[i][0]), x_um=float(cents[i][1]), area_um2=float(ma[i][3].sum() * FG * FG), ref_roi=int(ma[i][0]))
        for n in names:
            if n == S['ref']: row[n] = int(ma[i][0]); continue
            row[n] = int(al[n]['masks'][mp[n][i][0]][0]) if i in mp[n] else -1
        axons.append(row)
    # fibres: shared ROIs whose (dilated) reference masks touch lie on the same fibre and are not independent
    par = list(range(len(shared)))
    def find(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for p_, q_ in itertools.combinations(range(len(shared)), 2):
        if iou_cells(ma[shared[p_]], ma[shared[q_]]) > 0: par[find(p_)] = find(q_)
    roots = {}
    for k in range(len(shared)): roots.setdefault(find(k), len(roots) + 1)
    for k, a in enumerate(axons): a['fibre'] = roots[find(k)]
    lost['fibres'] = len(roots)
    # extras matched or not (no requirement)
    if verbose: print('   shared axons: %d   (left out: %s)' % (len(axons), ', '.join('%s %d' % kv for kv in lost.items() if kv[0] != 'fibres')) + '  on %d separate fibres' % lost['fibres'], flush=True)
    return dict(key=key, title=S['title'], names=names, ref=S['ref'], recs=recs, align=al, stats=stats, axons=axons, lost=lost, blob=blob, blob_ids=sorted(on_blob), ref_masks=ma,
                transforms={n: (recs[n].M.copy(), recs[n].t.copy()) for n in names})


def write_set(R):
    out = os.path.join(SS.OUT, R['key']); os.makedirs(out, exist_ok=True)
    names = R['names']; labs = {n: R['recs'][n].info['label'] for n in names}
    with open(os.path.join(out, 'axons.csv'), 'w', newline='') as f:
        cols = ['axon', 'fibre', 'y_um', 'x_um', 'area_um2'] + ['suite2p_roi ' + labs[n] for n in names]
        w = csv.writer(f); w.writerow(cols)
        for a in R['axons']: w.writerow([a['axon'], a['fibre'], '%.2f' % a['y_um'], '%.2f' % a['x_um'], '%.2f' % a['area_um2']] + [a[n] for n in names])
    with open(os.path.join(out, 'registration.csv'), 'w', newline='') as f:
        cols = list(R['stats'][0].keys()); w = csv.DictWriter(f, fieldnames=cols); w.writeheader()
        for s in R['stats']: w.writerow({k: ('%.3f' % v if isinstance(v, float) else v) for k, v in s.items()})
    pickle.dump({k: v for k, v in R.items() if k not in ('recs',)}, open(os.path.join(SS.CACHE, R['key'] + '_match.pkl'), 'wb'))


def load_set(key):
    """the matching result of match_set (axons, alignments) from the cache, with the recordings' M and t restored"""
    R = pickle.load(open(os.path.join(SS.CACHE, key + '_match.pkl'), 'rb'))
    return R


# ------------------------------------------------------------------------------------------------ check figure
def ref_shape(ref, grid=FG):
    S = ref.S
    return (int(np.floor((S.shape[0] - 1) * S.py / grid)) + 1, int(np.floor((S.shape[1] - 1) * S.px / grid)) + 1)


def common_view(R, recs, grid=FG, erode_um=2.0):
    """shape of the reference canvas, warped valid masks of all recordings, their intersection (eroded), and its bounding box (y0, y1, x0, x1) in cells"""
    shape = ref_shape(recs[R['ref']], grid); v = {}
    for n in R['names']:
        S = recs[n].S; M, t = R['transforms'][n]
        v[n] = warp_grid(S.valid.astype(float), S, M, t, shape, grid, order=1, cval=0.0) > 0.99
    both = np.ones(shape, bool)
    for n in v: both &= v[n]
    both = ndi.binary_erosion(both, iterations=int(round(erode_um / grid)))
    ys, xs = np.nonzero(both)
    return shape, v, both, (ys.min(), ys.max() + 1, xs.min(), xs.max() + 1)


def fig_overlays(R, recs):
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    shape, valid, both, (y0, y1, x0, x1) = common_view(R, recs)
    names = R['names']; n = len(names)
    w = 7.0; h = w * (y1 - y0) / (x1 - x0)
    fig, axs = plt.subplots(n, 2, figsize=(2 * w + 0.4, (h + 0.5) * n + 0.6), squeeze=False)
    imgs = {nm: warp_grid(recs[nm].S.mean, recs[nm].S, R['transforms'][nm][0], R['transforms'][nm][1], shape, FG, order=1, cval=np.nan) for nm in names}
    def norm(a):
        x = a[y0:y1, x0:x1]; lo, hi = np.nanpercentile(x, [1, 99.7]); return np.clip((a - lo) / (hi - lo + 1e-9), 0, 1)
    ext = (x0 * FG, x1 * FG, y1 * FG, y0 * FG)
    for k, nm in enumerate(names):
        r = recs[nm]; M, t = R['transforms'][nm]; ax = axs[k, 0]
        ax.imshow(norm(imgs[nm])[y0:y1, x0:x1], cmap='gray', extent=ext, interpolation='nearest')
        idx = {a[nm]: a['axon'] for a in R['axons'] if a[nm] >= 0}
        rois = rasterise(r.S, M, t, list(idx))
        for mk in rois:
            i, ci, cj, m = mk; Z = np.zeros((len(ci), len(cj))); Z[m] = 1
            ax.contour(cj * FG, ci * FG, Z, levels=[0.5], colors=['#00e0c0'], linewidths=0.8)
            c = centroid(mk); ax.text(c[1], c[0] - 1.0, str(idx[i]), color='#ffd23f', fontsize=7, ha='center', va='bottom')
        ax.set_title('%s%s: its own outlines of %d of the %d shared axons (numbers)' % (r.info['label'], ' (reference)' if nm == R['ref'] else '', len(rois), len(R['axons'])), fontsize=9, loc='left'); ax.axis('off')
        ax2 = axs[k, 1]
        if nm == R['ref']:
            ax2.text(0.5, 0.5, 'reference frame: the other recordings are placed into this image', ha='center', va='center', fontsize=9, transform=ax2.transAxes); ax2.axis('off'); continue
        g = norm(imgs[R['ref']])[y0:y1, x0:x1]; m_ = norm(imgs[nm])[y0:y1, x0:x1]
        rgb = np.stack([m_, g, m_], -1); rgb[~np.isfinite(rgb)] = 0
        ax2.imshow(rgb, extent=ext, interpolation='nearest')
        s = [q for q in R['stats'] if q['session'] == nm][0]
        ax2.set_title('green = reference, magenta = %s (white = same); image r %.2f; matched %d of %d (chance %.0f %%)' % (r.info['label'], s['r'], s['n_matched'], min(s['n_in_view_ref'], s['n_in_view_rec']), 100 * s['chance_mean']), fontsize=9, loc='left'); ax2.axis('off')
    fig.suptitle('%s: matched axons and alignment of the mean images (field %.0f x %.0f um shared by all recordings)' % (R['title'], (x1 - x0) * FG, (y1 - y0) * FG), fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    p = os.path.join(SS.OUT, R['key'], 'check_overlays.png'); fig.savefig(p, dpi=110); plt.close(fig); print('written', p)


# ------------------------------------------------------------------------------------------------ all pairs of one animal
def similarity():
    rows = list(SS.sessions_table().values()); names = []
    for r in rows:
        n = r['session']
        if r['multi_plane'] == 'yes' or not os.path.isfile(os.path.join(fc.s2p_dir(n), 'iscell.npy')): continue
        names.append(n)
    recs = {}
    for n in names:
        try: recs[n] = Rec(n)
        except Exception as e: print('  skipped', n, e)
    out = []
    for a, b in itertools.combinations(sorted(recs), 2):
        if a[:10] != b[:10]: continue
        A, B = recs[a], recs[b]; g = global_shift(A.F, B.F)
        A.M, A.t = np.eye(2), np.zeros(2); B.M, B.t = np.eye(2), g['t']          # A is the frame of this pair (A may have been moved as B of an earlier pair)
        d = dict(a=a, b=b, a_label=SS.label(a), b_label=SS.label(b), days_apart=abs(int(a.split('_')[1][4:6]) - int(b.split('_')[1][4:6])) + 30 * abs(int(a.split('_')[1][2:4]) - int(b.split('_')[1][2:4])),
                 r=g['r'], r_axon=g['r_axon'], r_vessel=g['r_vessel'], overlap=g['overlap'], shift_y_um=g['t'][0], shift_x_um=g['t'][1])
        if g['r'] >= 0.6:
            ma, ra, mb, rb = A.masks(), A.rect(), B.masks(), B.rect(); ea, eb, mt = run(ma, ra, mb, rb); cm, cs = chance(ma, ra, mb, rb, n=10)
            nmin = min(len(ea), len(eb)); d.update(n_a_in_view=len(ea), n_b_in_view=len(eb), n_matched=len(mt), frac_of_smaller=len(mt) / nmin if nmin else float('nan'), chance_mean=cm)
        out.append(d); print('%s %s r %.2f %s' % (d['a_label'], d['b_label'], d['r'], ('matched %d/%d chance %.2f' % (d['n_matched'], min(d['n_a_in_view'], d['n_b_in_view']), d['chance_mean'])) if 'n_matched' in d else ''), flush=True)
    cols = ['a', 'b', 'a_label', 'b_label', 'days_apart', 'r', 'r_axon', 'r_vessel', 'overlap', 'shift_y_um', 'shift_x_um', 'n_a_in_view', 'n_b_in_view', 'n_matched', 'frac_of_smaller', 'chance_mean']
    with open(os.path.join(SS.OUT, 'fov_similarity.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols); w.writeheader()
        for d in sorted(out, key=lambda d: -d['r']): w.writerow({k: ('%.3f' % d[k] if isinstance(d.get(k), (float, np.floating)) else d.get(k, '')) for k in cols})
    print('written', os.path.join(SS.OUT, 'fov_similarity.csv'))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('sets', nargs='*'); ap.add_argument('--similarity', action='store_true'); args = ap.parse_args()
    if args.similarity: similarity(); return
    for key in args.sets or list(SS.SETS):
        R = match_set(key); write_set(R); fig_overlays(R, R['recs'])


if __name__ == '__main__':
    main()
