"""Is the field of view itself different on 11-06?  Cross-correlation and subtraction of the suite2p max projections (Img_max) and mean images  (axon analysis/state_by_field)

    miniforge3\\python.exe -B why_1106_images.py
Recordings: RB24 11-05 14:23 / 15:20 / 15:49 and 11-06 13:17 / 15:29 / 15:55 / 16:04 (same stage position, 11-05 15:20 = reference frame).
For every pair: both images are resampled to a 0.5 um grid (pixel sizes differ between recordings), z-scored with median / MAD over the valid area and clipped at +-3 SD
(one very bright blob would otherwise decide everything, as in same_field_days/match.py), shifted onto each other by the peak of the masked normalised cross-correlation
(FFT, overlap >= 50 %, parabola sub-pixel), and then correlated again (r) and subtracted (A - B).  Three spatial bands (difference of Gaussians, um):
fine 0.5-2 (axon width), medium 2-6, coarse 6-20 (vessel shadows, background haze).
Same-day pairs (11-05 15:20 vs 15:49, 11-06 15:55 vs 16:04) show how little a pair with an unchanged field differs.
Z: is only read (ops.npy of the suite2p folders).  Output  plots/state_by_field/why_1106/images/  (images_pairs.csv, 1_maps.png, 2_differences.png, 3_bands.png, results.txt)
"""
import os, sys, csv, itertools
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy import ndimage as ndi
from scipy.signal import fftconvolve

REPO = r'c:\Users\rbondarenko\projects\2P_Scripts'
sys.path.insert(0, os.path.join(REPO, 'axon analysis', 'fov_matching'))
import fov_common as C

OUT = os.path.join(REPO, 'axon analysis', 'plots', 'state_by_field', 'why_1106', 'images')
os.makedirs(OUT, exist_ok=True)
G = 0.5                                         # um per pixel of the working grid
CLIP = 3.0
BANDS = {'fine': (0.5, 2.0), 'medium': (2.0, 6.0), 'coarse': (6.0, 20.0)}
REC = [('AnimalRB24_261105_1423', '11-05 14:23'), ('AnimalRB24_261105_1520', '11-05 15:20'), ('AnimalRB24_261105_1549', '11-05 15:49'),
       ('AnimalRB24_261106_1317', '11-06 13:17'), ('AnimalRB24_261106_1529', '11-06 15:29'), ('AnimalRB24_261106_1555', '11-06 15:55'), ('AnimalRB24_261106_1604', '11-06 16:04')]
LAB = dict(REC)
REF = 'AnimalRB24_261105_1520'
KINDS = [('max_proj', 'Img_max (suite2p max projection)'), ('mean', 'mean image')]


def prep_array(a, S):
    """a full-frame image of recording S -> (image on the working grid, valid mask)"""
    a = np.asarray(a, float)
    v = S.valid & np.isfinite(a)
    med = np.median(a[v]); a = np.where(v, a, med)
    a = ndi.gaussian_filter(a, (0.4 / S.py, 0.4 / S.px), mode='nearest')            # anti-alias before the 0.5 um resampling
    g = C.to_grid(a, S.py, S.px, order=1, grid=G)
    m = C.to_grid(v.astype(float), S.py, S.px, order=1, grid=G) > 0.999
    m = ndi.binary_erosion(m, iterations=int(round(1.0 / G)))
    return g, m


def load(name):
    """both images of one recording on the working grid: {kind: (image, valid mask)}"""
    S = C.Sess(name, rois=False)
    return {kind: prep_array(S.max_proj if kind == 'max_proj' else S.mean, S) for kind, _ in KINDS}


def zscore(g, m):
    z = C.robust_z(g, m)
    return np.where(m, z, 0.0)


def masked_ncc(a, ma, b, mb):
    """r map over all integer shifts; entry (i, j) = r when b's pixel (0, 0) lies at (i - (Hb - 1), j - (Wb - 1)) of a;  N = overlap in pixels"""
    def xc(x, y): return fftconvolve(x, y[::-1, ::-1], mode='full')
    A, B = a * ma, b * mb; fa, fb = ma.astype(float), mb.astype(float)
    N = xc(fa, fb); sA = xc(A, fb); sB = xc(fa, B); sAB = xc(A, B); sA2 = xc(A * A, fb); sB2 = xc(fa, B * B)
    Nn = np.maximum(N, 1)
    num = sAB - sA * sB / Nn
    den = np.sqrt(np.maximum((sA2 - sA ** 2 / Nn) * (sB2 - sB ** 2 / Nn), 1e-9))
    r = num / den
    r[N < 0.5 * min(ma.sum(), mb.sum())] = np.nan
    return r, N


def find_shift(a, ma, b, mb):
    r, N = masked_ncc(a, ma, b, mb)
    i, j = np.unravel_index(np.nanargmax(r), r.shape)
    dy, dx = 0.0, 0.0
    if 0 < i < r.shape[0] - 1 and np.isfinite(r[i - 1:i + 2, j]).all():
        d = r[i - 1, j] - 2 * r[i, j] + r[i + 1, j]; dy = 0.5 * (r[i - 1, j] - r[i + 1, j]) / d if d < 0 else 0.0
    if 0 < j < r.shape[1] - 1 and np.isfinite(r[i, j - 1:j + 2]).all():
        d = r[i, j - 1] - 2 * r[i, j] + r[i, j + 1]; dx = 0.5 * (r[i, j - 1] - r[i, j + 1]) / d if d < 0 else 0.0
    sy = (i - (b.shape[0] - 1) + dy) * G; sx = (j - (b.shape[1] - 1) + dx) * G          # um: b's (0, 0) in a's frame
    return sy, sx, float(r[i, j]), float(N[i, j] / min(ma.sum(), mb.sum())), r, (i, j)


def warp(b, mb, shape, sy, sx):
    yy, xx = np.meshgrid(np.arange(shape[0]) - sy / G, np.arange(shape[1]) - sx / G, indexing='ij')
    w = ndi.map_coordinates(b, [yy, xx], order=1, mode='constant', cval=0.0)
    m = ndi.map_coordinates(mb.astype(float), [yy, xx], order=1, mode='constant', cval=0.0) > 0.999
    return w, m


def band(g, m, s_small, s_large):
    """difference of Gaussians of the (median-filled) image, sigmas in um"""
    f = np.where(m, g, np.median(g[m]))
    return ndi.gaussian_filter(f, s_small / G, mode='nearest') - ndi.gaussian_filter(f, s_large / G, mode='nearest')


def compare(A, B):
    """A, B = (g, m) of two recordings of one kind -> dict with the aligned z images, difference and the r of each band"""
    za, zb = zscore(*A), zscore(*B)
    ca, cb = np.clip(za, -CLIP, CLIP), np.clip(zb, -CLIP, CLIP)
    sy, sx, r0, ov, rmap, pk = find_shift(ca, A[1], cb, B[1])
    wb, wm = warp(cb, B[1], ca.shape, sy, sx)
    raw_b, _ = warp(zb, B[1], ca.shape, sy, sx)
    core = ndi.binary_erosion(A[1] & wm, iterations=int(round(6.0 / G)))          # 6 um in from every edge: the coarse band needs it
    res = dict(sy=sy, sx=sx, r_peak=r0, overlap=ov, rmap=rmap, pk=pk, za=ca, zb=wb, core=core, diff=np.where(core, ca - wb, np.nan), n_core=int(core.sum()))
    res['r'] = float(np.corrcoef(ca[core], wb[core])[0, 1])
    res['r_unclipped'] = float(np.corrcoef(za[core], raw_b[core])[0, 1])
    # the same shift is used for the bands
    fa_ = {k: band(za, A[1], *s) for k, s in BANDS.items()}
    fb_ = {k: band(zb, B[1], *s) for k, s in BANDS.items()}
    for k in BANDS:
        wbk, _ = warp(fb_[k], B[1], ca.shape, sy, sx)
        res['r_' + k] = float(np.corrcoef(fa_[k][core], wbk[core])[0, 1])
        res['sd_ratio_' + k] = float(wbk[core].std() / fa_[k][core].std())          # B / A: < 1 = B has less structure in this band
        if k == 'fine': res['fine_a'], res['fine_b'] = fa_[k], wbk
    res['diff_sd'] = float(np.nanstd(res['diff']))
    return res


def main():
    log = []
    def P(*a):
        s = ' '.join(str(x) for x in a); print(s, flush=True); log.append(s)
    imgs = {n: load(n) for n, _ in REC}
    rows, R = [], {}
    for kind, kname in KINDS:
        for (na, la), (nb, lb) in itertools.permutations(REC, 2):
            res = compare(imgs[na][kind], imgs[nb][kind])
            R.setdefault(kind, {})[(na, nb)] = res
            if REC.index((na, la)) < REC.index((nb, lb)):
                rows.append(dict(kind=kind, a=la, b=lb, same_day=int(la[:5] == lb[:5]), r=round(res['r'], 3), r_unclipped=round(res['r_unclipped'], 3), r_fine=round(res['r_fine'], 3),
                                 r_medium=round(res['r_medium'], 3), r_coarse=round(res['r_coarse'], 3), shift_y_um=round(res['sy'], 2), shift_x_um=round(res['sx'], 2),
                                 overlap=round(res['overlap'], 3), diff_sd=round(res['diff_sd'], 3), sd_ratio_fine=round(res['sd_ratio_fine'], 3), sd_ratio_coarse=round(res['sd_ratio_coarse'], 3)))
    with open(os.path.join(OUT, 'images_pairs.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    # ---- text summary
    for kind, kname in KINDS:
        P('\n== %s: correlation after the best shift (clipped z images, 6 um in from the edges)' % kname)
        labs = [l for _, l in REC]
        P('%-12s' % '' + ''.join('%-13s' % l for l in labs))
        for na, la in REC:
            P('%-12s' % la + ''.join('%-13s' % ('-' if na == nb else '%.3f' % R[kind][(na, nb)]['r']) for nb, lb in REC))
        for bname in ('fine', 'coarse'):
            P('-- %s band' % bname)
            for na, la in REC:
                P('%-12s' % la + ''.join('%-13s' % ('-' if na == nb else '%.3f' % R[kind][(na, nb)]['r_' + bname]) for nb, lb in REC))
    P('\n== pairs of interest (max projection): r, fine-band r, coarse-band r, shift (y, x) um, SD of the difference, SD of B / SD of A in the fine band')
    for kind, kname in KINDS:
        P('-- ' + kname)
        for a, b in PAIRS:
            x = R[kind][(a, b)]
            P('  %s vs %s: r %.3f  fine %.3f  coarse %.3f  shift (%.1f, %.1f)  diff SD %.2f  fine SD ratio %.2f  coarse SD ratio %.2f' %
              (LAB[a], LAB[b], x['r'], x['r_fine'], x['r_coarse'], x['sy'], x['sx'], x['diff_sd'], x['sd_ratio_fine'], x['sd_ratio_coarse']))
    open(os.path.join(OUT, 'results.txt'), 'w').write('\n'.join(log) + '\n')

    figs(R, imgs)
    windows(R, imgs, P)
    open(os.path.join(OUT, 'results.txt'), 'w').write('\n'.join(log) + '\n')


# ---------------------------------------------------------------------------------------------- the field inside each recording
WIN_CACHE = r'C:\Users\rbondarenko\2P_cache\same_field_days'          # 5-min window images (even / odd sampled frames) of same_field_days/brightness.py
REF_B = 'AnimalRB24_261106_1604'                                      # second reference: an afternoon recording of 11-06
WIN_REC = ['AnimalRB24_261105_1423', 'AnimalRB24_261105_1520', 'AnimalRB24_261106_1317', 'AnimalRB24_261106_1529', 'AnimalRB24_261106_1604']
WCOL = {'AnimalRB24_261105_1423': '#9e9e9e', 'AnimalRB24_261105_1520': '#424242', 'AnimalRB24_261106_1317': '#d62728', 'AnimalRB24_261106_1529': '#1f77b4', 'AnimalRB24_261106_1604': '#17becf'}


def windows(R, imgs, P):
    """fine-band similarity of every 5-min window image to the whole-recording mean image of 11-05 15:20 and of 11-06 16:04.  Window image = mean of its even and odd sampled
    frames; the even / odd halves have independent photon noise, so their correlation gives the reliability of the window and the correlation to the (nearly noise-free) reference
    is divided by sqrt(reliability).  Every recording keeps the shift of its whole-recording mean image to the reference frame."""
    sess = {n: C.Sess(n, rois=False) for n in WIN_REC + [REF, REF_B]}
    shift = {n: ((0.0, 0.0) if n == REF else (R['mean'][(REF, n)]['sy'], R['mean'][(REF, n)]['sx'])) for n in sess}
    refg, refm = imgs[REF]['mean'][0], imgs[REF]['mean'][1]

    def fine_in_ref_frame(n, arr):
        g, m = prep_array(arr, sess[n])
        z = zscore(g, m); f = band(z, m, *BANDS['fine'])
        w, wm = warp(f, m, refg.shape, *shift[n])
        return w, wm

    fA, mA = fine_in_ref_frame(REF, sess[REF].mean); fB, mB = fine_in_ref_frame(REF_B, sess[REF_B].mean)
    rows = []
    P('\n== inside each recording: fine-band similarity of 5-min window images (50 + 50 sampled frames) to the mean image of 11-05 15:20 (A) and 11-06 16:04 (B), corrected for photon noise')
    for n in WIN_REC:
        z = np.load(os.path.join(WIN_CACHE, n + '_windows.npz')); E, O = z['E'].astype(np.float32), z['O'].astype(np.float32)
        _, mX = fine_in_ref_frame(n, sess[n].mean)
        core = ndi.binary_erosion(refm & mA & mB & mX, iterations=int(round(6.0 / G)))
        for w in range(E.shape[0]):
            fe, _ = fine_in_ref_frame(n, E[w]); fo, _ = fine_in_ref_frame(n, O[w]); fm, _ = fine_in_ref_frame(n, 0.5 * (E[w] + O[w]))
            r_eo = float(np.corrcoef(fe[core], fo[core])[0, 1]); rel = 2 * r_eo / (1 + r_eo) if r_eo > 0 else float('nan')
            rA = float(np.corrcoef(fm[core], fA[core])[0, 1]); rB = float(np.corrcoef(fm[core], fB[core])[0, 1])
            rows.append(dict(session=n, label=LAB.get(n, n), t_min=round((w + 0.5) * 5.0, 1), reliability=round(rel, 3), r_A=round(rA, 3), r_B=round(rB, 3),
                             r_A_corr=round(rA / np.sqrt(rel), 3) if rel > 0.2 else float('nan'), r_B_corr=round(rB / np.sqrt(rel), 3) if rel > 0.2 else float('nan')))
        d = [r for r in rows if r['session'] == n]
        P('  %s: %d windows, reliability %.2f-%.2f;  r to A (corrected) first / middle / last window %.2f / %.2f / %.2f;  r to B %.2f / %.2f / %.2f' %
          (LAB[n], len(d), min(r['reliability'] for r in d), max(r['reliability'] for r in d), d[0]['r_A_corr'], d[len(d) // 2]['r_A_corr'], d[-1]['r_A_corr'],
           d[0]['r_B_corr'], d[len(d) // 2]['r_B_corr'], d[-1]['r_B_corr']))
    with open(os.path.join(OUT, 'windows_similarity.csv'), 'w', newline='') as f:
        w_ = csv.DictWriter(f, fieldnames=list(rows[0])); w_.writeheader(); w_.writerows(rows)

    fig, axs = plt.subplots(1, 2, figsize=(13, 4.8), sharey=True)
    for ax, key, ttl in ((axs[0], 'r_A_corr', 'to 11-05 15:20 (reference day)'), (axs[1], 'r_B_corr', 'to 11-06 16:04 (afternoon of the bad day)')):
        for n in WIN_REC:
            d = [r for r in rows if r['session'] == n]
            ax.plot([r['t_min'] for r in d], [r[key] for r in d], '-o', ms=3, lw=2.2 if n.endswith('1317') else 1.2, color=WCOL[n], label=LAB[n])
        ax.set_xlabel('minutes into the recording'); ax.set_title('fine-scale image similarity ' + ttl, fontsize=10); ax.grid(alpha=0.3)
    axs[0].set_ylabel('fine-band r of the 5-min window image\n(photon-noise corrected)'); axs[0].legend(fontsize=8)
    fig.suptitle('Does the axon-scale structure of the field change inside 11-06 13:17?', fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.94)); fig.savefig(os.path.join(OUT, '4_inside_recordings.png'), dpi=110); plt.close(fig)


PAIRS = [('AnimalRB24_261105_1520', 'AnimalRB24_261105_1549'), ('AnimalRB24_261106_1555', 'AnimalRB24_261106_1604'),
         ('AnimalRB24_261105_1520', 'AnimalRB24_261106_1317'), ('AnimalRB24_261106_1317', 'AnimalRB24_261106_1529'),
         ('AnimalRB24_261105_1520', 'AnimalRB24_261106_1529'), ('AnimalRB24_261105_1520', 'AnimalRB24_261106_1604')]


def show(ax, img, title, vmin=-CLIP, vmax=CLIP, cmap='gray'):
    ax.imshow(img, cmap=cmap, vmin=vmin, vmax=vmax, interpolation='nearest', aspect='equal')
    ax.set_title(title, fontsize=8); ax.set_xticks([]); ax.set_yticks([])


def figs(R, imgs):
    for kind, kname in KINDS:
        tag = '1_maps_' + kind
        # ---- every recording in the frame of the reference + r matrix
        fig, axs = plt.subplots(4, 2, figsize=(13, 13)); axs = axs.ravel()
        ref = imgs[REF][kind]; zr = np.clip(zscore(*ref), -CLIP, CLIP)
        for k, (n, l) in enumerate(REC):
            if n == REF: show(axs[k], np.where(ref[1], zr, np.nan), '%s  (reference frame)' % l)
            else:
                x = R[kind][(REF, n)]; show(axs[k], np.where(x['core'] | ndi.binary_dilation(x['core'], iterations=12), x['zb'], np.nan), '%s  r %.2f to reference, shifted by (%.1f, %.1f) um' % (l, x['r'], x['sy'], x['sx']))
        M = np.full((len(REC), len(REC)), np.nan)
        for i, (na, _) in enumerate(REC):
            for j, (nb, _) in enumerate(REC):
                if i != j: M[i, j] = R[kind][(na, nb)]['r']
        ax = axs[7]; im = ax.imshow(M, vmin=0.5, vmax=1.0, cmap='viridis')
        ax.set_xticks(range(len(REC))); ax.set_xticklabels([l for _, l in REC], rotation=45, ha='right', fontsize=8); ax.set_yticks(range(len(REC))); ax.set_yticklabels([l for _, l in REC], fontsize=8)
        for i in range(len(REC)):
            for j in range(len(REC)):
                if i != j: ax.text(j, i, '%.2f' % M[i, j], ha='center', va='center', fontsize=7, color='w' if M[i, j] < 0.8 else 'k')
        ax.set_title('image correlation r after the best shift', fontsize=9); plt.colorbar(im, ax=ax, fraction=0.046, label='r')
        fig.suptitle('%s of every recording, z-scored, in the frame of 11-05 15:20' % kname, fontsize=12)
        fig.tight_layout(); fig.savefig(os.path.join(OUT, tag + '.png'), dpi=110); plt.close(fig)

        # ---- subtraction
        fig, axs = plt.subplots(len(PAIRS), 3, figsize=(14, 3.0 * len(PAIRS)))
        for r_, (a, b) in enumerate(PAIRS):
            x = R[kind][(a, b)]; core = x['core']
            show(axs[r_, 0], np.where(core, x['za'], np.nan), '%s' % LAB[a])
            show(axs[r_, 1], np.where(core, x['zb'], np.nan), '%s, shifted (%.1f, %.1f) um' % (LAB[b], x['sy'], x['sx']))
            show(axs[r_, 2], x['diff'], '%s minus %s: r %.2f, fine-band r %.2f, difference SD %.2f' % (LAB[a], LAB[b], x['r'], x['r_fine'], x['diff_sd']), vmin=-CLIP, vmax=CLIP, cmap='RdBu_r')
        fig.suptitle('%s: subtraction. Red = in the left image only, blue = in the right image only (z units).  First two rows = same-day pairs as the "no change" baseline.' % kname, fontsize=11)
        fig.tight_layout(rect=(0, 0, 1, 0.97)); fig.savefig(os.path.join(OUT, '2_differences_' + kind + '.png'), dpi=100); plt.close(fig)

    # ---- bands
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.8), sharey=True)
    for ax, (kind, kname) in zip(axs, KINDS):
        w = 0.25
        for bi, bname in enumerate(('fine', 'medium', 'coarse')):
            vals = [R[kind][p]['r_' + bname] for p in PAIRS]
            ax.bar(np.arange(len(PAIRS)) + (bi - 1) * w, vals, w, label='%s (%.1f-%.0f um)' % ((bname,) + BANDS[bname]))
        ax.set_xticks(range(len(PAIRS))); ax.set_xticklabels(['%s\nvs %s' % (LAB[a], LAB[b]) for a, b in PAIRS], fontsize=7)
        ax.set_ylabel('correlation after the best shift (r)'); ax.set_title(kname, fontsize=10); ax.set_ylim(0, 1.0); ax.legend(fontsize=7, loc='lower left')
    fig.suptitle('How similar are the images in each spatial band?  (first two pairs = same-day baseline)', fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.95)); fig.savefig(os.path.join(OUT, '3_bands.png'), dpi=110); plt.close(fig)


if __name__ == '__main__':
    main()
