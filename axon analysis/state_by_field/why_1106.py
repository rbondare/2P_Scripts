"""Why do the fibres share nothing on 11-06?  Step 2: how much of each ROI's slow signal is real (not photon noise), and how much of that is shared.

    miniforge3\\python.exe -B why_1106.py            all RB24 single-plane recordings with a suite2p output

For every recording (accepted ROIs off the bright blob, grouped into fibres as in threechecks.py; Z: is only read):
  REAL      odd frames and even frames of the same ROI carry the same signal but independent photon noise.  Their 1 s bins are correlated -> r_oe; the
            reliability of the full trace is 2 r_oe / (1 + r_oe) = share of the slow variance that is not photon noise.   (slow drift of 150 s removed)
  SHARED    mean correlation between 1 s traces of DIFFERENT fibres (pairs), and the same divided by the square root of the two reliabilities
            (the correlation the noise-free signals would have)
  PIXELS    median ROI size and number of ROIs per fibre (fragmentation), and the same shared correlation among the largest / brightest fibres only
  BLOCKS    10-min blocks of the recording: reliability, shared correlation, brightness (a bleaching or drift effect would show here)
Output  plots/state_by_field/why_1106/  roi_level.csv  blocks.csv  results.txt
"""
import os, sys, csv, pickle
import numpy as np
from scipy import ndimage as ndi
import sbf
import sets as SS
import running as RUN
import within as W
import brightness_qc as bq

OUT = os.path.join(sbf.OUT, 'why_1106'); os.makedirs(OUT, exist_ok=True)
SAVED = os.path.join(sbf.CACHE, 'why_1106.pkl')
BLOCK_MIN = 10.0


def bins1(x, fs, n):
    """mean of consecutive 1 s of frames; x frames (last axis)"""
    k = int(round(fs)); m = x.shape[-1] // k
    return x[..., :m * k].reshape(x.shape[:-1] + (m, k)).mean(-1)


def slow_out(y, step=1.0):
    return y - np.array([bq.running_pct(r, 1.0 / step, sbf.BASE_S, 50) for r in np.atleast_2d(y)])


def corr_rows(A, good):
    A = A[:, good]; A = A - A.mean(1, keepdims=True); A /= np.sqrt((A ** 2).sum(1, keepdims=True)) + 1e-12
    return A @ A.T


def analyse(name):
    R = W.load(name)
    if R['nf'] < W.MIN_FIB: return None
    fs, n, dark = R['fs'], len(R['t']), sbf.dark_level(name)
    f = R['f'].astype(np.float64); fn = R['fn'].astype(np.float64)
    fc = f - bq.NEUROPIL * fn
    k = int(round(fs)); m = (n // k) * k; half = (m // 2)
    # odd / even frames (interleaved in time), 1 s bins of each
    fo = bins1(fc[:, 0:m:2], fs / 2.0, half)                                 # 15 samples per second
    fe = bins1(fc[:, 1:m:2], fs / 2.0, half)
    nb = min(fo.shape[1], fe.shape[1])
    fo, fe = fo[:, :nb], fe[:, :nb]
    bright = np.maximum(np.array([bq.running_pct((fo[i] + fe[i]) / 2, 1.0, sbf.BASE_S, 50) for i in range(len(fo))]) - dark, 1.0)
    do = 100 * slow_out(fo) / bright; de = 100 * slow_out(fe) / bright
    # good seconds: not in an excluded 5-min window
    good = ~R['bad5'][np.minimum((np.arange(nb) // 300).astype(int), len(R['bad5']) - 1)]
    good &= np.isfinite(do).all(0) & np.isfinite(de).all(0)
    # clip the rare huge excursions (registration failures) at 6 robust SD per ROI
    for a in (do, de):
        s = 1.4826 * np.median(np.abs(a[:, good] - np.median(a[:, good], 1, keepdims=True)), 1, keepdims=True) + 1e-9
        np.clip(a, -6 * s - 0, 6 * s, out=a)
    dm = (do + de) / 2
    # per ROI reliability
    r_oe = np.array([np.corrcoef(do[i, good], de[i, good])[0, 1] for i in range(len(do))])
    rel_roi = np.where(r_oe > 0, 2 * r_oe / (1 + r_oe), 0.0)
    # fibres
    fib, nf = R['fib'], R['nf']
    Fo = np.array([do[fib == q].mean(0) for q in range(nf)]); Fe = np.array([de[fib == q].mean(0) for q in range(nf)])
    r_fib = np.array([np.corrcoef(Fo[i, good], Fe[i, good])[0, 1] for i in range(nf)])
    rel_fib = np.where(r_fib > 0, 2 * r_fib / (1 + r_fib), 0.0)
    Fm = (Fo + Fe) / 2
    C = corr_rows(Fm, good); iu = np.triu_indices(nf, 1)
    pair = C[iu]
    rr = np.sqrt(np.outer(np.maximum(rel_fib, 1e-3), np.maximum(rel_fib, 1e-3)))[iu]
    pair_dis = np.clip(pair / rr, -1.5, 1.5)
    # sizes and brightness
    st = np.load(os.path.join(bq.s2p_dir(name), 'stat.npy'), allow_pickle=True)
    npix = np.array([len(st[i]['ypix']) for i in R['rois']])
    fib_npix = np.array([npix[fib == q].sum() for q in range(nf)]); fib_n = np.bincount(fib, minlength=nf)
    brt = np.array([np.median(bright[fib == q][:, good].mean(1)) if (fib == q).any() else 0 for q in range(nf)])
    out = dict(name=name, n_roi=len(R['rois']), nf=nf, good_s=int(good.sum()), npix_med=float(np.median(npix)), roi_per_fibre=float(np.mean(fib_n)), fib_npix_med=float(np.median(fib_npix)),
               rel_roi=float(np.median(rel_roi)), rel_fib=float(np.median(rel_fib)), frac_fib_rel50=float(np.mean(rel_fib >= 0.5)),
               pair_r=float(np.median(pair)), pair_r_mean=float(np.mean(pair)), pair_dis=float(np.median(pair_dis)), frac_pairs_r30=float(np.mean(pair > 0.3)),
               bright_med=float(np.median(brt[brt > 0])))
    # PC1 share of the reliable-variance traces
    Z = Fm[:, good]; Z = (Z - Z.mean(1, keepdims=True)) / (Z.std(1, keepdims=True) + 1e-9)
    sv = np.linalg.svd(Z, compute_uv=False); out['pc1'] = float(sv[0] ** 2 / (sv ** 2).sum())
    # subsets: the largest third of fibres, the brightest third
    for tag, key in (('big', fib_npix), ('bright', brt)):
        sel = np.argsort(-key)[:max(5, nf // 3)]
        Cs = C[np.ix_(sel, sel)]; out['pair_r_' + tag] = float(np.median(Cs[np.triu_indices(len(sel), 1)])); out['rel_fib_' + tag] = float(np.median(rel_fib[sel]))
    # ten-minute blocks
    bl = []
    bsec = int(BLOCK_MIN * 60)
    for b0 in range(0, nb - bsec // 2, bsec):
        sl = slice(b0, min(nb, b0 + bsec)); g = good[sl]
        if g.sum() < 240: continue
        Cb = corr_rows(Fm[:, sl], g); pr = Cb[iu]
        rb = np.array([np.corrcoef(Fo[i, sl][g], Fe[i, sl][g])[0, 1] for i in range(nf)]); rb = np.where(rb > 0, 2 * rb / (1 + rb), 0.0)
        sdb = float(np.median(Fm[:, sl][:, g].std(1)))
        bl.append(dict(name=name, start_min=b0 / 60.0, pair_r=float(np.median(pr)), rel_fib=float(np.median(rb)), sd_pct=sdb, bright=float(np.median(bright[:, sl][:, g].mean(1)))))
    return out, bl


def main():
    names = [s for s in RUN.recordings('RB24') if s.split('_')[1] >= '261023']
    res, blocks = {}, []
    if os.path.isfile(SAVED): res, blocks = pickle.load(open(SAVED, 'rb'))
    for s in names:
        if s in res: continue
        try: r = analyse(s)
        except Exception as e: print('  FAILED', s, repr(e)); continue
        if r is None: print('  too few fibres', s); continue
        res[s] = r[0]; blocks += r[1]
        print('  done', sbf.label(s), 'rel_fib %.2f pair_r %.2f' % (r[0]['rel_fib'], r[0]['pair_r']), flush=True)
        pickle.dump((res, blocks), open(SAVED, 'wb'))
    keys = ['n_roi', 'nf', 'npix_med', 'roi_per_fibre', 'fib_npix_med', 'rel_roi', 'rel_fib', 'frac_fib_rel50', 'pair_r', 'pair_dis', 'frac_pairs_r30', 'pc1', 'pair_r_big', 'pair_r_bright', 'rel_fib_big', 'rel_fib_bright', 'bright_med']
    with open(os.path.join(OUT, 'roi_level.csv'), 'w', newline='') as fh:
        w = csv.writer(fh); w.writerow(['recording'] + keys)
        for s, d in res.items(): w.writerow([sbf.label(s)] + ['%.3f' % d[k] for k in keys])
    with open(os.path.join(OUT, 'blocks.csv'), 'w', newline='') as fh:
        w = csv.writer(fh); w.writerow(['recording', 'start_min', 'pair_r', 'rel_fib', 'sd_pct', 'bright'])
        for b in blocks: w.writerow([sbf.label(b['name']), '%.0f' % b['start_min'], '%.3f' % b['pair_r'], '%.3f' % b['rel_fib'], '%.2f' % b['sd_pct'], '%.1f' % b['bright']])
    lines = ['%-12s %4s %4s %6s %6s %7s | %7s %7s %7s | %6s %7s %6s | %6s %7s' % ('recording', 'rois', 'fib', 'px/roi', 'roi/fib', 'px/fib', 'rel_roi', 'rel_fib', 'fib>.5', 'pair_r', 'noiseFr', 'pc1', 'r_big', 'r_bright')]
    for s, d in res.items():
        lines.append('%-12s %4d %4d %6.0f %6.1f %7.0f | %7.2f %7.2f %7.2f | %6.2f %7.2f %6.2f | %6.2f %7.2f' % (
            sbf.label(s), d['n_roi'], d['nf'], d['npix_med'], d['roi_per_fibre'], d['fib_npix_med'], d['rel_roi'], d['rel_fib'], d['frac_fib_rel50'], d['pair_r'], d['pair_dis'], d['pc1'],
            d['pair_r_big'], d['pair_r_bright']))
    open(os.path.join(OUT, 'results.txt'), 'w').write('\n'.join(lines) + '\n'); print('\n'.join(lines))


if __name__ == '__main__':
    main()
