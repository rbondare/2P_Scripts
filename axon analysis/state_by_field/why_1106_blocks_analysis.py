"""Why do the fibres share nothing on 11-06?  Step 3: the same questions asked of the ROI-free 16 x 16 pixel blocks  (why_1106_blocks.py makes the traces)

    miniforge3\\python.exe -B why_1106_blocks_analysis.py

For every recording with a block file (first 20 min):
  signal   1 s bins, slow drift (150 s median) removed, in % of the block's own brightness above the dark level; odd and even frames kept apart
  REAL     odd-vs-even-frame correlation of a block's trace (photon noise is independent between them) -> Spearman-Brown reliability of the full trace
  SHARED   median correlation between blocks that are >= 6 blocks (96 px) apart, so two pieces of one fibre are not counted twice
  STATE    the behaviour trace of threechecks.py (running, face, pupil), correlation of every block with it at the best lag of -2..+3 s
Brightness classes are percentiles of the recording's own block brightness (the brightest 1 % and its surround are left out: the blob).
Output  plots/state_by_field/why_1106/  blocks_summary.csv  blocks_maps.png  blocks_results.txt        Z: is only read.
"""
import os, sys, csv, pickle
import numpy as np
from scipy import ndimage as ndi
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sbf
import sets as SS
import fibres as FB
import pauses_look as PL
import running as RUN
import why_1106_blocks as WB

OUT = os.path.join(sbf.OUT, 'why_1106'); os.makedirs(OUT, exist_ok=True)
NAMES = ['AnimalRB24_261105_1520', 'AnimalRB24_261105_1549', 'AnimalRB24_261106_1317', 'AnimalRB24_261106_1529', 'AnimalRB24_261106_1604']
CLASSES = [('dim 50-75 %', 50, 75), ('bright 75-95 %', 75, 95)]
MIN_SEP = 6
LAGS = np.arange(-2, 4)


def state_trace(name, m):
    """the behaviour trace of threechecks.analyse (1 s bins), first m seconds; NaN where undefined"""
    B = FB.usable(name)
    tc = B['tc']
    X = sbf.xs_vars(name, ['FacePadME', 'PupilArea', 'PupilBad'])
    face = np.log(np.maximum(np.asarray(X['FacePadME'], float), 1e-6))
    pup = np.asarray(X.get('PupilArea', []), float); bad = np.asarray(X.get('PupilBad', []), float)
    pup = np.where((bad > 0) | (pup <= 0), np.nan, pup) if pup.size == tc.size and bad.size == tc.size else np.full(tc.size, np.nan)
    n = int(tc[-1])
    run1 = PL.bins(B['run'].astype(float), tc, n); p1 = PL.bins(pup, tc, n); f1 = PL.bins(face, tc, n)
    parts = [PL.slow_removed(run1), PL.slow_removed(f1), PL.slow_removed(np.r_[p1[1:], np.nan])]
    have = [p for p in parts if np.isfinite(p).sum() > 200]
    M = np.array(have); ok = np.isfinite(M).all(0)
    Z = np.where(ok, (M - M[:, ok].mean(1, keepdims=True)) / (M[:, ok].std(1, keepdims=True) + 1e-12), 0.0)
    u, s, vt = np.linalg.svd(Z[:, ok], full_matrices=False)
    pc = u[:, 0] if u[0, 0] >= 0 else -u[:, 0]
    state = np.where(ok, pc @ Z, np.nan)
    out = np.full(m, np.nan); k = min(m, len(state)); out[:k] = state[:k]
    return out, dict(face_sd=float(np.nanstd(parts[1])), notrun=float(100 * np.nanmean(1 - run1)))


def corr_with(A, y, lag):
    """A rows x seconds, y seconds; correlation of each row with y shifted by lag (finite seconds only)"""
    ys = np.roll(y, -lag); ok = np.isfinite(ys) & np.isfinite(A).all(0)
    a = A[:, ok] - A[:, ok].mean(1, keepdims=True); b = ys[ok] - ys[ok].mean()
    return (a @ b) / (np.sqrt((a ** 2).sum(1)) * np.sqrt((b ** 2).sum()) + 1e-12)


def analyse(name):
    z = np.load(os.path.join(WB.CACHE, 'blocks_%s.npz' % name)); T = z['blocks']; Ly, Lx, B = int(z['Ly']), int(z['Lx']), int(z['B'])
    gy, gx = Ly // B, Lx // B
    fs = SS.info(name)['fs']; k = int(round(fs)); m = T.shape[1] // k; dark = sbf.dark_level(name)
    Yo = T[:, 0:m * k:2].reshape(len(T), m, k // 2).mean(-1); Ye = T[:, 1:m * k:2].reshape(len(T), m, k // 2).mean(-1)
    Ym = (Yo + Ye) / 2
    slow = ndi.median_filter(Ym, size=(1, 151), mode='nearest'); bright = np.maximum(slow - dark, 1.0)
    do, de, dm = (100 * (Y - slow) / bright for Y in (Yo, Ye, Ym))
    bm = Ym.mean(1) - dark
    blob = bm >= np.percentile(bm, 99)
    near = ndi.binary_dilation(blob.reshape(gy, gx), iterations=3).ravel()
    state, sinfo = state_trace(name, m)
    res = dict(name=name, **sinfo, frames=T.shape[1])
    ok_t = np.isfinite(do).all(0) & np.isfinite(de).all(0)
    # clip rare huge excursions per block
    for a in (do, de, dm):
        s = 1.4826 * np.median(np.abs(a - np.median(a, 1, keepdims=True)), 1, keepdims=True) + 1e-9; np.clip(a, -6 * s, 6 * s, out=a)
    r_oe = np.array([np.corrcoef(do[i], de[i])[0, 1] for i in range(len(do))]); rel = np.where(r_oe > 0, 2 * r_oe / (1 + r_oe), 0.0)
    noise_sd = np.std(do - de, 1) / 2.0; tot_sd = dm.std(1); sig_sd = np.sqrt(np.maximum(tot_sd ** 2 - noise_sd ** 2, 0))
    rng = np.random.default_rng(int(name[-4:]))
    gyx = np.stack(np.unravel_index(np.arange(len(T)), (gy, gx)), 1)
    best = np.full(len(T), np.nan)
    if np.isfinite(state).sum() > 200:
        rs = np.array([corr_with(dm, state, int(l)) for l in LAGS]); best = rs[int(np.argmax(np.abs(np.median(rs, 1))))]       # one lag for the whole recording
    for tag, lo, hi in CLASSES:
        sel = np.flatnonzero((bm >= np.percentile(bm, lo)) & (bm < np.percentile(bm, hi)) & ~near)
        pick = rng.choice(sel, min(400, len(sel)), replace=False)
        C = np.corrcoef(dm[pick]); d = np.abs(gyx[pick][:, None, :] - gyx[pick][None, :, :]).max(-1); far = (d >= MIN_SEP) & np.triu(np.ones_like(d, bool), 1)
        res[tag] = dict(n=len(sel), rel=float(np.median(rel[sel])), pair_far=float(np.median(C[far])), sig_sd=float(np.median(sig_sd[sel])), noise_sd=float(np.median(noise_sd[sel])),
                        tot_sd=float(np.median(tot_sd[sel])), counts=float(np.median(bm[sel])),
                        pc1=float((lambda s_: s_[0] ** 2 / (s_ ** 2).sum())(np.linalg.svd((dm[pick] - dm[pick].mean(1, keepdims=True)) / (dm[pick].std(1, keepdims=True) + 1e-9), compute_uv=False))),
                        r_state_med=float(np.nanmedian(best[sel])), r_state_p90=float(np.nanpercentile(best[sel], 90)), r_state_abs=float(np.nanmedian(np.abs(best[sel]))))
        # mean of the class (one ROI-free "axon" trace) against the state, with circular shifts as the chance level
        mean_tr = dm[sel].mean(0)
        r, chance, lag = PL.link(mean_tr, state, rng, n=500)
        res[tag].update(r_mean=float(r), chance=float(chance), lag=float(lag))
        # two random halves of the blocks: do they agree?
        i = rng.permutation(sel); a, b = dm[i[:len(i) // 2]].mean(0), dm[i[len(i) // 2:]].mean(0); h = float(np.corrcoef(a, b)[0, 1]); res[tag]['half_rel'] = 2 * h / (1 + h) if h > 0 else 0.0
    res['maps'] = dict(best=best.reshape(gy, gx), mean=z['mean'], bm=bm.reshape(gy, gx), gy=gy, gx=gx)
    return res


def figure(R, path):
    n = len(R)
    fig, axs = plt.subplots(n, 3, figsize=(15, 2.9 * n), gridspec_kw=dict(width_ratios=[1.6, 1.6, 1]))
    for row, (name, r) in zip(np.atleast_2d(axs), R.items()):
        mp = r['maps']
        row[0].imshow(np.clip(mp['mean'], 0, np.percentile(mp['mean'], 99.5)), cmap='gray', aspect='equal'); row[0].set_title('%s  mean image' % sbf.label(name), fontsize=9, loc='left')
        im = row[1].imshow(mp['best'], cmap='RdBu_r', vmin=-0.6, vmax=0.6, aspect='equal'); row[1].set_title('correlation of each 16 px block with the behaviour state', fontsize=9, loc='left')
        cb = fig.colorbar(im, ax=row[1], fraction=0.025, pad=0.01); cb.set_label('correlation r', fontsize=8); cb.ax.tick_params(labelsize=7)
        v = mp['best'].ravel(); v = v[np.isfinite(v)]
        row[2].hist(v, bins=np.linspace(-0.8, 0.8, 41), color='#2f6f9f'); row[2].axvline(0, color='k', lw=0.8)
        row[2].set_title('all %d blocks\nmedian r %+.2f, 90th percentile %+.2f' % (len(v), np.median(v), np.percentile(v, 90)), fontsize=9, loc='left')
        row[2].set_xlabel('correlation of a block with the behaviour state (r)', fontsize=8); row[2].set_ylabel('number of blocks', fontsize=8); row[2].tick_params(labelsize=8)
        for a in row[:2]: a.axis('off')
    fig.tight_layout(); fig.savefig(path, dpi=100); plt.close(fig)


def main():
    R = {}
    for s in NAMES:
        if not os.path.isfile(os.path.join(WB.CACHE, 'blocks_%s.npz' % s)): print('no blocks yet', s); continue
        R[s] = analyse(s); print('done', s, flush=True)
    lines = []
    for tag, _, _ in CLASSES:
        lines.append('class %s' % tag)
        lines.append('%-12s %6s | %5s %7s %6s %6s %6s | %6s %6s | %7s %7s %7s | %7s %6s %4s | %7s' % ('recording', 'n blk', 'cnt', 'tot_sd%', 'noise', 'sig', 'rel', 'pair_far', 'pc1', 'r_med', 'r_p90', 'r|abs|', 'r_mean', 'chance', 'lag', 'halves'))
        for s, r in R.items():
            d = r[tag]
            lines.append('%-12s %6d | %5.0f %7.2f %6.2f %6.2f %6.2f | %8.2f %6.2f | %+7.2f %+7.2f %7.2f | %+7.2f %6.2f %+4.0f | %7.2f' % (
                sbf.label(s), d['n'], d['counts'], d['tot_sd'], d['noise_sd'], d['sig_sd'], d['rel'], d['pair_far'], d['pc1'], d['r_state_med'], d['r_state_p90'], d['r_state_abs'], d['r_mean'], d['chance'], d['lag'], d['half_rel']))
        lines.append('')
    open(os.path.join(OUT, 'blocks_results.txt'), 'w').write('\n'.join(lines)); print('\n'.join(lines))
    if R: figure(R, os.path.join(OUT, 'blocks_maps.png'))


if __name__ == '__main__':
    main()
