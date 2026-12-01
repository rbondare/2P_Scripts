"""Compare two recordings of the same field: did the recording get worse, or is the signal weaker?  (axon analysis/brightness_qc)

    miniforge3\\envs\\suite2p_venv\\python.exe compare_pair.py [reference_session other_session]
Default: AnimalRB24_261027_1456 (looked good to the user) vs AnimalRB24_261027_1534 (looked noisy).
Output: axon analysis\\plots\\brightness_qc\\<A>_vs_<B>\\  (1_image, 2_quality_vs_signal, 3_over_time, 4_traces .png, per_axon.csv, per_recording.csv, summary.txt)
The reference session A supplies the pixel coordinates; B is shifted onto it by a whole number of pixels for the ROI pixels (sub-pixel for the images).
The same ROI and surround pixels are extracted from both registered movies, so differences are not caused by different ROI selection.
Brightness scales both signal and photon noise, so the SNR change is split per unit brightness:
    SNR_B / SNR_A = (noise/brightness of A over B)  x  (activity/brightness of B over A)
                     recording part                      signal part
"""
import os, sys, csv, math
import numpy as np
from scipy import ndimage as ndi
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

HERE = os.path.dirname(os.path.abspath(__file__)); AX = os.path.dirname(HERE)
for _p in (HERE, os.path.join(AX, 'cross_session'), os.path.join(AX, 'fov_matching')): sys.path.insert(0, _p)
import brightness_qc as bq
import xs_common as xc

WIN_S = 300.0
CA, CB = '#2a78d6', '#eb6834'                       # recording A (reference) / recording B
INK, INK2, GRID_C = '#0b0b0b', '#52514e', '#d8d7d0'
DIVERGE = LinearSegmentedColormap.from_list('bgr', ['#104281', '#2a78d6', '#e8e7e2', '#e34948', '#8f1d1d'])
plt.rcParams.update({'font.size': 9, 'axes.titlesize': 10, 'axes.titleweight': 'bold', 'axes.edgecolor': INK2, 'axes.labelcolor': INK2,
                     'xtick.color': INK2, 'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False, 'savefig.dpi': 150})


def label(s):
    t = s.split('_')[-1]; return '%s:%s' % (t[:2], t[2:])


# ------------------------------------------------------------------------------------------------ registration and ROIs
def dog(a, s1=1.0, s2=8.0): return ndi.gaussian_filter(a, s1) - ndi.gaussian_filter(a, s2)


def find_shift(a, b):
    """(dy, dx) with a(y, x) ~ b(y - dy, x - dx), from phase correlation of the structure images; also the sub-pixel estimate"""
    x, y = dog(a, 1, 12), dog(b, 1, 12)
    c = np.fft.ifft2(np.fft.fft2(x) * np.conj(np.fft.fft2(y))).real
    iy, ix = np.unravel_index(np.argmax(c), c.shape); ny, nx = c.shape
    def sub(m, c0, p):
        den = m - 2 * c0 + p; return 0.0 if den == 0 else 0.5 * (m - p) / den
    fy = sub(c[(iy - 1) % ny, ix], c[iy, ix], c[(iy + 1) % ny, ix]); fx = sub(c[iy, (ix - 1) % nx], c[iy, ix], c[iy, (ix + 1) % nx])
    dy = (iy + ny // 2) % ny - ny // 2; dx = (ix + nx // 2) % nx - nx // 2
    return int(dy), int(dx), float(dy + fy), float(dx + fx)


def fshift(a, sy, sx):
    """sub-pixel shift without smoothing (phase ramp in Fourier space); same sign as np.roll"""
    ky = np.fft.fftfreq(a.shape[0])[:, None]; kx = np.fft.fftfreq(a.shape[1])[None, :]
    return np.fft.ifft2(np.fft.fft2(a) * np.exp(-2j * np.pi * (ky * sy + kx * sx))).real


def local_r(ref, img, n=6, size=96, edge=20):
    """similarity of structure after local alignment: median over blocks of the correlation of the structure images, each block shifted
    by its own best offset (removes small deformations; what remains is different structure, e.g. another focal plane)"""
    out = []
    for y in np.linspace(edge, ref.shape[0] - edge - size, n).astype(int):
        for x in np.linspace(edge, ref.shape[1] - edge - size, n).astype(int):
            p = ref[y:y + size, x:x + size]; q = img[y:y + size, x:x + size]
            _, _, sy, sx = find_shift(p, q)
            out.append(np.corrcoef(dog(p)[12:-12, 12:-12].ravel(), dog(fshift(q, sy, sx))[12:-12, 12:-12].ravel())[0, 1])
    return float(np.median(out))


def roi_mask(st, shape, dy=0, dx=0):
    m = np.zeros(shape, bool); y = st['ypix'] + dy; x = st['xpix'] + dx
    ok = (y >= 0) & (y < shape[0]) & (x >= 0) & (x < shape[1]); m[y[ok], x[ok]] = True
    return m


def ring_mask(roi, exclude, valid, inner=2, min_px=350):
    """surround of a ROI: pixels outside the excluded ROIs, from `inner` pixels away until at least min_px pixels are collected"""
    keep = ndi.binary_dilation(roi, iterations=inner); grown = keep.copy()
    for _ in range(80):
        grown = ndi.binary_dilation(grown, iterations=1); ring = grown & ~keep & ~exclude & valid
        if ring.sum() >= min_px: break
    return ring


def build_axons(A, B, shape, d, valid):
    (sa, ia), (sb, ib) = A, B; dy, dx = d
    ma = {i: roi_mask(sa[i], shape) & valid for i in np.where(ia)[0]}
    mb = {i: roi_mask(sb[i], shape, dy, dx) & valid for i in np.where(ib)[0]}
    pairs = sorted(((np.sum(a & b) / max(min(a.sum(), b.sum()), 1), i, j) for i, a in ma.items() for j, b in mb.items()), reverse=True)
    usedA, usedB, ax = set(), set(), []
    for f, i, j in pairs:
        if f >= 0.5 and i not in usedA and j not in usedB:
            ax.append(dict(ia=int(i), ib=int(j), mask=ma[i], overlap=float(f))); usedA.add(i); usedB.add(j)
    ax.sort(key=lambda q: q['ia'])
    ax += [dict(ia=int(i), ib=None, mask=ma[i], overlap=0.0) for i in ma if i not in usedA]
    ax += [dict(ia=None, ib=int(j), mask=mb[j], overlap=0.0) for j in mb if j not in usedB]
    for k, q in enumerate(ax):
        q['n'] = k + 1; q['member'] = 'both' if q['ia'] is not None and q['ib'] is not None else ('only A' if q['ia'] is not None else 'only B')
    return ax


def to_b(mask, d):
    """flat pixel indices in B's coordinates of a mask given in A's coordinates"""
    y, x = np.nonzero(mask); y = y - d[0]; x = x - d[1]
    ok = (y >= 0) & (y < mask.shape[0]) & (x >= 0) & (x < mask.shape[1])
    return y[ok] * mask.shape[1] + x[ok]


def flag_blob(axons, session, um_px):
    """mark axons on the bright blob that the cross-session FOV analysis (fov_matching) classed as not an axon; no flag if no pose is known"""
    try:
        import fov_common as fc
        pose = {r['session']: r for r in csv.DictReader(open(os.path.join(fc.OUT, 'fov_pose.csv')))}[session]
        ly, lx = (fc.LM[0] - float(pose['y_um'])) / um_px, (fc.LM[1] - float(pose['x_um'])) / um_px
        for q in axons:
            y, x = np.nonzero(q['mask']); q['blob'] = bool(np.hypot(y.mean() - ly, x.mean() - lx) * um_px < fc.BLOB_R)
    except (ImportError, KeyError, OSError):
        for q in axons: q['blob'] = False


# ------------------------------------------------------------------------------------------------ per-recording measurements
def context(session, n):
    X = xc.load_xs(session); tca = np.asarray(X['tca'], float)
    if len(tca) != n: raise ValueError('%s: 2P time base has %d frames, data.bin %d' % (session, len(tca), n))
    keys = [str(k) for k in np.atleast_1d(X['blk_key'])]; spans = np.atleast_2d(np.asarray(X['blk_span'], float))
    beh = {}
    tc = np.atleast_1d(np.asarray(X.get('tcam', []), float))
    if tc.size:
        bad = np.atleast_1d(np.asarray(X.get('PupilBad', []), float))
        for k, nm in (('face', 'FacePadME'), ('whisk', 'WhiskOn'), ('pupil', 'PupilArea')):
            v = np.atleast_1d(np.asarray(X.get(nm, []), float))
            if v.size != tc.size: continue
            v = v.copy()
            if k == 'pupil' and bad.size == tc.size: v[bad > 0] = np.nan
            beh[k] = v
    return dict(tca=tca, blocks=list(zip(keys, spans)), tcam=tc, beh=beh, X=X)


def nanstat(f, v): return float(f(v)) if np.isfinite(v).any() else float('nan')


def shared_activity(T, idx, n_ax, fs, bright, a, b):
    """mean covariance between all pairs of the axons in idx, of (F - 0.5 Fneu - running median) / brightness, 1 s smoothing.
    Photon noise is independent between axons, so it does not contribute."""
    X = []
    for k, i in enumerate(idx):
        Fc = T[i, a:b].astype(float) - bq.NEUROPIL * T[n_ax + i, a:b]
        X.append(ndi.uniform_filter1d(Fc - bq.running_pct(Fc, fs, 30, 50), int(round(fs))) / max(bright[k], 1e-3))
    C = np.cov(np.stack(X)); return float(C[np.triu_indices(len(idx), 1)].mean())


def measure_session(s, masks, n_ax, shared_idx):
    """per-axon metrics (whole session and per window) + image metrics; masks: [roi 1..N, ring 1..N, background, bright, field]"""
    M = bq.movie_pass(s['name'], masks, win_s=WIN_S, label=label(s['name']))
    n = int(M['n_frames']); fs = float(M['fs']); wf = int(M['win_frames']); nwin = len(M['win_mean']); T = M['traces']
    g, c, dk = s['fit']['gain'], s['fit']['intercept'], s['dark']
    npix = np.array([len(m) for m in masks])
    C = context(s['name'], n)
    ax = [bq.trace_metrics(T[k], T[n_ax + k], fs, g, c, dk, npix[k]) for k in range(n_ax)]
    bright = [ax[i]['F'] for i in shared_idx]
    spans = [(w * wf, n if w == nwin - 1 else (w + 1) * wf) for w in range(nwin)]
    win = []
    xo, yo = np.asarray(s['ops']['xoff'], float), np.asarray(s['ops']['yoff'], float)
    k = int(round(60 * fs)) | 1
    jit = np.hypot(xo - ndi.uniform_filter1d(xo, k), yo - ndi.uniform_filter1d(yo, k))
    for w, (a, b) in enumerate(spans):
        q = [bq.trace_metrics(T[i, a:b], T[n_ax + i, a:b], fs, g, c, dk, npix[i], pipeline=False) for i in range(n_ax)]
        t0, t1 = C['tca'][a], C['tca'][b - 1]
        inb = (C['tcam'] >= t0) & (C['tcam'] <= t1) if C['tcam'].size else np.zeros(0, bool)
        beh = {kk: nanstat(np.nanmean if kk == 'whisk' else np.nanmedian, v[inb]) if inb.any() else float('nan') for kk, v in C['beh'].items()}
        win.append(dict(t=(0.5 * (t0 + t1) - C['tca'][0]) / 60, frames=(a, b), axon_q=q,
                        background=float(T[2 * n_ax, a:b].mean()) - dk, bright=float(T[2 * n_ax + 1, a:b].mean()) - dk, field=float(T[2 * n_ax + 2, a:b].mean()) - dk,
                        motion=float(np.std(jit[a:b])), shared=shared_activity(T, shared_idx, n_ax, fs, bright, a, b), beh=beh))
    return dict(M=M, C=C, ax=ax, win=win, fs=fs, n=n, npix=npix, shared=shared_activity(T, shared_idx, n_ax, fs, bright, 0, n))


def sharpness(img, valid):
    """fine-detail contrast: sd of the 1-8 px band / mean brightness"""
    return float(np.std(dog(img)[valid]) / np.mean(img[valid]))


# ------------------------------------------------------------------------------------------------ comparison rule
def compare(va, vb):
    """medians of the 5-min windows of both recordings; 'differs' only if the difference exceeds 2 x the pooled SD between windows
    of one recording AND 5 % of the reference value"""
    va = np.asarray(va, float); vb = np.asarray(vb, float); va = va[np.isfinite(va)]; vb = vb[np.isfinite(vb)]
    a, b = float(np.median(va)), float(np.median(vb))
    dof = max(len(va) + len(vb) - 2, 1)
    sp = math.sqrt((np.sum((va - va.mean()) ** 2) + np.sum((vb - vb.mean()) ** 2)) / dof)
    return dict(a=a, b=b, ratio=b / a if a else float('nan'), spread=sp, differs=bool(abs(b - a) > 2 * sp and abs(b - a) > 0.05 * abs(a)))


def words(c, up='higher', down='lower'):
    pct = 100 * (c['ratio'] - 1)
    if not c['differs']: return 'no clear change (%+.0f %%)' % pct
    return '%.0f %% %s' % (abs(pct), up if pct > 0 else down)


# ------------------------------------------------------------------------------------------------ figures
def imshow(a, img, title, **kw):
    h = a.imshow(img, interpolation='nearest', **kw); a.set_title(title, fontsize=9); a.set_xticks([]); a.set_yticks([])
    for s in a.spines.values(): s.set_visible(False)
    return h


def scale_bar(a, um_px, shape, um=20):
    L = um / um_px; y = shape[0] - 18; a.plot([14, 14 + L], [y, y], color='w', lw=3); a.text(14 + L / 2, y - 8, '%d um' % um, color='w', ha='center', fontsize=7)


def fig_image(OUT, la, lb, IA, IB, valid, axons, um_px, shift, sim, comp):
    yy, xx = np.nonzero(valid); sl = (slice(yy.min(), yy.max() + 1), slice(xx.min(), xx.max() + 1))
    A, B, V = IA[sl], IB[sl], valid[sl]
    vmax = np.percentile(np.concatenate([A[V], B[V]]), 99.5)
    fig, ax = plt.subplots(2, 3, figsize=(14.5, 10), layout='constrained')
    for a, img, l in ((ax[0, 0], A, la), (ax[0, 1], B, lb)):
        imshow(a, img, '%s mean image (median %.1f counts)' % (l, np.median(img[V])), cmap='gray', vmin=0, vmax=vmax); scale_bar(a, um_px, img.shape)
    D = B - A; lim = np.percentile(np.abs(D[V]), 99.5)
    h = imshow(ax[0, 2], D, 'Difference %s - %s: median %+.1f counts' % (lb, la, np.median(D[V])), cmap=DIVERGE, vmin=-lim, vmax=lim)
    fig.colorbar(h, ax=ax[0, 2], shrink=0.8, label='counts (red = brighter in %s)' % lb)
    for a, img, l, which, col in ((ax[1, 0], A, la, 'ia', CA), (ax[1, 1], B, lb, 'ib', CB)):
        n = sum(q[which] is not None for q in axons)
        imshow(a, img, '%s: %d accepted ROIs (dashed = not accepted here)' % (l, n), cmap='gray', vmin=0, vmax=vmax)
        for q in axons:
            m = q['mask'][sl].astype(float); ok = q[which] is not None
            a.contour(m, [0.5], colors=[col if ok else '#f0efec'], linewidths=1.2 if ok else 0.8, linestyles='solid' if ok else 'dashed')
            y, x = np.nonzero(m)
            if len(y): a.text(x.max() + 3, y.mean(), str(q['n']), color='w', fontsize=7, va='center')
    sa, sb = ndi.gaussian_filter(IA, 2)[sl], ndi.gaussian_filter(IB, 2)[sl]
    floor = 0.25 * np.median(A[V])
    R = np.where((sa > floor) & (sb > floor), np.log2(np.maximum(sb, floor) / np.maximum(sa, floor)), 0)
    h = imshow(ax[1, 2], R, 'Ratio %s / %s: median %.2f x' % (lb, la, 2 ** np.median(R[V])), cmap=DIVERGE, vmin=-1, vmax=1)
    cb = fig.colorbar(h, ax=ax[1, 2], shrink=0.8, ticks=[-1, -0.585, 0, 0.585, 1]); cb.ax.set_yticklabels(['0.5x', '0.67x', '1x', '1.5x', '2x'])
    fig.suptitle('Did the image change?  Same structures (shift %.1f, %.1f px; match r = %.2f after local alignment, %.2f within %s itself)\n'
                 'Whole field %s, fine detail %s in %s' % (shift[0], shift[1], sim['first_b'], sim['within_a'], la,
                                                          words(comp['field'], 'brighter', 'dimmer'), words(comp['sharp'], 'stronger', 'weaker'), lb), fontsize=12, fontweight='bold')
    fig.savefig(os.path.join(OUT, '1_image.png')); plt.close(fig)


def paired(a, va, vb, axons, la, lb, ylabel, title):
    for q, x, y in zip(axons, va, vb):
        a.plot([0, 1], [x, y], color='#9a998f', lw=1, ls='-' if q['member'] == 'both' else ':', zorder=1)
    a.scatter(np.zeros(len(va)), va, s=34, color=CA, edgecolor='w', lw=1.5, zorder=2); a.scatter(np.ones(len(vb)), vb, s=34, color=CB, edgecolor='w', lw=1.5, zorder=2)
    for q, x, y in zip(axons, va, vb):
        if q['member'] == 'both': a.text(1.07, y, str(q['n']), fontsize=6, color=INK2, va='center')
    both = np.array([q['member'] == 'both' for q in axons])
    for x, v, c in ((-0.2, va, CA), (1.27, vb, CB)):
        a.plot([x - 0.08, x + 0.08], [np.median(np.asarray(v)[both])] * 2, color=c, lw=4, solid_capstyle='butt')
    a.set_xticks([0, 1]); a.set_xticklabels([la, lb]); a.set_xlim(-0.4, 1.45); a.set_ylabel(ylabel); a.set_title(title, fontsize=9.5)
    a.yaxis.grid(True, color=GRID_C, lw=0.6); a.set_axisbelow(True); a.set_ylim(bottom=min(0, a.get_ylim()[0]))


def strips(a, va, vb, la, lb, ylabel, title):
    for i, (v, c) in enumerate(((va, CA), (vb, CB))):
        a.scatter(i + np.linspace(-0.12, 0.12, len(v)), v, color=c, s=34, edgecolor='w', lw=1.2, zorder=2); a.plot([i - 0.2, i + 0.2], [np.median(v)] * 2, color=c, lw=3)
    a.set_xticks([0, 1]); a.set_xticklabels([la, lb]); a.set_xlim(-0.4, 1.4); a.set_ylim(bottom=min(0, min(min(va), min(vb))), top=1.15 * max(max(va), max(vb))); a.set_ylabel(ylabel)
    a.yaxis.grid(True, color=GRID_C, lw=0.6); a.set_axisbelow(True); a.set_title(title, fontsize=9.5)


def fig_quality(OUT, la, lb, SA, SB, axons, comp, split, headline):
    fig, ax = plt.subplots(2, 4, figsize=(18, 10), layout='constrained')
    get = lambda s, k, f=1.0: [f * m[k] for m in s['R']['ax']]
    a = ax[0, 0]
    for s, c, l in ((SA, CA, la), (SB, CB, lb)):
        f = s['fit']; a.scatter(f['x'], f['y'], s=18, color=c, label='%s: %.1f counts per photon' % (l, f['gain']))
        xx = np.array([f['x'].min(), f['x'].max()]); a.plot(xx, f['gain'] * xx + f['intercept'], color=c, lw=1.6)
    a.set_xlabel('pixel mean (raw counts)'); a.set_ylabel('pixel variance (counts$^2$)'); a.legend(frameon=False, fontsize=7.5, loc='upper left')
    a.set_title('Recording: detector gain\n%s' % words(comp['gain']), fontsize=9.5)
    strips(ax[0, 1], [w['background'] for w in SA['R']['win']], [w['background'] for w in SB['R']['win']], la, lb, 'counts above dark (dot = 5-min window)',
           'Recording: background light\n%s' % words(comp['background']))
    paired(ax[0, 2], get(SA, 'F'), get(SB, 'F'), axons, la, lb, 'mean in ROI, counts above dark', 'Recording: axon brightness\n%s' % words(comp['axon'], 'brighter', 'dimmer'))
    paired(ax[0, 3], get(SA, 'noise_rel', 100), get(SB, 'noise_rel', 100), axons, la, lb, 'frame noise, % of brightness', 'Recording: noise for its brightness\n%s' % words(comp['noise_rel']))
    paired(ax[1, 0], get(SA, 'signal_rel', 100), get(SB, 'signal_rel', 100), axons, la, lb, 'activity SD (noise removed), % of brightness',
           'Signal: typical activity\n%s' % words(comp['signal_rel'], 'stronger', 'weaker'))
    big = lambda s: [100 * m['tr_big'] / max(m['F'], 1e-3) for m in s['R']['ax']]
    paired(ax[1, 1], big(SA), big(SB), axons, la, lb, 'P99.9 + P0.1, % of brightness', 'Signal: largest transients\n%s' % words(comp['big_rel'], 'larger', 'smaller'))
    strips(ax[1, 2], [1e4 * w['shared'] for w in SA['R']['win']], [1e4 * w['shared'] for w in SB['R']['win']], la, lb, 'covariance between axons (%$^2$, dot = 5-min window)',
           'Signal: activity shared between axons\n%s' % words(comp['shared'], 'stronger', 'weaker'))
    a = ax[1, 3]
    both = np.array([q['member'] == 'both' for q in axons])
    for k, key in enumerate(('recording', 'signal', 'total')):
        v = split[key]; j = np.linspace(-0.2, 0.2, len(v))
        a.scatter(k + j[both], v[both], s=30, color=INK2, edgecolor='w', lw=1, zorder=2)
        m = float(np.median(v[both])); a.plot([k - 0.3, k + 0.3], [m, m], color=INK, lw=3); a.text(k, 2.7, '%.2f x' % m, ha='center', fontsize=9, color=INK, fontweight='bold')
    a.axhline(1, color=INK2, lw=0.8); a.set_yscale('log'); a.set_yticks([0.25, 0.5, 1, 2]); a.set_yticklabels(['1/4', '1/2', '1', '2']); a.minorticks_off()
    a.set_ylim(0.2, 3.3); a.set_xticks([0, 1, 2]); a.set_xticklabels(['recording\n(noise)', 'signal\n(activity)', 'SNR\n(product)']); a.set_xlim(-0.5, 2.5)
    a.set_ylabel('factor on SNR, %s / %s' % (lb, la)); a.set_title('Which part changed the SNR?\n(below 1 = worse in %s)' % lb, fontsize=9.5)
    fig.suptitle(headline, fontsize=12, fontweight='bold')
    fig.supxlabel('Dots joined by a solid line = axon accepted in both recordings (%d, used for the medians; numbered); dotted = accepted in one only (%d). The same pixels are read from both movies. '
                  'Panel 8 shows the %d shared axons.' % (both.sum(), (~both).sum(), both.sum()), fontsize=8, color=INK2)
    fig.savefig(os.path.join(OUT, '2_quality_vs_signal.png')); plt.close(fig)


def fig_time(OUT, la, lb, SA, SB, axons):
    both = [i for i, q in enumerate(axons) if q['member'] == 'both']
    med = lambda w, k, f=1.0: f * float(np.median([w['axon_q'][i][k] for i in both]))
    rows = [('background\n(counts)', lambda w: w['background']), ('axon brightness\n(counts)', lambda w: med(w, 'F')), ('noise / brightness\n(%)', lambda w: med(w, 'noise_rel', 100)),
            ('activity SD /\nbrightness (%)', lambda w: med(w, 'signal_rel', 100)), ('shared activity\n(covariance, %$^2$)', lambda w: 1e4 * w['shared']),
            ('transients\nper min', lambda w: med(w, 'events')), ('fine-detail\ncontrast', lambda w: w['sharp']), ('image match to\n%s (r)' % la, lambda w: w['r_ref']),
            ('motion jitter\n(px SD)', lambda w: w['motion']), ('face motion\n(median)', lambda w: w['beh'].get('face', np.nan)), ('whisking\n(fraction)', lambda w: w['beh'].get('whisk', np.nan)),
            ('pupil area\n(median)', lambda w: w['beh'].get('pupil', np.nan))]
    dur = [S['R']['n'] / S['R']['fs'] / 60 for S in (SA, SB)]
    fig, ax = plt.subplots(len(rows), 2, figsize=(13, 18), sharex='col', sharey='row', gridspec_kw={'width_ratios': dur}, layout='constrained')
    for j, (S, col, l) in enumerate(((SA, CA, la), (SB, CB, lb))):
        C = S['R']['C']; t0 = C['tca'][0]
        for i, (name, f) in enumerate(rows):
            a = ax[i, j]
            for key, span in C['blocks']:
                x0, x1 = (span - t0) / 60
                if key != 'spont': a.axvspan(x0, x1, color='#e8e7e2', lw=0, zorder=0)
                if i == 0: a.text((x0 + x1) / 2, 1.02, key.replace('loom_', 'loom '), transform=a.get_xaxis_transform(), ha='center', va='bottom', fontsize=6.5, color=INK2, rotation=30)
            a.plot([w['t'] for w in S['R']['win']], [f(w) for w in S['R']['win']], '-o', color=col, lw=2, ms=5, mec='w')
            a.yaxis.grid(True, color=GRID_C, lw=0.6); a.set_axisbelow(True)
            if j == 0: a.set_ylabel(name)
        ax[0, j].set_title(l, pad=34, color=INK); ax[-1, j].set_xlabel('time in recording (min)'); ax[-1, j].set_xlim(0, dur[j])
    for i, (name, _) in enumerate(rows):
        lo, hi = ax[i, 0].get_ylim()
        if not name.startswith('image'): ax[i, 0].set_ylim(min(lo, 0), hi * 1.05 if hi > 0 else hi)
    fig.suptitle('The same measures in 5-min windows (axon values: median of the %d shared axons; grey = visual stimulus on)' % len(both), fontsize=12, fontweight='bold')
    fig.savefig(os.path.join(OUT, '3_over_time.png'), dpi=120); plt.close(fig)


def fig_traces(OUT, la, lb, SA, SB, axons):
    n = len(axons); dur = [S['R']['n'] / S['R']['fs'] / 60 for S in (SA, SB)]
    fig, ax = plt.subplots(n, 2, figsize=(16, 1.05 * n + 1), sharex='col', gridspec_kw={'width_ratios': dur}, squeeze=False, layout='constrained')
    for i, q in enumerate(axons):
        tr = []
        for S in (SA, SB):
            T = S['R']['M']['traces']; fs = S['R']['fs']; Fc = T[i].astype(float) - bq.NEUROPIL * T[n + i].astype(float)
            tr.append(ndi.uniform_filter1d(Fc - bq.running_pct(Fc, fs, 60, 10), int(round(0.5 * fs))))
        hi = max(t.max() for t in tr); lo = min(np.percentile(t, 0.1) for t in tr)
        for j, (t, S, col, key) in enumerate(((tr[0], SA, CA, 'ia'), (tr[1], SB, CB, 'ib'))):
            a = ax[i, j]; a.plot(np.arange(len(t)) / S['R']['fs'] / 60, t, color=col, lw=0.5); a.set_ylim(lo - 0.05 * (hi - lo), hi + 0.05 * (hi - lo)); a.set_xlim(0, dur[j])
            if q[key] is None: a.text(0.005, 0.95, 'not accepted in this recording', transform=a.transAxes, fontsize=6.5, color=INK2, va='top')
            if j == 1: a.set_yticklabels([])
            a.tick_params(labelsize=7)
        ax[i, 0].set_ylabel('%s %d\ncounts' % ('blob' if q['blob'] else 'axon', q['n']), fontsize=7.5)
    ax[0, 0].set_title(la); ax[0, 1].set_title(lb); ax[-1, 0].set_xlabel('min'); ax[-1, 1].set_xlabel('min')
    fig.suptitle('Traces of the same pixels in both recordings (F - 0.5 Fneu - running baseline, 0.5 s smoothing; raw counts, one y scale per row, same time scale)', fontsize=11, fontweight='bold')
    fig.savefig(os.path.join(OUT, '4_traces.png'), dpi=120); plt.close(fig)


# ------------------------------------------------------------------------------------------------ the pair: same pixels in both
def out_dir(na, nb):
    p = os.path.join(AX, 'plots', 'brightness_qc', '%s_vs_%s' % (na.replace('Animal', ''), nb.split('_')[-1])); os.makedirs(p, exist_ok=True)
    return p


def setup_pair(na, nb):
    """settings and detector of both sessions, the union of their accepted ROIs and the pixel sets read from both movies
    (also used by events_pair.py).  masks (A coordinates): [ROI 1..N, ring 1..N, background, bright, field]"""
    la, lb = label(na), label(nb)
    S = []
    for nm in (na, nb):
        print('== settings / detector', nm, flush=True)
        ops, stat, ic = bq.load_s2p(nm); hdr = bq.header_info(nm); z = bq.raw_noise(nm)
        fit = bq.gain_fit(z['mbin'], z['mval'], z['v'])
        per_block = [bq.gain_fit(z['mbin'][k], z['mval'][k], z['v'][k], min_px=100)['gain'] for k in range(len(z['mbin']))]
        S.append(dict(name=nm, ops=ops, stat=stat, iscell=ic, hdr=hdr, fit=fit, gain_blocks=np.array(per_block), dark=bq.dark_level(z['hist']),
                      mean=np.asarray(ops['meanImg'], float), n_blocks_raw=len(z['mbin'])))
    SA, SB = S
    shape = SA['mean'].shape
    if SB['mean'].shape != shape: raise ValueError('different image sizes: %s %s (this comparison needs the same pixel grid)' % (shape, SB['mean'].shape))
    dy, dx, fdy, fdx = find_shift(SA['mean'], SB['mean']); d = (dy, dx)
    print('shift of %s onto %s: %d, %d px (sub-pixel %.2f, %.2f)' % (lb, la, dy, dx, fdy, fdx))
    valid = np.zeros(shape, bool)
    (ya0, ya1), (xa0, xa1) = SA['ops']['yrange'], SA['ops']['xrange']; (yb0, yb1), (xb0, xb1) = SB['ops']['yrange'], SB['ops']['xrange']
    valid[max(ya0, yb0 + dy) + 2:min(ya1, yb1 + dy) - 2, max(xa0, xb0 + dx) + 2:min(xa1, xb1 + dx) - 2] = True
    axons = build_axons((SA['stat'], SA['iscell']), (SB['stat'], SB['iscell']), shape, d, valid); n_ax = len(axons)
    um_px = SA['hdr'][-1]['fov_x_um'] / shape[1]
    flag_blob(axons, na, um_px)
    both = [i for i, q in enumerate(axons) if q['member'] == 'both']
    print('axons: %d (%s)' % (n_ax, ', '.join('%s %d' % (k, sum(q['member'] == k for q in axons)) for k in ('both', 'only A', 'only B'))))
    # surround rings and background leave out the accepted ROIs of both recordings only: ALL suite2p ROIs (incl. large rejected ones) cover ~60 % of the field
    acc_rois = np.zeros(shape, bool)
    for q in axons: acc_rois |= q['mask']
    for st, ic, shift in ((SA['stat'], SA['iscell'], (0, 0)), (SB['stat'], SB['iscell'], d)):
        for i in np.where(ic)[0]: acc_rois |= roi_mask(st[i], shape, *shift)
    rings = [ring_mask(q['mask'], acc_rois, valid) for q in axons]
    # background / bright-structure pixels chosen from the average of BOTH images, so neither recording is favoured
    mb_al = np.roll(SB['mean'], d, (0, 1))
    comb = 0.5 * (SA['mean'] / np.median(SA['mean'][valid]) + mb_al / np.median(mb_al[valid]))
    bg = valid & ~ndi.binary_dilation(acc_rois, iterations=3) & (comb <= np.percentile(comb[valid], 30))
    br = valid & (comb >= np.percentile(comb[valid], 95))
    return dict(S=S, shape=shape, shift=(dy, dx, fdy, fdx), valid=valid, axons=axons, n_ax=n_ax, um_px=um_px, both=both, rings=rings,
                masks=[q['mask'] for q in axons] + rings + [bg, br, valid])


def pixel_sets(P):
    """flat pixel indices of the masks, for the reference movie and for the other movie"""
    return [np.flatnonzero(m) for m in P['masks']], [to_b(m, P['shift'][:2]) for m in P['masks']]


# ------------------------------------------------------------------------------------------------ main
def main(na='AnimalRB24_261027_1456', nb='AnimalRB24_261027_1534'):
    la, lb = label(na), label(nb)
    OUT = out_dir(na, nb)
    P = setup_pair(na, nb)
    S, valid, axons, n_ax, um_px, both, rings = (P[k] for k in ('S', 'valid', 'axons', 'n_ax', 'um_px', 'both', 'rings'))
    SA, SB = S
    dy, dx, fdy, fdx = P['shift']; d = (dy, dx)
    sets_a, sets_b = pixel_sets(P)
    SA['R'] = measure_session(SA, sets_a, n_ax, both)
    SB['R'] = measure_session(SB, sets_b, n_ax, both)

    # ---- images (counts above dark); B aligned to A to sub-pixel accuracy for display and structure match, whole pixels for sharpness
    ma_, mb_ = SA['R']['M']['mean'].astype(float), SB['R']['M']['mean'].astype(float)
    IA = ma_ - SA['dark']; IB = fshift(mb_, fdy, fdx) - SB['dark']
    sharp_all = (sharpness(IA, valid), sharpness(np.roll(mb_, d, (0, 1)) - SB['dark'], valid))
    wa, wb = SA['R']['M']['win_mean'].astype(float), SB['R']['M']['win_mean'].astype(float)
    for k, (w, img) in enumerate(zip(SA['R']['win'], wa)):
        w['sharp'] = sharpness(img - SA['dark'], valid)
        w['r_ref'] = local_r(np.delete(wa, k, 0).mean(0), img)                      # reference window against the OTHER windows of A
    for w, img in zip(SB['R']['win'], wb):
        w['sharp'] = sharpness(np.roll(img, d, (0, 1)) - SB['dark'], valid)
        w['r_ref'] = local_r(ma_, fshift(img, fdy, fdx))
    sim = dict(first_b=SB['R']['win'][0]['r_ref'], last_b=SB['R']['win'][-1]['r_ref'], within_a=float(np.median([w['r_ref'] for w in SA['R']['win']])),
               a_first_last=local_r(wa[0], wa[-1]), b_first_last=local_r(wb[0], wb[-1]), whole=local_r(ma_, fshift(mb_, fdy, fdx)))

    # ---- checks of the extraction against suite2p, the aggregated file and the time base
    checks = []
    for s, key in ((SA, 'ia'), (SB, 'ib')):
        F = np.load(os.path.join(bq.s2p_dir(s['name']), 'F.npy'), mmap_mode='r'); Fn = np.load(os.path.join(bq.s2p_dir(s['name']), 'Fneu.npy'), mmap_mode='r')
        if F.shape[1] != s['R']['n']: raise ValueError('F.npy has %d frames, data.bin %d' % (F.shape[1], s['R']['n']))
        own = [(i, q[key]) for i, q in enumerate(axons) if q[key] is not None]
        T = s['R']['M']['traces']
        r = [np.corrcoef(F[j], T[i])[0, 1] for i, j in own]
        rn = [np.corrcoef(Fn[j], T[n_ax + i])[0, 1] for i, j in own]; qn = [T[n_ax + i].mean() / Fn[j].mean() for i, j in own]
        rm = np.corrcoef(s['mean'][valid], s['R']['M']['mean'][valid])[0, 1]
        acc = list(np.where(s['iscell'])[0]); X = s['R']['C']['X']; dp = np.atleast_2d(X['dFF_pipe'])
        sig, neu, _ = xc.signal_like_v3(dp, np.atleast_2d(X['F']) - bq.NEUROPIL * np.atleast_2d(X['Fneu']), s['R']['fs']); s['n_sig'] = int(sig.sum())
        s['cls'] = {j: ('neuropil' if neu[k] else ('signal' if sig[k] else 'noise')) for k, j in enumerate(acc)} if len(acc) == len(sig) else {}
        rp = [np.corrcoef(bq.pipeline_dff(np.asarray(F[j]), np.asarray(Fn[j]), s['R']['fs']), dp[acc.index(j)])[0, 1] for _, j in own[:3]] if len(dp) == len(acc) else []
        checks.append('%s: frames data.bin = F.npy = 2P time base = %d; mean image vs suite2p meanImg r = %.4f; my ROI traces vs F.npy r median %.3f (min %.3f); my rings vs Fneu.npy r median %.3f, level ratio %.2f; '
                      'my copy of the pipeline dF/F vs the aggregated one r = %s' % (label(s['name']), s['R']['n'], rm, np.median(r), np.min(r), np.median(rn), np.median(qn), ', '.join('%.3f' % v for v in rp) or 'not checked'))
    checks.append('surround ring pixels per axon: %d - %d' % (min(r.sum() for r in rings), max(r.sum() for r in rings)))

    # ---- comparisons (windows of 5 min; axon values = median over the shared axons)
    wmed = lambda s, k: [np.median([w['axon_q'][i][k] for i in both]) for w in s['R']['win']]
    wv = lambda s, k: [w[k] for w in s['R']['win']]
    comp = {k: compare(wv(SA, k), wv(SB, k)) for k in ('background', 'field', 'bright', 'sharp', 'motion', 'shared')}
    for k, src in (('axon', 'F'), ('neuropil', 'Fneu'), ('contrast', 'contrast'), ('F0', 'F0'), ('noise', 'noise'), ('noise_rel', 'noise_rel'), ('signal_sd', 'signal_sd'),
                   ('signal_rel', 'signal_rel'), ('size', 'tr_size'), ('big', 'tr_big'), ('events', 'events')):
        comp[k] = compare(wmed(SA, src), wmed(SB, src))
    brel = lambda s: [np.median([w['axon_q'][i]['tr_big'] / w['axon_q'][i]['F'] for i in both]) for w in s['R']['win']]
    comp['big_rel'] = compare(brel(SA), brel(SB))
    # the gain headline uses the pooled fits, its spread the per-block fits
    comp['gain'] = compare(SA['gain_blocks'], SB['gain_blocks'])
    comp['gain'].update(a=SA['fit']['gain'], b=SB['fit']['gain'], ratio=SB['fit']['gain'] / SA['fit']['gain'])
    comp['gain']['differs'] = bool(abs(comp['gain']['b'] - comp['gain']['a']) > 2 * comp['gain']['spread'] and abs(comp['gain']['ratio'] - 1) > 0.05)

    # ---- SNR split per axon (whole session)
    R = lambda s, k: np.array([s['R']['ax'][i][k] for i in range(n_ax)], float)
    floor = lambda s: np.maximum(R(s, 'signal_rel'), 0.1 * R(s, 'noise_rel'))
    split = dict(recording=R(SA, 'noise_rel') / R(SB, 'noise_rel'), signal=floor(SB) / floor(SA))
    split['total'] = split['recording'] * split['signal']
    sm = {k: float(np.median(v[both])) for k, v in split.items()}
    noblob = [i for i in both if not axons[i]['blob']]
    sm_nb = {k: float(np.median(v[noblob])) for k, v in split.items()}
    worse = [n for n, w in (('detector gain changed', comp['gain']['differs']), ('axons dimmer', comp['axon']['differs'] and comp['axon']['ratio'] < 1),
                            ('more noise for the brightness', comp['noise_rel']['differs'] and comp['noise_rel']['ratio'] > 1),
                            ('lower axon contrast', comp['contrast']['differs'] and comp['contrast']['ratio'] < 1),
                            ('less fine detail', comp['sharp']['differs'] and comp['sharp']['ratio'] < 1), ('more motion', comp['motion']['differs'] and comp['motion']['ratio'] > 1)) if w]
    headline = ('%s vs %s.  Recording: %s.\nSNR of the shared axons %.2f x  =  recording part %.2f x  times  signal part %.2f x'
                % (lb, la, ('worse in: ' + ', '.join(worse)) if worse else 'no measure got worse (gain, brightness, noise, contrast, detail, motion)', sm['total'], sm['recording'], sm['signal']))
    # (medians of three per-axon factors: the median of products is close to, not exactly, the product of medians)

    fig_image(OUT, la, lb, IA, IB, valid, axons, um_px, (fdy, fdx), sim, comp)
    fig_quality(OUT, la, lb, SA, SB, axons, comp, split, headline)
    fig_time(OUT, la, lb, SA, SB, axons)
    fig_traces(OUT, la, lb, SA, SB, axons)

    # ---- tables
    keys = list(SA['R']['ax'][0].keys())
    with open(os.path.join(OUT, 'per_axon.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['axon', 'recording', 'member', 'blob', 'suite2p_roi', 'class_V3', 'npix', 'ring_px'] + keys)
        for i, q in enumerate(axons):
            for s, key, l in ((SA, 'ia', la), (SB, 'ib', lb)):
                w.writerow([q['n'], l, q['member'].replace('A', la).replace('B', lb), 'yes' if q['blob'] else '', '' if q[key] is None else q[key], s['cls'].get(q[key], ''),
                            int(s['R']['npix'][i]), int(s['R']['npix'][n_ax + i])] + ['%.5g' % s['R']['ax'][i][k] for k in keys])
    # grey spontaneous block of B alone (closest condition to A)
    spont = None
    C = SB['R']['C']; T = SB['R']['M']['traces']
    sp = [span for key, span in C['blocks'] if key == 'spont']
    if sp:
        a0, a1 = np.searchsorted(C['tca'], sp[0][0]), np.searchsorted(C['tca'], sp[0][1])
        q = [bq.trace_metrics(T[i, a0:a1], T[n_ax + i, a0:a1], SB['R']['fs'], SB['fit']['gain'], SB['fit']['intercept'], SB['dark'], SB['R']['npix'][i]) for i in range(n_ax)]
        spont = {k: float(np.median([q[i][k] for i in both])) for k in keys}
        spont['background'] = float(T[2 * n_ax, a0:a1].mean()) - SB['dark']
        spont['shared'] = shared_activity(T, both, n_ax, SB['R']['fs'], [q[i]['F'] for i in both], a0, a1)
    rows = []
    def add(name, a, b, s='', ratio=None, spread='', differs=''):
        if ratio is None:
            try: ratio = '%.3g' % (float(b) / float(a))
            except (ValueError, ZeroDivisionError, TypeError): ratio = ''
        rows.append([name, a, b, s, ratio, spread, differs])
    for k in ('laser_pct', 'zoom', 'pixels_x', 'pixels_y', 'fov_x_um', 'fov_y_um', 'frame_rate', 'fastz_um', 'stage_xyz', 'n_slices', 'channel_offset', 'offset_subtracted', 'log_average', 'depth_power_factor', 'pmt_gain_logged'):
        vals = ['/'.join(dict.fromkeys(str(r.get(k)) for r in s['hdr'] if k in r)) for s in S]
        add('setting: ' + k, vals[0], vals[1], ratio='')
    fm = lambda v: '%.4g' % v
    add('minutes', fm(SA['R']['n'] / SA['R']['fs'] / 60), fm(SB['R']['n'] / SB['R']['fs'] / 60))
    add('accepted ROIs', int(SA['iscell'].sum()), int(SB['iscell'].sum()))
    add('signal-like ROIs (V3 criterion)', SA['n_sig'], SB['n_sig'])
    add('dark level (counts)', SA['dark'], SB['dark'], ratio='')
    add('gain fit R2', fm(SA['fit']['r2']), fm(SB['fit']['r2']), ratio='')
    names = {'gain': ('detector gain (counts per photon)', None), 'background': ('background (counts above dark)', 'background'), 'field': ('whole field mean (counts)', None),
             'bright': ('brightest 5 % of pixels (counts)', None), 'axon': ('axon brightness (counts)', 'F'), 'neuropil': ('surround brightness (counts)', 'Fneu'),
             'contrast': ('axon contrast (ROI - surround) / surround', 'contrast'), 'F0': ('baseline after neuropil subtraction F0 (counts)', 'F0'),
             'noise': ('noise per frame (counts)', 'noise'), 'noise_rel': ('noise per frame / brightness', 'noise_rel'), 'signal_sd': ('activity SD, noise removed (counts)', 'signal_sd'),
             'signal_rel': ('activity SD / brightness', 'signal_rel'), 'shared': ('activity shared between axons (covariance of dF/brightness)', 'shared'),
             'big': ('largest transients, P99.9 + P0.1 (counts)', 'tr_big'), 'big_rel': ('largest transients / brightness', None), 'size': ('transient size, P99 + P1 (counts)', 'tr_size'),
             'events': ('transients per min', 'events'), 'sharp': ('fine-detail contrast of the mean image', None), 'motion': ('motion jitter (px SD)', None)}
    for k, (nm, sk) in names.items():
        c = comp[k]; sv = '' if (spont is None or sk is None) else fm(spont[sk])
        add(nm + ' [median of 5-min windows]' if k != 'gain' else nm, fm(c['a']), fm(c['b']), sv, '%.3g' % c['ratio'], fm(c['spread']), 'yes' if c['differs'] else 'no')
    med = lambda s, k: float(np.median(R(s, k)[both]))
    for k, nm in (('photons_per_frame', 'photon-equivalents per ROI per frame'), ('noise_F', 'noise of raw ROI mean F (counts)'), ('noise_F_pred', 'same, predicted from photon noise (counts)'),
                  ('signal_sd', 'activity SD, noise removed (counts)'), ('tr_big', 'largest transients (counts)'), ('frac_Fc_le0', 'fraction of frames with Fc <= 0'),
                  ('dff_noise', 'dF/F noise (V4 recipe)'), ('dff_size', 'dF/F transient size (V4 recipe)'), ('pipe_noise', 'pipeline dF/F noise (noise-normalised units)'),
                  ('pipe_size', 'pipeline dF/F transient size (noise-normalised units)')):
        add(nm + ' [whole session, shared axons]', fm(med(SA, k)), fm(med(SB, k)), '' if spont is None else fm(spont[k]))
    add('activity shared between axons [whole session]', fm(SA['R']['shared']), fm(SB['R']['shared']), '' if spont is None else fm(spont['shared']))
    for k, nm in (('recording', 'SNR factor from the recording (noise / brightness)'), ('signal', 'SNR factor from the signal (activity / brightness)'), ('total', 'SNR factor total')):
        add(nm + ' [%d shared axons]' % len(both), '1', fm(sm[k]), ratio=fm(sm[k]))
        add(nm + ' [without the blob: %d axons]' % len(noblob), '1', fm(sm_nb[k]), ratio=fm(sm_nb[k]))
    add('image match after local alignment: first 5 min vs reference', fm(sim['within_a']), fm(sim['first_b']), ratio='')
    add('image match: last 5 min vs reference', fm(sim['within_a']), fm(sim['last_b']), ratio='')
    add('image match: first vs last 5 min of the same recording', fm(sim['a_first_last']), fm(sim['b_first_last']), ratio='')
    add('image match: whole-session mean images', fm(sim['whole']), fm(sim['whole']), ratio='')
    add('fine-detail contrast, whole-session mean image', fm(sharp_all[0]), fm(sharp_all[1]))
    for k, nm in (('face', 'face motion (median of 5-min windows)'), ('whisk', 'whisking fraction (median of windows)'), ('pupil', 'pupil area (median of windows)')):
        add(nm, fm(np.nanmedian([w['beh'].get(k, np.nan) for w in SA['R']['win']])), fm(np.nanmedian([w['beh'].get(k, np.nan) for w in SB['R']['win']])))
    with open(os.path.join(OUT, 'per_recording.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['measure', la, lb, lb + ' grey spontaneous block only', 'ratio %s/%s' % (lb, la), 'spread between 5-min windows (SD)', 'differs beyond spread']); w.writerows(rows)
    txt = [headline, '', 'shift %s -> %s: %d, %d px (sub-pixel %.2f, %.2f)' % (lb, la, dy, dx, fdy, fdx),
           'axons: %d (both %d, only %s %d, only %s %d); on the bright blob: %s' % (n_ax, len(both), la, sum(q['member'] == 'only A' for q in axons), lb, sum(q['member'] == 'only B' for q in axons),
                                                                                  ', '.join(str(q['n']) for q in axons if q['blob']) or 'none'),
           'raw-frame blocks: %d / %d; per-block gain %.2f +- %.2f / %.2f +- %.2f' % (SA['n_blocks_raw'], SB['n_blocks_raw'], SA['gain_blocks'].mean(), SA['gain_blocks'].std(), SB['gain_blocks'].mean(), SB['gain_blocks'].std()),
           'per-axon SNR factors (shared axons %s): recording %s | signal %s' % (', '.join(str(i + 1) for i in both), ' '.join('%.2f' % split['recording'][i] for i in both),
                                                                                ' '.join('%.2f' % split['signal'][i] for i in both)), ''] + checks + ['']
    txt += [' | '.join(str(v) for v in r) for r in [['measure', la, lb, 'spont', 'ratio', 'spread', 'differs']] + rows]
    open(os.path.join(OUT, 'summary.txt'), 'w').write('\n'.join(txt) + '\n')
    print('\n'.join(txt)); print('\nwritten to', OUT)


if __name__ == '__main__':
    main(*sys.argv[1:3])
