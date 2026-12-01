"""Rank the recordings by signal quality, with example traces  (axon analysis/brightness_qc)

    miniforge3\\envs\\suite2p_venv\\python.exe rank_signal.py             all recordings with suite2p traces (about 2 min)
    miniforge3\\envs\\suite2p_venv\\python.exe rank_signal.py --all-rois  rank with every accepted ROI (bleb picks still left out)
    miniforge3\\envs\\suite2p_venv\\python.exe rank_signal.py --selftest  made-up data with known bumps
Output in axon analysis\\plots\\signal_quality\\ : ranking_page1.png, ranking_page2.png, ranking.pdf, ranking.csv
Not part of the recordings database.  Reads suite2p F.npy / Fneu.npy and <Recordings_DB>\\_build\\signal_qc.csv; writes nothing on Z:.

Which ROIs count
    suite2p-accepted ROIs, without those lying on a control bleb the user picked (axon analysis\\blebs) and without those that do not rise
    with the others (correlation of the 0.5 s trace with the sum of the others < 0.2: LC axons share much of their signal; bright blobs that
    move in and out of focus do not).  Some of the left-out ROIs may be real axons: --all-rois keeps them, and ranking.csv always has the
    score with every ROI too.

How a ROI is scored (trace = F - 0.5 Fneu)
    A bump found by looking for peaks looks like a bump even in pure noise.  So peaks are found on the EVEN frames only (0.25 s smoothing,
    prominence >= 4 x noise) and their average shape is read from the ODD frames, whose photon noise is independent.
    SNR          height of that average at the peak time minus 3..2 s before it / frame noise left after 0.25 s smoothing
                 (the same time window at every frame rate).  Pure noise gives 0.
    repeatable   that height / the height on the frames used to find the peaks: 1 = all real, 0 = all noise
    decay        time from the peak to half height in the average shape.  Rise time is left out: it grows with noise (see --selftest).
    steeper rise skew of the 0.5 s changes of the smoothed trace, median over the best 10: > 0 = goes up faster than it comes down, as calcium
                 does; 0 = the same both ways (noise, or a bright spot moving in and out of focus).  Noise pulls it towards 0.
How a recording is scored
    SNR (best 10)  the 10 best ROIs chosen on the odd minutes and scored on the even minutes, and the reverse; median over the 10, mean of both
    SNR (median)   median over every accepted ROI, whole recording (also those that do not rise with the others)
Traces: best 60 s (largest summed bumps) of the highest-SNR ranked ROI and of the median-SNR ROI of all accepted ones; noise units, one scale.
The last row is simulated pure noise treated in exactly the same way: what 'best' looks like when there is nothing there.
"""
import os, sys, csv
import numpy as np
from scipy import ndimage as ndi
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import brightness_qc as bq
import events_pair as ev
import qc_all as qc

import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

OUT = os.path.join(os.path.dirname(HERE), 'plots', 'signal_quality')
BLEBS = os.path.join(os.path.dirname(HERE), 'blebs')
ALL_ROIS = '--all-rois' in sys.argv
K, SMOOTH, PRE, POST = 4.0, 0.25, 3.0, 6.0
N_BEST, SPLIT_S, WIN_S, PER_PAGE = 10, 60.0, 60.0, 22
R_MIN, BLEB_PX, YLIM = 0.2, 3.0, (-10, 60)
INK, INK2, GRID, BAR, NOISE_C = ev.INK, ev.INK2, ev.GRID_C, '#2a78d6', '#8a8a86'


# ------------------------------------------------------------------------------------------------ one ROI
def roi_events(fc, fs):
    """bumps found on the even frames, read from the odd frames; both in units of the noise after 0.25 s smoothing"""
    n = len(fc) // 2 * 2
    even, odd = fc[0:n:2], fc[1:n:2]
    mid = 0.5 * (odd + np.r_[odd[:1], odd[:-1]])                  # the two odd frames around every even frame: same time, other noise
    fs2 = fs / 2.0
    base = bq.running_pct(even, fs2, 30.0, 50)
    seen, held = even - base, mid - base
    noise = bq.hf_noise(fc)
    unit = noise * ev.noise_gain(fs, SMOOTH)
    sm = ndi.gaussian_filter1d(seen, SMOOTH * fs2)
    pk, _ = ev.find_peaks(sm, prominence=K * noise * ev.noise_gain(fs2, SMOOTH), wlen=int(round(20 * fs2)) | 1)
    pre, post = int(round(PRE * fs2)), int(round(POST * fs2))
    pk = pk[(pk >= pre) & (pk < len(seen) - post)]
    lags = np.arange(-pre, post + 1)
    idx = pk[:, None] + lags[None, :]
    part = ((pk / fs2) // SPLIT_S).astype(int) % 2                # alternating minutes: one set chooses the ROIs, the other scores them
    return dict(held=(held[idx] / unit).astype(np.float32), seen=(seen[idx] / unit).astype(np.float32), part=part, t=lags / fs2,
                minutes=len(seen) / fs2 / 60, noise=noise)


def height(w, t):
    """average shape -> height at the peak time above the level 3..2 s before (a fixed window, no maximum taken)"""
    if w is None: return np.nan
    return float(w[np.abs(t) <= 0.25 + 1e-9].mean() - w[t <= -2 + 1e-9].mean())


def mean_shape(e, key, part=None):
    sel = slice(None) if part is None else e['part'] == part
    a = e[key][sel]
    return a.mean(0) if len(a) >= 3 else None


def half_decay(w, t):
    """time from the peak to half height (s)"""
    w = ndi.gaussian_filter1d(w, 0.1 / (t[1] - t[0])); w = w - w[t <= -2 + 1e-9].mean()
    near = np.flatnonzero(np.abs(t) <= 0.5); i = near[np.argmax(w[near])]
    below = np.flatnonzero(w[i:] <= 0.5 * w[i])
    if w[i] <= 0 or not len(below): return np.nan
    j = i + below[0]
    return float(t[j - 1] + (t[j] - t[j - 1]) * (w[j - 1] - 0.5 * w[i]) / (w[j - 1] - w[j]) - t[i])


def lopsided(fc, fs):
    """skew of the 0.5 s changes: positive when the steps up are steeper than the steps down (a trace run backwards flips the sign)"""
    sm = ndi.gaussian_filter1d(fc, SMOOTH * fs); L = max(1, int(round(0.5 * fs)))
    d = sm[L:] - sm[:-L]; d = d - d.mean()
    return float(np.mean(d ** 3) / np.mean(d ** 2) ** 1.5)


# ------------------------------------------------------------------------------------------------ one recording
def display_trace(fc, fs):
    """the best WIN_S seconds of a ROI, smoothed, in noise units"""
    noise = bq.hf_noise(fc)
    pk, prom, _, sm, sn = ev.peaks(fc, fs, noise)
    L = min(int(round(WIN_S * fs)), len(fc))
    weight = np.zeros(len(fc)); np.add.at(weight, pk, prom / sn)
    c = np.r_[0.0, np.cumsum(weight)]
    tot = c[L:] - c[:-L]
    best = np.flatnonzero(tot >= tot.max() - 1e-9)
    a, b = int(best[0]), int(best[-1])                            # centre the bumps inside the window
    start = (a + b) // 2
    if tot[start] < tot.max() - 1e-9: start = a
    y = sm[start:start + L] / sn
    return np.arange(L) / fs, y - np.percentile(y, 10), start / fs / 60


def score(rois, fs):
    """rois: list of traces F - 0.5 Fneu"""
    E = [roi_events(x, fs) for x in rois]
    t = E[0]['t']
    per = np.array([height(mean_shape(e, 'held'), t) for e in E])
    per = np.where(np.isfinite(per), per, 0.0)                    # (almost) no peak found: nothing there
    by = [np.nan_to_num(np.array([height(mean_shape(e, 'held', p), t) for e in E])) for p in (0, 1)]
    n = min(N_BEST, len(E))
    cross, pooled_h, pooled_s = [], [], []
    for choose, test in ((0, 1), (1, 0)):
        top = np.argsort(-by[choose])[:n]
        cross.append(float(np.median(by[test][top])))
        pooled_h += [E[i]['held'][E[i]['part'] == test] for i in top]
        pooled_s += [E[i]['seen'][E[i]['part'] == test] for i in top]
    H, S = np.vstack(pooled_h), np.vstack(pooled_s)
    wh = H.mean(0)
    seen = height(S.mean(0), t)
    ib = int(np.argmax(per))
    im = int(np.argsort(per)[len(per) // 2])
    return dict(snr_best=float(np.mean(cross)), snr_halves=cross, snr_all=float(np.median(per)),
                repeatable=height(wh, t) / seen if seen > 0 else np.nan, decay=half_decay(wh, t),
                rate=sum(len(e['part']) for e in E) / sum(e['minutes'] for e in E),
                steeper=float(np.median([lopsided(rois[i], fs) for i in np.argsort(-per)[:n]])),
                shape=wh, t=t, tr_best=display_trace(rois[ib], fs), tr_typ=display_trace(rois[im], fs), i_best=ib, i_typ=im)


def load_rois(s, dark):
    out, ids = [], []
    for p in qc.planes(s):
        ops, stat, ic = bq.load_s2p(s, p); d = bq.s2p_dir(s, p)
        F = np.load(os.path.join(d, 'F.npy'), mmap_mode='r'); Fn = np.load(os.path.join(d, 'Fneu.npy'), mmap_mode='r')
        if len(ic) != F.shape[0]: continue
        for i in np.flatnonzero(ic):
            f = np.asarray(F[i], float)
            if f.mean() - dark <= 0 or bq.hf_noise(f) <= 0: continue
            out.append(f - bq.NEUROPIL * np.asarray(Fn[i], float)); ids.append((p, int(i)))
    return out, ids


def shared_r(rois, fs):
    """correlation of every ROI (0.5 s means, 1 min running mean removed) with the sum of the others"""
    n = min(len(x) for x in rois); k = max(1, int(round(0.5 * fs)))
    X = np.array([ndi.uniform_filter1d(x[:n], k)[::k] for x in rois])
    X = X - ndi.uniform_filter1d(X, int(60 * fs / k) | 1, axis=1)
    Z = (X - X.mean(1, keepdims=True)) / X.std(1, keepdims=True); S = Z.sum(0)
    return np.array([np.corrcoef(Z[i], S - Z[i])[0, 1] for i in range(len(Z))])


def on_bleb(s, ids):
    """which ROIs lie on a bright spot the user marked as a control bleb (row / col of the picks count from 1)"""
    hit = np.zeros(len(ids), bool)
    f = os.path.join(BLEBS, s + '_blebs.csv')
    if not os.path.isfile(f): return hit
    with open(f, newline='') as fh: picks = [(int(r['row']) - 1, int(r['col']) - 1) for r in csv.DictReader(fh) if r['selected'].strip() == '1']
    stat = {}
    for j, (p, i) in enumerate(ids):
        if p not in stat: stat[p] = bq.load_s2p(s, p)[1]
        ys, xs = np.asarray(stat[p][i]['ypix']), np.asarray(stat[p][i]['xpix'])
        hit[j] = any(np.min(np.hypot(ys - y, xs - x)) <= BLEB_PX for y, x in picks)
    return hit


# ------------------------------------------------------------------------------------------------ made-up data
def made_up(amp, fs=30.0, minutes=20, n_roi=40, rate=6.0, tau_r=0.15, tau_d=0.8, seed=0, symmetric=False):
    """white noise (SD 1 per frame) plus bumps with peak height amp (in frame-noise SDs); symmetric = same shape forwards and backwards"""
    rng = np.random.default_rng(seed)
    n = int(minutes * 60 * fs); tk = np.arange(0, 8, 1 / fs)
    k = np.exp(-0.5 * ((tk - 2.0) / 0.4) ** 2) if symmetric else (1 - np.exp(-tk / tau_r)) * np.exp(-tk / tau_d)
    k /= k.max()
    out = []
    for _ in range(n_roi):
        s = np.zeros(n); np.add.at(s, rng.integers(0, n, rng.poisson(rate * minutes)), 1.0)
        out.append(100 + np.convolve(s, k)[:n] * amp + rng.standard_normal(n))
    return out


def selftest():
    print('made-up data, 30 Hz, 20 min, 40 ROIs; bump = rise tau 0.15 s, decay tau 0.8 s (true half decay 0.69 s, true 10-90 % rise 0.15 s)')
    res = []
    for amp in (0.0, 0.5, 1.0, 2.0, 4.0):
        r = score(made_up(amp), 30.0)
        w = ndi.gaussian_filter1d(r['shape'], 1.5); w = w - w[r['t'] <= -2].mean(); y = w / w.max(); i = int(np.argmax(w))
        low = np.flatnonzero(y[:i] <= 0.1); high = np.flatnonzero(y[:i] <= 0.9)
        rise = r['t'][high[-1]] - r['t'][low[-1]] if len(low) and amp > 0 else np.nan
        res.append(r)
        print('  peak %.1f frame-noise SDs: SNR best 10 %5.2f  all %5.2f  repeatable %5.2f  half decay %4.2f s  "rise" %4.2f s  steeper rise %+.2f' % (
            amp, r['snr_best'], r['snr_all'], r['repeatable'], r['decay'] if amp > 0 else np.nan, rise, r['steeper']))
    v = [r['snr_best'] for r in res]
    back = score([x[::-1] for x in made_up(2.0)], 30.0)['steeper']
    sym = score(made_up(2.0, symmetric=True), 30.0)['steeper']
    print('  the same bumps played backwards: steeper rise %+.2f;  equally large symmetric bumps: %+.2f' % (back, sym))
    assert abs(res[0]['steeper']) < 0.05 and res[3]['steeper'] > 0.3 and back < -0.3, 'steeper rise: 0 for noise, positive for calcium-like bumps, negative backwards'
    assert abs(sym) < 0.1, 'symmetric bumps must give about 0'
    assert abs(v[0]) < 0.3 and abs(res[0]['snr_all']) < 0.3, 'pure noise must score about 0'
    assert np.all(np.diff(v) > 0), 'the score must grow with the bump height'
    assert all(0.45 < r['decay'] < 0.9 for r in res[2:]), 'decay must stay near the true value whatever the noise'
    print('self-test passed')


# ------------------------------------------------------------------------------------------------ figure
def pages(rows, noise_row, ylim):
    figs = []
    n_pages = int(np.ceil(len(rows) / PER_PAGE))
    for pg in range(n_pages):
        part = rows[pg * PER_PAGE:(pg + 1) * PER_PAGE] + [noise_row]
        W, H = 18.0, 17.0
        fig = plt.figure(figsize=(W, H))
        top, bottom = H - 1.55, 1.3
        rh = (top - bottom) / (PER_PAGE + 1.4)

        def text(x, y, s, **kw):
            kw.setdefault('fontsize', 9); kw.setdefault('color', INK); kw.setdefault('va', 'center')
            fig.text(x / W, y / H, s, **kw)

        names = lambda rr: ', '.join('%s (%.1f)' % (r['label'], r['snr_best']) for r in rr)
        text(0.3, H - 0.35, 'Which recordings have the best signal?  Ranks %d-%d of %d' % (pg * PER_PAGE + 1, min((pg + 1) * PER_PAGE, len(rows)), len(rows)), fontsize=15, weight='bold')
        text(0.3, H - 0.68, 'Best: %s.   Weakest: %s.   Pure noise: %.1f.' % (names(rows[:3]), names(rows[::-1][:3]), noise_row['snr_best']), fontsize=10.5, color=INK2)
        hy = H - 1.22
        for x, s, ha in ((0.55, '#', 'right'), (0.7, 'recording', 'left'), (2.45, 'SNR, 10 best ROIs (bar)\nSNR, median of all ROIs (tick)', 'left'),
                         (4.85, 'repeat-\nable', 'right'), (5.35, 'decay\n(s)', 'right'), (6.0, 'steeper\nrise', 'right'), (6.8, 'ROIs ranked\n/ accepted', 'right'),
                         (7.37, 'face\nstill %', 'right')):
            text(x, hy, s, ha=ha, color=INK2, fontsize=8.5)
        x1, w1, x2 = 7.65, 4.6, 12.7
        text(x1, hy, 'best ROI: its best 60 s', color=INK2, fontsize=8.5)
        text(x2, hy, 'typical (median) ROI of all accepted: its best 60 s', color=INK2, fontsize=8.5)
        vmax = max(r['snr_best'] for r in rows) * 1.05
        bx, bw = 2.45, 1.35
        for j, r in enumerate(part):
            is_noise = r is noise_row
            yc = top - (j + 0.5 + (0.4 if is_noise else 0)) * rh
            if is_noise:
                fig.add_artist(plt.Line2D([0.3 / W, (W - 0.3) / W], [(yc + 0.62 * rh) / H] * 2, color=INK2, lw=0.8, transform=fig.transFigure))
            elif j % 2:
                fig.add_artist(plt.Rectangle((0.25 / W, (yc - rh / 2) / H), (W - 0.5) / W, rh / H, color='#f4f4f2', transform=fig.transFigure, zorder=-1))
            col = NOISE_C if is_noise else INK
            text(0.55, yc, '' if is_noise else '%d' % r['rank'], ha='right', color=INK2)
            text(0.7, yc, r['label'] + r['mark'], color=col)
            v = max(r['snr_best'], 0.0)
            fig.add_artist(plt.Rectangle((bx / W, (yc - 0.16 * rh) / H), bw * v / vmax / W, 0.32 * rh / H, color=NOISE_C if is_noise else BAR, transform=fig.transFigure))
            xa = bx + bw * max(r['snr_all'], 0.0) / vmax
            fig.add_artist(plt.Line2D([xa / W] * 2, [(yc - 0.3 * rh) / H, (yc + 0.3 * rh) / H], color=INK, lw=1.4, transform=fig.transFigure))
            text(bx + bw * v / vmax + 0.07, yc, '%.1f' % r['snr_best'], color=col, fontsize=9)
            text(4.85, yc, '-' if not np.isfinite(r['repeatable']) or is_noise else '%.2f' % r['repeatable'], ha='right', color=col)
            text(5.35, yc, '-' if not np.isfinite(r['decay']) or is_noise else '%.2f' % r['decay'], ha='right', color=col)
            text(6.0, yc, '%+.2f' % (r['steeper'] + 0.0 if abs(r['steeper']) >= 0.005 else 0.0), ha='right', color=col)
            text(6.8, yc, '' if is_noise else '%d / %d' % (r['n_roi'], r['n_acc']), ha='right', color=INK2)
            text(7.37, yc, '' if is_noise else ('-' if r['face_still'] == '' else '%.0f' % float(r['face_still'])), ha='right', color=INK2)
            for x0, key in ((x1, 'tr_best'), (x2, 'tr_typ')):
                ax = fig.add_axes([x0 / W, (yc - rh * 0.48) / H, w1 / W, rh * 0.96 / H]); ax.axis('off'); ax.patch.set_alpha(0)
                t, y, _ = r[key]
                ax.plot(t, np.clip(y, *ylim), color=NOISE_C if is_noise else INK, lw=0.55)
                ax.set_xlim(0, WIN_S); ax.set_ylim(*ylim)
                if y.max() > ylim[1]: ax.text(1.004, 0.97, 'to %d' % y.max(), transform=ax.transAxes, fontsize=7, color=INK2, va='top')
        # scale bar
        yc = bottom - 0.12
        xs, ys = x2 + w1 - w1 * 10 / WIN_S, yc - 0.02
        fig.add_artist(plt.Line2D([xs / W, (x2 + w1) / W], [ys / H] * 2, color=INK, lw=1.6, transform=fig.transFigure))
        unit_h = rh * 0.96 / (ylim[1] - ylim[0])
        bar_units = 30
        fig.add_artist(plt.Line2D([(x2 + w1 + 0.08) / W] * 2, [ys / H, (ys + bar_units * unit_h) / H], color=INK, lw=1.6, transform=fig.transFigure))
        text(xs - 0.1, ys, '10 s;  upright bar = %d noise units' % bar_units, ha='right', fontsize=8.5, color=INK2)
        text(0.3, 0.89, 'steeper rise: above 0 = the trace goes up faster than it comes down, as calcium does; 0 = the same both ways (noise, or bright spots moving in and out of focus).   '
                        'Noise pulls it towards 0.', fontsize=8.5, color=INK2)
        text(0.3, 0.7, 'SNR = height of a typical bump / noise left after 0.25 s smoothing; bumps are found on every other frame and measured on the frames in between, so noise scores 0.   '
                        'repeatable: 1 = the bumps are all real, 0 = all noise.', fontsize=8.5, color=INK2)
        text(0.3, 0.51, 'The 10 best ROIs are chosen on every other minute and scored on the minutes in between; recordings with more ROIs have more to choose from.   '
                        'Traces are cut off above %d units (the peak is written beside them).  face still %%: time the animal\'s face did not move.' % ylim[1], fontsize=8.5, color=INK2)
        text(0.3, 0.32, ('ROIs ranked: every accepted ROI.  ' if ALL_ROIS else
                         'ROIs ranked (bar and best trace): accepted ROIs that rise with the others (correlation at least %.1f).  The tick and the typical trace use every accepted ROI.  ' % R_MIN)
             + 'ROIs on a bleb you picked are left out of both.', fontsize=8.5, color=INK2)
        text(0.3, 0.13, '* 5 Hz or 10 Hz recording (decay is coarse)    † frame noise not white: score less certain    ‡ suite2p processed only part of the recording    '
                        '§ shorter than 10 min', fontsize=8.5, color=INK2)
        figs.append(fig)
    return figs


# ------------------------------------------------------------------------------------------------ run
def main():
    os.makedirs(OUT, exist_ok=True)
    Q = {r['session']: r for r in csv.DictReader(open(os.path.join(qc.BUILD, 'signal_qc.csv'), encoding='utf-8'))}
    rows, left_out = [], []
    for s in qc.all_sessions():
        q = Q.get(s, {})
        if not qc.planes(s) or not q.get('n_roi_qc'):
            left_out.append(s[6:]); continue
        fs = float(q['sample_hz']); dark = float(q['dark_counts']) * float(q['frames_summed'])
        rois, ids = load_rois(s, dark)
        n_acc = len(rois)
        bleb = on_bleb(s, ids)
        rois = [x for x, h in zip(rois, bleb) if not h]; ids = [x for x, h in zip(ids, bleb) if not h]
        use = np.flatnonzero(shared_r(rois, fs) >= R_MIN)
        if len(use) < 3: use = np.arange(len(rois))
        every = score(rois, fs)
        part = every if ALL_ROIS or len(use) == len(rois) else score([rois[j] for j in use], fs)
        ids_used = ids if part is every else [ids[j] for j in use]
        note = q.get('qc_note', '')
        mark = ('*' if fs < 20 else '') + ('†' if 'not white' in note else '') + ('‡' if 'cover only' in note else '') + ('§' if min(len(x) for x in rois) / fs < 600 else '')
        r = dict(part, session=s, label=s[6:], mark=mark, n_roi=len(ids_used), n_acc=n_acc, n_bleb=int(bleb.sum()), fs=fs, face_still=q.get('face_still_pct', ''),
                 noise_pct=q.get('noise_smooth_pct', ''), best_roi=ids_used[part['i_best']], snr_every=every['snr_best'],
                 snr_all=every['snr_all'], tr_typ=every['tr_typ'], typ_roi=ids[every['i_typ']])         # 'typical' = of every accepted ROI
        rows.append(r)
        print('%-18s %3d of %3d ROIs (%d on a bleb)  SNR best10 %5.2f (every ROI %5.2f)  median %5.2f  repeatable %4.2f  decay %4.2f s %s' % (
            r['label'], r['n_roi'], n_acc, r['n_bleb'], r['snr_best'], r['snr_every'], r['snr_all'], r['repeatable'], r['decay'], mark), flush=True)
    rows.sort(key=lambda r: -r['snr_best'])
    for i, r in enumerate(rows): r['rank'] = i + 1

    nz = score(made_up(0.0, n_roi=int(np.median([r['n_roi'] for r in rows])), seed=1), 30.0)
    nz.update(label='pure noise (simulated)', mark='', n_roi=0, n_acc=0, face_still='')

    figs = pages(rows, nz, YLIM)
    with PdfPages(os.path.join(OUT, 'ranking.pdf')) as pdf:
        for i, fig in enumerate(figs):
            fig.savefig(os.path.join(OUT, 'ranking_page%d.png' % (i + 1)), dpi=130); pdf.savefig(fig); plt.close(fig)

    with open(os.path.join(OUT, 'ranking.csv'), 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['rank', 'session', 'snr_best10', 'snr_median_roi', 'snr_best10_every_roi', 'repeatable', 'half_decay_s', 'steeper_rise', 'bumps_per_roi_min', 'n_roi_used', 'n_roi_accepted',
                    'n_roi_on_picked_bleb', 'sample_hz', 'face_still_pct', 'noise_smooth_pct', 'snr_best10_tested_even_min', 'snr_best10_tested_odd_min',
                    'best_roi_plane', 'best_roi_s2p', 'best_window_start_min', 'typical_roi_plane', 'typical_roi_s2p', 'marks'])
        for r in rows:
            w.writerow([r['rank'], r['session'], '%.2f' % r['snr_best'], '%.2f' % r['snr_all'], '%.2f' % r['snr_every'], '%.2f' % r['repeatable'], '%.2f' % r['decay'], '%.2f' % r['steeper'], '%.2f' % r['rate'],
                        r['n_roi'], r['n_acc'], r['n_bleb'], '%g' % r['fs'], r['face_still'], r['noise_pct'], '%.2f' % r['snr_halves'][1], '%.2f' % r['snr_halves'][0],
                        r['best_roi'][0], r['best_roi'][1], '%.1f' % r['tr_best'][2], r['typ_roi'][0], r['typ_roi'][1], r['mark']])

    a = np.array([r['snr_halves'] for r in rows]); b = np.array([r['snr_best'] for r in rows]); c = np.array([r['snr_all'] for r in rows])
    still = np.array([float(r['face_still']) if r['face_still'] != '' else np.nan for r in rows]); ok = np.isfinite(still)
    n_roi = np.array([r['n_roi'] for r in rows])
    print('rank correlation, ROIs used vs every accepted ROI: %.3f' % spearmanr(b, [r['snr_every'] for r in rows])[0])
    print('pure noise: SNR best10 %.2f  all %.2f' % (nz['snr_best'], nz['snr_all']))
    print('rank correlation, scored on one set of minutes vs the other: %.2f' % spearmanr(a[:, 0], a[:, 1])[0])
    print('rank correlation, best-10 score vs median of all: %.2f' % spearmanr(b, c)[0])
    print('rank correlation, best-10 score vs face still %%: %.2f (n=%d);  vs number of ROIs: %.2f' % (spearmanr(b[ok], still[ok])[0], ok.sum(), spearmanr(b, n_roi)[0]))
    print('left out (no suite2p traces):', ', '.join(left_out))
    print('saved to', OUT)


if __name__ == '__main__':
    if '--selftest' in sys.argv: selftest()
    else: main()
