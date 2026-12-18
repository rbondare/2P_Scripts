"""Is there evidence for a time shift between pupil, whisker pad, running and the axons?  Descriptive check, no shift is applied to anything.  (axon analysis/state_by_field)

    miniforge3\\python.exe -B pupil_timing_check.py            (Z: only read; per-recording results are cached in 2P_cache, delete the pkl to recompute)

Data: every single-plane recording with pool = yes, usable behaviour, >= 10 min and a pupil trace valid in >= 80 % of the frames.
Signals on the IMAGING clock (30 Hz): the behaviours are taken from the nearest camera frame (50 Hz; no averaging), 5-min windows flagged bad are left out, each behaviour has its
running median over +-150 s subtracted (as in the state), the axon traces are the standard fibre traces of within.load (% of local brightness, same 150 s median).
For each pair the cross-correlation c(L) = r(x(t), y(t + L)) for L = -10 .. +10 s (circular, by FFT); positive L = y is later than x.  Peak = L of the largest |c| within +-5 s.
Chance for the peak: 500 circular shifts (>= 60 s) of x, largest |c| inside the same window, 95th percentile.
Pairs
  behaviour:  x = whisker pad -> y = pupil,  x = running -> y = pupil,  x = running -> y = whisker pad   (one curve per recording; 95 % interval of the peak from 200 resamples of 60-s blocks)
  axon:       x = each FIBRE separately -> y = pupil / whisker pad / running   (no fibres are averaged; summary per recording = median over the fibres whose peak is above chance and positive)
Self-test: a trace delayed by exactly 1 s must give a peak at +1 s.
Output  plots/state_by_field/pupil_timing/  pupil_timing.png, pupil_timing_recordings.csv, pupil_timing_fibres.csv, README.md (written by hand afterwards)
"""
import os, sys, pickle, time
import numpy as np
from scipy import fft as sfft
from scipy import ndimage as ndi
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'paper'))
import paper_common as PC                      # puts the analysis folders on the path: keep before the next imports
import sbf
import sets as SS
import within as W
import running as RUN
import fibres as FB
import pauses_look as PL

OUT = os.path.join(sbf.OUT, 'pupil_timing'); os.makedirs(OUT, exist_ok=True)
MAXLAG_S, WIN_S, N_SHIFT, N_BOOT, MIN_MIN, MIN_PUPIL = 10.0, 5.0, 500, 200, 10.0, 0.8
ANALYSED = ('261105_1520', '261106_1317', '261109_1506')          # the three days of the summary figure
PAIRS_BEH = [('whisker', 'pupil'), ('run', 'pupil'), ('run', 'whisker')]
PAIRS_AX = ['pupil', 'whisker', 'run']


def prep(v):
    ok = np.isfinite(v); v = np.where(ok, v - v[ok].mean(), 0.0); return v / (np.sqrt((v ** 2).sum()) + 1e-12)


def xc(x, y):
    """circular cross-correlation of two prepared series: c[k] = sum_t x[t] y[t + k]  (k modulo N)"""
    N = len(x); return sfft.irfft(np.conj(sfft.rfft(x)) * sfft.rfft(y), N)


def peak(c, ks):
    w = c[ks % len(c)]; i = int(np.argmax(np.abs(w))); return i, w


def null_peak(c, ks, rng, edge):
    N = len(c); s = rng.integers(edge, N - edge, N_SHIFT); return np.abs(c[(ks[None, :] + s[:, None]) % N]).max(1)


def selftest():
    rng = np.random.default_rng(0); fs = 30; N = 60 * 60 * fs
    x = ndi.gaussian_filter1d(rng.standard_normal(N), 2 * fs); y = np.roll(x, fs) + 0.3 * ndi.gaussian_filter1d(rng.standard_normal(N), 0.5 * fs)       # y(t) = x(t - 1 s): y is LATER
    ks = np.arange(-int(WIN_S * fs), int(WIN_S * fs) + 1); i, w = peak(xc(prep(x), prep(y)), ks)
    assert abs(ks[i] / fs - 1.0) < 1 / fs + 1e-9, 'sign or size of the lag wrong: %.2f s' % (ks[i] / fs)
    print('self-test: a trace delayed by 1 s gives a peak at %+.2f s (positive = y later than x)' % (ks[i] / fs))


def behaviours(name, t):
    """whisker pad (log motion energy), pupil area, running (share of video frames) on the imaging clock: nearest camera frame, no averaging"""
    B = FB.usable(name); tc = B['tc']; X = sbf.xs_vars(name, ['FacePadME', 'PupilArea', 'PupilBad'])
    face = np.log(np.maximum(np.asarray(X['FacePadME'], float), 1e-6)); pup = np.asarray(X['PupilArea'], float); bad = np.asarray(X['PupilBad'], float)
    pup = np.where((bad > 0) | (pup <= 0), np.nan, pup) if pup.size == tc.size and bad.size == tc.size else np.full(tc.size, np.nan)
    idx = np.clip(np.searchsorted(tc, t), 1, len(tc) - 1); idx = idx - ((t - tc[idx - 1]) < (tc[idx] - t)); near = np.abs(t - tc[idx]) <= 0.1
    out = {}
    for key, v in (('run', B['run'].astype(float)), ('whisker', face), ('pupil', pup)):
        a = v[idx].astype(float); a[~near] = np.nan; out[key] = a
    return out, float(np.mean(np.isfinite(pup)))


def one(name):
    cache = os.path.join(sbf.CACHE, 'pupil_timing_%s.pkl' % name)
    if os.path.isfile(cache): return pickle.load(open(cache, 'rb'))
    t0 = time.time(); R = W.load(name); fs = R['fs']; t = R['t']; n = len(t); rng = np.random.default_rng(int(name[-4:]))
    good = ~R['bad5'][np.minimum((t // 300).astype(int), len(R['bad5']) - 1)]
    beh, pup_valid = behaviours(name, t)
    for k in beh: beh[k] = np.where(good, PL.slow_removed(beh[k], 1.0 / fs), np.nan)
    P = {k: prep(v) for k, v in beh.items()}; F = {k: sfft.rfft(P[k]) for k in P}
    ks = np.arange(-int(MAXLAG_S * fs), int(MAXLAG_S * fs) + 1); win = np.abs(ks) <= int(WIN_S * fs); kw = ks[win]; edge = int(60 * fs)
    res = dict(name=name, minutes=n / fs / 60, pupil_valid=pup_valid, n_fibres=int(R['X'].shape[0]), lags=ks / fs, beh={}, fib={})
    # behaviour pairs: curve, peak, 95 % interval of the peak from resampled 60-s blocks, chance
    blk = int(60 * fs); nb = n // blk
    for a, b in PAIRS_BEH:
        c = xc(P[a], P[b]); i, w = peak(c, kw); null = np.percentile(null_peak(c, kw, rng, edge), 95); pk = []
        for _ in range(N_BOOT):
            sel = rng.integers(0, nb, nb); ix = (sel[:, None] * blk + np.arange(blk)[None, :]).ravel()
            xa, ya = prep(np.where(np.isfinite(beh[a][ix]), beh[a][ix], np.nan)), prep(np.where(np.isfinite(beh[b][ix]), beh[b][ix], np.nan))
            j, _ = peak(xc(xa, ya), kw); pk.append(kw[j] / fs)
        res['beh'][(a, b)] = dict(curve=c[ks % n], peak_lag=kw[i] / fs, peak_r=float(w[i]), r0=float(c[0]), chance=float(null), lo=float(np.percentile(pk, 2.5)), hi=float(np.percentile(pk, 97.5)))
    # axon pairs, every fibre on its own
    X = R['X']
    for b in PAIRS_AX:
        rows = []
        for f in range(X.shape[0]):
            xa = prep(np.where(good, X[f], np.nan)); c = xc(xa, P[b]); i, w = peak(c, kw); null = np.percentile(null_peak(c, kw, rng, edge), 95)
            rows.append((kw[i] / fs, float(w[i]), float(c[0]), float(null)))
        res['fib'][b] = np.array(rows)
    pickle.dump(res, open(cache, 'wb')); print('%s: %.1f min, %d fibres, %.0f s' % (name, res['minutes'], res['n_fibres'], time.time() - t0), flush=True)
    return res


def recordings():
    out = []
    for mouse in ('RB22', 'RB23', 'RB24'):
        for name in RUN.recordings(mouse):
            if RUN.pool(name) != 'yes': continue
            B = FB.usable(name)
            if B is None or B['tc'][-1] / 60 < MIN_MIN: continue
            X = sbf.xs_vars(name, ['PupilArea', 'PupilBad']); pup = np.asarray(X['PupilArea'], float); bad = np.asarray(X['PupilBad'], float)
            if pup.size != B['tc'].size or bad.size != pup.size or np.mean(np.isfinite(pup) & (bad == 0) & (pup > 0)) < MIN_PUPIL: continue
            out.append(name)
    return out


def main():
    selftest(); names = recordings(); print(len(names), 'recordings:', ' '.join(n[6:] for n in names), flush=True)
    res = []
    for n in names:
        try: res.append(one(n))
        except Exception as e: print('FAILED', n, repr(e), flush=True)
    pickle.dump(res, open(os.path.join(sbf.CACHE, 'pupil_timing_all.pkl'), 'wb')); summarize(res)


def fib_summary(a):
    """a = fibres x (lag, r at peak, r at lag 0, chance of the peak): the fibres above chance with a positive peak"""
    s = a[(np.abs(a[:, 1]) > a[:, 3]) & (a[:, 1] > 0)]; return s


def summarize(res):
    import csv
    rows = []
    with open(os.path.join(OUT, 'pupil_timing_recordings.csv'), 'w', newline='') as fh:
        w = csv.writer(fh); w.writerow(['recording', 'animal', 'minutes', 'pupil_valid', 'n_fibres', 'pair', 'peak_lag_s', 'ci_lo', 'ci_hi', 'peak_r', 'r_at_0', 'chance'])
        for r in res:
            for (a, b), d in r['beh'].items(): w.writerow([r['name'][-11:], r['name'][6:10], '%.1f' % r['minutes'], '%.2f' % r['pupil_valid'], r['n_fibres'], '%s -> %s' % (a, b), '%.2f' % d['peak_lag'], '%.2f' % d['lo'], '%.2f' % d['hi'], '%.3f' % d['peak_r'], '%.3f' % d['r0'], '%.3f' % d['chance']])
    with open(os.path.join(OUT, 'pupil_timing_fibres.csv'), 'w', newline='') as fh:
        w = csv.writer(fh); w.writerow(['recording', 'animal', 'fibre', 'pair', 'peak_lag_s', 'peak_r', 'r_at_0', 'chance'])
        for r in res:
            for b, a in r['fib'].items():
                for f, row in enumerate(a): w.writerow([r['name'][-11:], r['name'][6:10], f, 'axon -> %s' % b, '%.2f' % row[0], '%.3f' % row[1], '%.3f' % row[2], '%.3f' % row[3]])
    print('\nBEHAVIOUR PAIRS (lag of y after x, one value per recording)')
    for pair in PAIRS_BEH:
        v = np.array([[r['beh'][pair]['peak_lag'], r['beh'][pair]['lo'], r['beh'][pair]['hi'], r['beh'][pair]['peak_r'], r['beh'][pair]['r0']] for r in res])
        print('  %s -> %s: peak lag median %+.2f s (range %+.2f .. %+.2f), r at peak median %.2f, r at 0 median %.2f, recordings with the 95 %% interval including +1 s: %d of %d, including 0: %d' % (
            pair[0], pair[1], np.median(v[:, 0]), v[:, 0].min(), v[:, 0].max(), np.median(v[:, 3]), np.median(v[:, 4]), int(((v[:, 1] <= 1) & (v[:, 2] >= 1)).sum()), len(v), int(((v[:, 1] <= 0) & (v[:, 2] >= 0)).sum())))
    print('\nAXON PAIRS (every fibre on its own; fibres above chance with a positive peak)')
    for b in PAIRS_AX:
        per = []
        for r in res:
            s = fib_summary(r['fib'][b]); per.append((np.median(s[:, 0]) if len(s) >= 3 else np.nan, len(s), len(r['fib'][b])))
        v = np.array([p[0] for p in per]); ok = np.isfinite(v)
        allf = np.concatenate([fib_summary(r['fib'][b]) for r in res])
        print('  axon -> %s: %d of %d recordings with >= 3 fibres above chance; per-recording median lag: median %+.2f s (range %+.2f .. %+.2f); all %d fibres pooled: median %+.2f s, IQR %+.2f .. %+.2f; r at peak %.2f, r at 0 %.2f (medians)' % (
            b, int(ok.sum()), len(res), np.nanmedian(v), np.nanmin(v), np.nanmax(v), len(allf), np.median(allf[:, 0]), *np.percentile(allf[:, 0], [25, 75]), np.median(allf[:, 1]), np.median(allf[:, 2])))
    draw(res)


def draw(res):
    PC.style(); names = [r['name'][-11:] for r in res]
    fig, axs = plt.subplots(2, 3, figsize=(13.0, 8.6), gridspec_kw=dict(hspace=0.42, wspace=0.32, left=0.07, right=0.985, top=0.9, bottom=0.07))
    for j, pair in enumerate(PAIRS_BEH):
        ax = axs[0, j]; pk = []
        for r in res:
            d = r['beh'][pair]; hot = r['name'][-11:] in ANALYSED; lags = r['lags']; sel = np.abs(lags) <= 8         # frame rates differ slightly: own lag axis
            ax.plot(lags[sel], d['curve'][sel], color='#d95f02' if hot else '#9a9a9a', lw=1.6 if hot else 0.8, zorder=3 if hot else 2); pk.append(d['peak_lag'])
            ax.plot([d['peak_lag']], [d['peak_r']], 'o', color='#d95f02' if hot else '#555555', ms=3.2, zorder=4)
        ax.axvline(0, color=PC.INK2, lw=0.6); ax.axvline(1.0, color='#1b7837', lw=1.0, ls='--'); ax.axhline(0, color=PC.INK2, lw=0.5); ax.set_xlim(-8, 8)
        ax.set_title('%s  ->  %s\npeak at %+.1f s (median of %d recordings; range %+.1f to %+.1f)' % (pair[0], pair[1], np.median(pk), len(pk), min(pk), max(pk)), fontsize=9.2)
        ax.set_xlabel('Lag of %s after %s (s)' % (pair[1], pair[0])); ax.set_ylabel('Correlation (r)' if j == 0 else '')
        for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
    for j, b in enumerate(PAIRS_AX):
        ax = axs[1, j]; ys = np.arange(len(res))[::-1]; med = []
        for y, r in zip(ys, res):
            s = fib_summary(r['fib'][b]); hot = r['name'][-11:] in ANALYSED
            if len(s) >= 3:
                q = np.percentile(s[:, 0], [25, 75]); ax.plot(q, [y, y], color='#d95f02' if hot else '#9a9a9a', lw=1.6); ax.plot([np.median(s[:, 0])], [y], 'o', color='#d95f02' if hot else '#333333', ms=4); med.append(np.median(s[:, 0]))
            ax.text(5.1, y, '%d/%d' % (len(s), len(r['fib'][b])), fontsize=6.5, va='center', ha='right', color=PC.INK2)
        ax.axvline(0, color=PC.INK2, lw=0.6); ax.axvline(1.0, color='#1b7837', lw=1.0, ls='--'); ax.set_xlim(-5.2, 5.2); ax.set_yticks(ys if j == 0 else []); ax.set_ylim(-0.8, len(res) - 0.2)
        if j == 0: ax.set_yticklabels(names, fontsize=7)
        ax.set_title('axon  ->  %s\nper-recording median over fibres: %+.1f s (range %+.1f to %+.1f)' % (b, np.median(med), min(med), max(med)), fontsize=9.2)
        ax.set_xlabel('Lag of %s after the axon (s)' % b)
        for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
    fig.suptitle('Timing between pupil, whisker pad, running and the axons (nothing shifted).  Green dashed = the +1 s advance of the old state;  orange = the three days of the summary figure.\n'
                 'Top: one curve per recording, dot = its peak.   Bottom: one row per recording; dot = median over its fibres above chance, line = middle half of those fibres, number = fibres above chance / all fibres', fontsize=9, y=0.985)
    p = os.path.join(OUT, 'pupil_timing.png'); fig.savefig(p, dpi=170); fig.savefig(p.replace('.png', '.pdf')); plt.close(fig); print(p)


if __name__ == '__main__':
    main()
