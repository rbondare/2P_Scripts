"""Stage 2: the signal of the shared axons on each day, and drift inside recordings  (axon analysis/same_field_days)

    miniforge3\\envs\\suite2p_venv\\python.exe -B signal_drift.py [set ...]       (needs match.py; brightness.py for the window caches)
SIGNAL per recording and 10-min window, shared ROIs (own suite2p F / Fneu, trace = F - 0.5 Fneu), counts above dark (no gain needed):
  events    bumps >= 4 x the LOCAL frame noise (2-min blocks) found on the even frames, height read from the odd frames (independent photon noise, so pure noise
            scores 0; rank_signal.py method); height = mean over |t| <= 0.25 s minus mean 3..2 s before, counts.
  size      mean event height (counts) = delta F;  SNR = size / (noise x noise gain of the 0.25 s smoothing);  dF/F = size / trace level above dark
  rate      events per axon-minute;  level = trace brightness (counts above dark);  noise = frame noise (counts)
  exponent  b in size ~ level^b over the windows of the recordings of a set (within-recording slope, recording-specific intercepts):
            b = 1 means events shrink in proportion to the brightness, b = 0 means they keep their size in counts; photon noise gives noise ~ level^0.5.
  brightness-corrected SNR = SNR / what the set-wide curve SNR ~ level^c predicts at that recording's level.
  Uncertainty: bootstrap over FIBRES (shared ROIs on one fibre are not independent), the same fibre draw for every recording (paired).
DRIFT per window: field brightness (counts) from the window images, structure similarity to the first window (axon-scale structure of the even frames of window w vs the
  odd frames of window 0, independent noise; 1 = as similar as two halves of window 0), registration jitter (SD of the x/y shift in the window, px).
Output  plots/same_field_days/<set>/  4_signal_vs_brightness.png  5_drift.png  signal_windows.csv  signal_summary.csv  (cache C:\\Users\\rbondarenko\\2P_cache\\same_field_days\\<set>_stage2.pkl)
"""
import os, sys, csv, math, pickle, argparse
import numpy as np
from scipy import ndimage as ndi
import sets as SS
import match as mt
import brightness_qc as bq
import events_pair as ev

K, SMOOTH, PRE, POST = 4.0, 0.25, 3.0, 6.0
WIN_MIN = 10.0
N_BOOT = 400


def local_noise(fc, fs, block_s=120.0):
    k = int(round(block_s * fs)); n = len(fc) // k
    nb = np.array([bq.hf_noise(fc[i * k:(i + 1) * k]) for i in range(max(n, 1))]); c = (np.arange(len(nb)) + 0.5) * block_s
    return lambda t_s: np.interp(t_s, c, nb)


def axon_events(fc, fs):
    """events of one trace: times (s), heights (counts), local noise (counts), plus the baseline in counts at the event"""
    n = len(fc) // 2 * 2; even, odd = fc[0:n:2], fc[1:n:2]; fs2 = fs / 2.0
    mid = 0.5 * (odd + np.r_[odd[:1], odd[:-1]])
    base = bq.running_pct(even, fs2, 30.0, 50); seen, held = even - base, mid - base
    ln = local_noise(fc, fs); nmin = float(ln(np.arange(0, n / fs, 60.0)).min())
    sm = ndi.gaussian_filter1d(seen, SMOOTH * fs2)
    pk, _ = ev.find_peaks(sm, prominence=K * nmin * ev.noise_gain(fs2, SMOOTH), wlen=int(round(20 * fs2)) | 1)
    pre, post = int(round(PRE * fs2)), int(round(POST * fs2)); pk = pk[(pk >= pre) & (pk < len(seen) - post)]
    if not len(pk): return np.zeros(0), np.zeros(0), np.zeros(0), np.zeros(0)
    t_s = pk / fs2; loc = ln(t_s)
    # keep the peaks that rise >= K x the local noise (after smoothing)
    from scipy.signal import peak_prominences
    prom = peak_prominences(sm, pk, wlen=int(round(20 * fs2)) | 1)[0]
    ok = prom >= K * loc * ev.noise_gain(fs2, SMOOTH); pk, t_s, loc = pk[ok], t_s[ok], loc[ok]
    lags = np.arange(-pre, post + 1) / fs2; idx = pk[:, None] + np.arange(-pre, post + 1)[None, :]
    h = held[idx]
    height = h[:, np.abs(lags) <= 0.25 + 1e-9].mean(1) - h[:, lags <= -2 + 1e-9].mean(1)
    return t_s, height, loc, base[pk]


def recording_data(R, name):
    inf = SS.info(name); d = bq.s2p_dir(name); fs = inf['fs']
    F = np.load(os.path.join(d, 'F.npy'), mmap_mode='r'); Fn = np.load(os.path.join(d, 'Fneu.npy'), mmap_mode='r')
    dk = inf['dark'] * inf['summed']; wf = int(round(WIN_MIN * 60 * fs)); nfr = F.shape[1]; nwin = max(1, nfr // wf)
    ax = []
    for a in R['axons']:
        i = a[name]
        if i < 0: ax.append(None); continue
        f, fn = np.asarray(F[i], float), np.asarray(Fn[i], float); fc = f - bq.NEUROPIL * fn
        t_s, h, loc, base = axon_events(fc, fs)
        lvl = np.array([(fc[w * wf:(nfr if w == nwin - 1 else (w + 1) * wf)].mean() - (1 - bq.NEUROPIL) * dk) for w in range(nwin)])
        noi = np.array([bq.hf_noise(fc[w * wf:(nfr if w == nwin - 1 else (w + 1) * wf)]) for w in range(nwin)])
        ax.append(dict(t_min=t_s / 60.0, h=h, loc=loc, level=lvl, noise=noi, fibre=a['fibre']))
    return dict(ax=ax, nwin=nwin, fs=fs, info=inf, minutes=nfr / fs / 60.0)


def summarise(rd, sel, wins):
    """statistics of the axons `sel` (list of indices, repeats allowed) in the windows `wins`"""
    g = ev.noise_gain(rd['fs'], SMOOTH); H, L, N, n_ev, n_ax = [], [], [], 0, 0
    for i in sel:
        a = rd['ax'][i]
        if a is None: continue
        n_ax += 1; L += [a['level'][w] for w in wins]; N += [a['noise'][w] for w in wins]
        m = np.zeros(len(a['t_min']), bool)
        for w in wins: m |= (a['t_min'] >= w * WIN_MIN) & (a['t_min'] < (w + 1) * WIN_MIN + (1e9 if w == rd['nwin'] - 1 else 0))
        H += list(a['h'][m]); n_ev += int(m.sum())
    if n_ax == 0 or not len(H): return dict(size=np.nan, snr=np.nan, dff=np.nan, rate=np.nan, level=np.nan, noise=np.nan, n_events=0)
    lvl, noi, size = float(np.mean(L)), float(np.mean(N)), float(np.mean(H))
    return dict(size=size, snr=size / (noi * g), dff=size / lvl if lvl > 0 else np.nan, rate=n_ev / (n_ax * len(wins) * WIN_MIN), level=lvl, noise=noi, n_events=n_ev)


def exponent(rows):
    """b in log(size) = a_rec + b log(level) over windows of all recordings (recording-specific intercepts); same for noise"""
    out = {}
    for key in ('size', 'noise'):
        X, Y, G = [], [], []
        for r in rows:
            if r[key] > 0 and r['level'] > 0 and r['n_events'] >= 5: X.append(math.log(r['level'])); Y.append(math.log(r[key])); G.append(r['session'])
        X, Y, G = np.array(X), np.array(Y), np.array(G)
        for g in set(G): X[G == g] -= X[G == g].mean(); Y[G == g] -= Y[G == g].mean()
        out[key] = float((X * Y).sum() / (X * X).sum()) if len(X) > 3 and (X * X).sum() > 0 else float('nan')
    return out


def drift(R, recs, name):
    """per window of data.bin: field brightness (counts), structure similarity to window 0, jitter"""
    import brightness as br
    W = br.sample_windows(name); S = recs[name].S; E, O = W['E'], W['O']
    reg = np.zeros(S.shape, bool); reg[S.yr[0] + 20:S.yr[1] - 20, S.xr[0] + 20:S.xr[1] - 20] = True
    def struct(a):
        a = np.where(reg, a, np.median(a[reg])); return (ndi.gaussian_filter(a, (0.8 / S.py, 0.8 / S.px)) - ndi.gaussian_filter(a, (6.0 / S.py, 6.0 / S.px)))[reg]
    ref = struct(O[0]); ceil = np.corrcoef(struct(E[0]), ref)[0, 1]
    sim = np.array([np.corrcoef(struct(E[w]), ref)[0, 1] for w in range(len(E))]) / ceil
    field = np.array([float(E[w][reg].mean() + O[w][reg].mean()) / 2 for w in range(len(E))]) - SS.info(name)['dark']
    ops = np.load(os.path.join(bq.s2p_dir(name), 'ops.npy'), allow_pickle=True).item(); wf = W['wf']
    xo, yo = np.asarray(ops['xoff'], float), np.asarray(ops['yoff'], float)
    jit = np.array([np.hypot(xo[w * wf:(w + 1) * wf] - xo[w * wf:(w + 1) * wf].mean(), yo[w * wf:(w + 1) * wf] - yo[w * wf:(w + 1) * wf].mean()).mean() for w in range(len(E))])
    return dict(field=field, sim=sim, jitter=jit, t_min=(np.arange(len(E)) + 0.5) * 5.0)


def run_set(key):
    R = mt.load_set(key); names = R['names']; recs = {n: mt.Rec(n) for n in names}
    print('== %s' % R['title'], flush=True)
    RD = {n: recording_data(R, n) for n in names}
    fibres = sorted({a['fibre'] for a in R['axons']}); idx_by_f = {f: [i for i, a in enumerate(R['axons']) if a['fibre'] == f] for f in fibres}
    allax = list(range(len(R['axons'])))
    parts = {'all': lambda rd: list(range(rd['nwin'])), 'first 20 min': lambda rd: list(range(min(2, rd['nwin']))), 'last 20 min': lambda rd: list(range(max(rd['nwin'] - 2, 0), rd['nwin']))}
    # windows
    wrows = []
    for n in names:
        rd = RD[n]
        for w in range(rd['nwin']):
            s = summarise(rd, allax, [w]); s.update(session=n, label=SS.label(n), window=w, t_min=(w + 0.5) * WIN_MIN); wrows.append(s)
    # summaries with paired fibre bootstrap
    rng = np.random.default_rng(0); draws = [rng.choice(len(fibres), len(fibres)) for _ in range(N_BOOT)]
    summ = []
    stat_keys = ('size', 'snr', 'dff', 'rate', 'level', 'noise')
    for part, wf in parts.items():
        base = {n: summarise(RD[n], allax, wf(RD[n])) for n in names}
        boots = []
        for dr in draws:
            sel = [i for f in dr for i in idx_by_f[fibres[f]]]
            boots.append({n: summarise(RD[n], sel, wf(RD[n])) for n in names})
        for n in names:
            r = dict(session=n, label=SS.label(n), part=part, **{k: base[n][k] for k in stat_keys}, n_events=base[n]['n_events'])
            for k in stat_keys:
                if n != R['ref'] and base[R['ref']][k] and np.isfinite(base[R['ref']][k]):
                    rat = np.array([b[n][k] / b[R['ref']][k] for b in boots if b[R['ref']][k] and np.isfinite(b[n][k])])
                    r[k + '_ratio'] = base[n][k] / base[R['ref']][k]; r[k + '_lo'], r[k + '_hi'] = (float(np.percentile(rat, 2.5)), float(np.percentile(rat, 97.5))) if len(rat) > 20 else (np.nan, np.nan)
            summ.append(r)
    expo = exponent(wrows)
    # brightness-corrected SNR: set-wide curve log snr ~ c log level
    X = np.array([math.log(r['level']) for r in wrows if r['snr'] > 0 and r['level'] > 0 and r['n_events'] >= 5]); Y = np.array([math.log(r['snr']) for r in wrows if r['snr'] > 0 and r['level'] > 0 and r['n_events'] >= 5])
    c, a0 = np.polyfit(X, Y, 1) if len(X) > 3 else (np.nan, np.nan)
    for r in wrows: r['snr_pred'] = math.exp(a0 + c * math.log(r['level'])) if r['level'] > 0 else np.nan
    for s in summ:
        if s['part'] == 'all': s['snr_corr'] = s['snr'] / math.exp(a0 + c * math.log(s['level'])) if s['level'] > 0 else np.nan
    DR = {n: drift(R, recs, n) for n in names}
    out = dict(key=key, wrows=wrows, summ=summ, expo=expo, snr_curve=(float(c), float(a0)), DR=DR, RD={n: dict(minutes=RD[n]['minutes']) for n in names})
    pickle.dump(out, open(os.path.join(SS.CACHE, key + '_stage2.pkl'), 'wb'))
    od = os.path.join(SS.OUT, key)
    with open(os.path.join(od, 'signal_windows.csv'), 'w', newline='') as f:
        cols = ['label', 'window', 't_min', 'level', 'noise', 'size', 'snr', 'dff', 'rate', 'n_events', 'snr_pred']; w = csv.writer(f); w.writerow(cols)
        for r in wrows: w.writerow([r[c_] if isinstance(r[c_], (str, int)) else '%.4g' % r[c_] for c_ in cols])
    cols = []
    for s in summ:
        for k in s:
            if k not in cols: cols.append(k)
    with open(os.path.join(od, 'signal_summary.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols, restval=''); w.writeheader()
        for s in summ: w.writerow({k: ('%.4g' % v if isinstance(v, (float, np.floating)) else v) for k, v in s.items()})
    print('   size ~ level^%.2f, noise ~ level^%.2f (photon noise 0.5); SNR ~ level^%.2f' % (expo['size'], expo['noise'], c), flush=True)
    for s in summ:
        if s['part'] == 'all': print('   %s all: events %d, size %.2f counts, level %.1f, noise %.2f, SNR %.2f, dF/F %.3f, rate %.2f /axon-min, corrected SNR %.2f' % (s['label'], s['n_events'], s['size'], s['level'], s['noise'], s['snr'], s['dff'], s['rate'], s.get('snr_corr', np.nan)), flush=True)
    return R, out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('sets', nargs='*'); args = ap.parse_args()
    for key in args.sets or list(SS.SETS): run_set(key)


if __name__ == '__main__':
    main()
