"""Brightness / recording-quality measurements of ONE two-photon session (axon analysis/brightness_qc).

Every function works on a single session, so the same measurements can later be run on all recordings; compare_pair.py compares two of them.
  header_info    settings in every TIFF header (laser %, zoom, pixels, pixel size, depth, stage, channel offset, depth-dependent power factor)
  raw_noise      mean-variance (photon transfer) data of raw frames -> detector gain (counts per photon-equivalent) and dark level
  movie_pass     one pass through suite2p data.bin: traces of given pixel sets, mean image of the whole session and of every 5-min window
  trace_metrics  brightness, noise, transient size, SNR, dF/F (V4 'best' recipe) and the pipeline dF/F of one ROI trace
Self-test on simulated data:   python brightness_qc.py --selftest
Run with miniforge3\\envs\\suite2p_venv\\python.exe. Everything on Z: is only read; caches go to C:\\Users\\rbondarenko\\2P_cache\\brightness.
"""
import os, sys, glob, json, math, hashlib, datetime, re
import numpy as np
from scipy.ndimage import percentile_filter, uniform_filter1d

ZROOT = r'Z:\joeschgrp\Group Members\Rima' if os.path.isdir(r'Z:\joeschgrp\Group Members\Rima') else r'Z:\Group Members\Rima'
DATA = os.path.join(ZROOT, 'DATA_2P')
CACHE = r'C:\Users\rbondarenko\2P_cache\brightness'
NEUROPIL = 0.5                      # neuropil factor of the pipeline and of V4
F0_FLOOR = 5.0                      # counts, floor of the dF/F denominator (V4 dff_floor)


def s2p_dir(session, plane=0): return os.path.join(DATA, session, 'suite2p', 'plane%d' % plane)
def tif_files(session): return sorted(glob.glob(os.path.join(DATA, session, '*.tif')))


def load_s2p(session, plane=0):
    p = s2p_dir(session, plane)
    ops = np.load(os.path.join(p, 'ops.npy'), allow_pickle=True).item()
    stat = np.load(os.path.join(p, 'stat.npy'), allow_pickle=True)
    iscell = np.load(os.path.join(p, 'iscell.npy'))[:, 0] > 0
    return ops, stat, iscell


# ------------------------------------------------------------------------------------------------ 1. settings from the TIFF headers
def _first(v):
    return v[0] if isinstance(v, (list, tuple)) and len(v) else v


def header_info(session):
    """list of dicts, one per TIFF (file header + wall-clock time of its first page); cached"""
    import tifffile
    os.makedirs(CACHE, exist_ok=True)
    files = tif_files(session); key = '%d|%d' % (len(files), sum(os.path.getsize(f) for f in files))
    cp = os.path.join(CACHE, session + '_header.json')
    if os.path.isfile(cp):
        c = json.load(open(cp))
        if c.get('key') == key: return c['rows']
    rows = []
    for f in files:
        r = {'file': os.path.basename(f)}
        try:
            with tifffile.TiffFile(f) as t:
                fd = t.scanimage_metadata['FrameData']; desc = t.pages[0].description
        except Exception as e:
            r['error'] = str(e); rows.append(r); continue
        fov = np.array(fd['SI.hRoiManager.imagingFovUm'], float)
        zs, zref = fd.get('SI.hStackManager.zs'), fd.get('SI.hStackManager.zPowerReference')
        adj = str(_first(fd.get('SI.hBeams.pzAdjust'))); lz = _first(fd.get('SI.hBeams.lengthConstants'))
        zfac = 1.0
        if 'Exponential' in adj and isinstance(zs, (int, float)) and isinstance(zref, (int, float)) and lz: zfac = math.exp((zs - zref) / float(lz))
        m = re.search(r'epoch = \[([^\]]*)\]', desc)
        ep = None
        if m:
            q = [float(x) for x in m.group(1).split()]
            ep = (datetime.datetime(int(q[0]), int(q[1]), int(q[2]), int(q[3]), int(q[4])) + datetime.timedelta(seconds=q[5])).isoformat()
        r.update(laser_pct=_first(fd['SI.hBeams.powers']), zoom=fd['SI.hRoiManager.scanZoomFactor'], pixels_x=fd['SI.hRoiManager.pixelsPerLine'], pixels_y=fd['SI.hRoiManager.linesPerFrame'],
                 fov_x_um=round(2 * abs(fov[0][0]), 2), fov_y_um=round(2 * abs(fov[0][1]), 2), frame_rate=round(float(fd['SI.hRoiManager.scanFrameRate']), 2),
                 fastz_um=fd['SI.hFastZ.position'], stage_xyz=str(fd['SI.hMotors.axesPosition']), n_slices=fd.get('SI.hStackManager.numSlices'),
                 channel_offset=_first(fd.get('SI.hScan2D.channelOffsets')), offset_subtracted=_first(fd.get('SI.hScan2D.channelsSubtractOffsets')),
                 log_average=fd.get('SI.hScan2D.logAverageFactor'), depth_power_factor=round(zfac, 4), pmt_gain_logged=str(fd.get('SI.hPmts.gains')), epoch=ep)
        rows.append(r)
    json.dump({'key': key, 'rows': rows}, open(cp, 'w'), indent=1)
    return rows


# ------------------------------------------------------------------------------------------------ 2. detector: mean-variance of raw frames
def raw_noise(session, n_frames=200, max_blocks=20, border=16):
    """blocks of the first n_frames raw frames of TIFFs spread over the session. Per pixel: mbin = mean of the first half (used only to bin, so
    that the bin variable is independent of the variance), mval / v = mean and half mean squared frame difference of the second half"""
    import tifffile
    os.makedirs(CACHE, exist_ok=True)
    cp = os.path.join(CACHE, '%s_noise_%d_%d.npz' % (session, n_frames, max_blocks))
    if os.path.isfile(cp):
        z = np.load(cp); return {k: z[k] for k in z.files}
    files = tif_files(session)
    ops = np.load(os.path.join(s2p_dir(session), 'ops.npy'), allow_pickle=True).item()
    fbytes = int(ops['Ly']) * int(ops['Lx']) * 2
    big = [f for f in files if os.path.getsize(f) >= (n_frames + 5) * fbytes]
    sel = [big[i] for i in np.unique(np.linspace(0, len(big) - 1, min(max_blocks, len(big))).round().astype(int))]
    MB, MV, V, used = [], [], [], []
    hist = np.zeros(65536, np.int64)
    for j, f in enumerate(sel):
        print('  raw frames %s  %d/%d %s' % (session, j + 1, len(sel), os.path.basename(f)), flush=True)
        with tifffile.TiffFile(f) as t:
            fr = []
            for i in range(n_frames):
                try: fr.append(t.pages[i].asarray())
                except IndexError: break
        if len(fr) < n_frames: continue
        a = np.stack(fr)
        hist += np.bincount((a.astype(np.int32) + 32768).ravel(), minlength=65536)
        a = a[:, border:-border, border:-border].astype(np.float32)
        h = n_frames // 2
        MB.append(a[:h].mean(0).ravel()); b = a[h:]; MV.append(b.mean(0).ravel())
        V.append((0.5 * np.mean(np.diff(b, axis=0) ** 2, axis=0)).ravel()); used.append(os.path.basename(f))
    out = dict(mbin=np.stack(MB), mval=np.stack(MV), v=np.stack(V), hist=hist, files=np.array(used))
    np.savez_compressed(cp, **out)
    return out


def gain_fit(mbin, mval, v, nbins=40, min_px=300):
    """var = gain * mean + c over equal-width intensity bins (variance of a bin = mean without the top 1 % pixels: motion at bright edges)"""
    mbin, mval, v = np.ravel(mbin), np.ravel(mval), np.ravel(v)
    lo, hi = np.percentile(mbin, [1, 99.8]); edges = np.linspace(lo, hi, nbins + 1); idx = np.digitize(mbin, edges) - 1
    X, Y, N = [], [], []
    for k in range(nbins):
        s = idx == k
        if s.sum() < min_px: continue
        vv = v[s]; X.append(mval[s].mean()); Y.append(vv[vv <= np.quantile(vv, 0.99)].mean()); N.append(s.sum())
    X, Y, N = np.array(X), np.array(Y), np.array(N)
    g, c = np.polyfit(X, Y, 1, w=np.sqrt(N))
    res = Y - (g * X + c); r2 = 1 - np.sum(N * res ** 2) / np.sum(N * (Y - np.average(Y, weights=N)) ** 2)
    return dict(gain=float(g), intercept=float(c), r2=float(r2), x=X, y=Y, n=N)


def dark_level(hist):
    """most frequent raw pixel value (most pixels of a photon-starved frame see no photon)"""
    return int(np.argmax(hist)) - 32768


# ------------------------------------------------------------------------------------------------ 3. one pass through the registered movie
def movie_pass(session, masks, win_s=300.0, chunk=500, label='', plane=0):
    """masks = list of 1-D flat pixel indices. Returns traces (n_masks x n_frames, mean counts), mean image, mean image of every window
    (the remainder after the last full window is added to the last one). Cached on the masks."""
    os.makedirs(CACHE, exist_ok=True)
    ops = np.load(os.path.join(s2p_dir(session, plane), 'ops.npy'), allow_pickle=True).item()
    Ly, Lx = int(ops['Ly']), int(ops['Lx'])
    fs = float(np.round(frame_rate_of(session) / max(1, int(ops.get('nplanes', 1))), 4))      # per plane (flyback frames count as a plane)
    p = os.path.join(s2p_dir(session, plane), 'data.bin')
    n = os.path.getsize(p) // (Ly * Lx * 2)
    h = hashlib.md5(b''.join(np.asarray(m, np.int64).tobytes() + b'|' for m in masks) + ('%d_%g_%d' % (n, win_s, os.path.getsize(p))).encode()).hexdigest()[:10]
    cp = os.path.join(CACHE, '%s%s_movie_%s.npz' % (session, '_p%d' % plane if plane else '', h))
    if os.path.isfile(cp):
        z = np.load(cp); return {k: z[k] for k in z.files}
    wf = int(round(win_s * fs)); nwin = max(1, n // wf)
    T = np.zeros((len(masks), n), np.float32); S = np.zeros((nwin, Ly * Lx)); cnt = np.zeros(nwin, int)
    t0 = datetime.datetime.now()
    with open(p, 'rb') as f:
        for start in range(0, n, chunk):
            m = min(chunk, n - start)
            a = np.fromfile(f, np.int16, count=m * Ly * Lx).reshape(m, Ly * Lx)
            for k, idx in enumerate(masks): T[k, start:start + m] = a[:, idx].mean(1)
            w = np.minimum(np.arange(start, start + m) // wf, nwin - 1)
            for k in np.unique(w):
                s = w == k; S[k] += a[s].sum(0, dtype=np.float64); cnt[k] += s.sum()
            if (start // chunk) % 10 == 0:
                print('  %s movie %s: frame %d / %d  (%.0f s)' % (label, session, start + m, n, (datetime.datetime.now() - t0).total_seconds()), flush=True)
    out = dict(traces=T, mean=(S.sum(0) / n).reshape(Ly, Lx).astype(np.float32), win_mean=(S / cnt[:, None]).reshape(nwin, Ly, Lx).astype(np.float32),
               win_frames=np.array(wf), n_frames=np.array(n), fs=np.array(fs))
    np.savez(cp, **out)
    return out


def frame_rate_of(session):
    """frame rate of the first readable TIFF header"""
    for r in header_info(session):
        if 'frame_rate' in r: return r['frame_rate']
    raise ValueError('no readable TIFF header: ' + session)


# ------------------------------------------------------------------------------------------------ 4. one ROI trace
def hf_noise(x):
    """noise SD per frame from successive differences (top 1 % of |difference| left out; 0.9616 corrects that for Gaussian noise)"""
    d = np.diff(np.asarray(x, float)); d = d - np.median(d); a = np.abs(d)
    return float(np.sqrt(np.mean(d[a <= np.quantile(a, 0.99)] ** 2) / 2) / 0.9616)


def running_pct(x, fs, win_s, pct, dt=0.2):
    """running percentile over +-win_s, computed on dt bins (as v4_dff / xs_common) and interpolated back to the frames"""
    k = max(1, int(round(dt * fs))); n = len(x) // k
    xb = np.asarray(x[:n * k], float).reshape(n, k).mean(1)
    b = percentile_filter(xb, pct, size=int(2 * win_s * fs / k) + 1, mode='reflect')
    return np.interp(np.arange(len(x)), (np.arange(n) + 0.5) * k - 0.5, b)


def _onsets(b): return int(np.sum(b[1:] & ~b[:-1]) + b[0])


def transients(x, fs, smooth_s=0.5, base_s=30.0):
    """smoothed trace minus running median; transient size = P99 + P1 (upward minus downward excursion: 0 for symmetric noise),
    events per minute = upward minus downward crossings of 3 x the RMS of the negative side"""
    sm = uniform_filter1d(np.asarray(x, float), max(1, int(round(smooth_s * fs))), mode='reflect')
    d = sm - running_pct(sm, fs, base_s, 50)
    up, dn = np.percentile(d, 99), np.percentile(d, 1)
    sig = math.sqrt(np.mean(d[d < 0] ** 2))
    ev = (_onsets(d > 3 * sig) - _onsets(d < -3 * sig)) / (len(d) / fs / 60)
    return dict(up=float(up), down=float(-dn), size=float(up + dn), events=float(ev))


def activity(x, fs, noise, smooth_s=0.5, base_s=30.0):
    """two further measures of signal strength from the same smoothed, baseline-subtracted trace:
    signal_sd = SD of the trace after removing the variance that frame noise alone would give (uses every frame),
    tr_big    = P99.9 + P0.1: the size of the rarest, largest upward excursions (0 for symmetric noise)"""
    w = max(1, int(round(smooth_s * fs)))
    x = np.asarray(x, float)
    d = uniform_filter1d(x - running_pct(x, fs, base_s, 50), w, mode='reflect'); d = d - np.median(d)
    return dict(signal_sd=math.sqrt(max(float(np.var(d)) - noise ** 2 / w, 0.0)), tr_big=float(np.percentile(d, 99.9) + np.percentile(d, 0.1)))


def pipeline_dff(F, Fneu, fs, win_s=15.0):
    """the dF/F saved by the aggregation (estimate_continuous_dff): Fc = F - 0.5 Fneu, B = 8th percentile over +-15 s,
    dFF = (Fc - B) / running median(Fc - B) - 1.  NB the denominator is the typical spread above baseline, not the baseline itself."""
    from scipy.ndimage import median_filter
    Fc = np.asarray(F, float) - NEUROPIL * np.asarray(Fneu, float); size = 2 * int(math.ceil(win_s * fs)) + 1
    d = Fc - percentile_filter(Fc, 8, size=size, mode='reflect')
    return d / median_filter(d, size=size, mode='reflect') - 1


def trace_metrics(F, Fneu, fs, gain, intercept, dark, npix, pipeline=True):
    """F, Fneu in raw counts (mean over pixels); gain / intercept of the raw-pixel mean-variance line, dark = dark level"""
    F = np.asarray(F, float); Fneu = np.asarray(Fneu, float); Fc = F - NEUROPIL * Fneu
    mF, mN = float(F.mean()), float(Fneu.mean())
    F0 = float(np.median(running_pct(Fc, fs, 60.0, 10)))
    tr = transients(Fc, fs)
    noise = hf_noise(Fc)
    act = activity(Fc, fs, noise)
    out = dict(F=mF - dark, Fneu=mN - dark, contrast=(mF - mN) / max(mN - dark, 1e-3), F0=F0, frac_Fc_le0=float(np.mean(Fc <= 0)),
               photons_per_frame=(mF - dark) / gain * npix,
               noise_F=hf_noise(F), noise_F_pred=math.sqrt(max(gain * mF + intercept, 0) / npix), noise=noise,
               tr_up=tr['up'], tr_down=tr['down'], tr_size=tr['size'], events=tr['events'],
               snr=max(tr['size'], 0.1 * noise) / noise,
               dff_noise=noise / max(F0, F0_FLOOR), dff_size=tr['size'] / max(F0, F0_FLOOR),
               signal_sd=act['signal_sd'], tr_big=act['tr_big'], noise_rel=noise / max(mF - dark, 1e-3), signal_rel=act['signal_sd'] / max(mF - dark, 1e-3))
    if pipeline:
        d = pipeline_dff(F, Fneu, fs); t2 = transients(d, fs)
        out.update(pipe_noise=hf_noise(d), pipe_size=t2['size'])
    return out


# ------------------------------------------------------------------------------------------------ self-test on simulated data
def selftest():
    rng = np.random.default_rng(1); ok = True
    def check(name, got, want, tol):
        nonlocal ok
        good = abs(got - want) <= tol; ok &= good
        print('  %-62s got %7.3f  expected %7.3f +- %.3f   %s' % (name, got, want, tol, 'OK' if good else 'FAIL'))
    # gain: Poisson photons x 12 counts + read noise 5 counts
    lam = rng.uniform(0.05, 6, (200, 200))
    a = (rng.poisson(lam, (200, 200, 200)) * 12.0 + rng.normal(0, 5, (200, 200, 200))).astype(np.float32)
    b = a[100:]; g = gain_fit(a[:100].mean(0), b.mean(0), 0.5 * np.mean(np.diff(b, axis=0) ** 2, axis=0))
    check('detector gain (counts per photon)', g['gain'], 12.0, 0.4)
    # traces: ROI of 300 pixels, neuropil constant, sparse transients
    fs = 30.0; n = 36000; npix = 300; gain = 12.0
    def trace(lam_px, amp):
        k = np.exp(-np.arange(90) / 30.0); ev = np.zeros(n); ev[rng.choice(n, 120, replace=False)] = 1
        sig = np.convolve(ev, k)[:n] * amp                                  # counts per pixel
        return rng.poisson((lam_px + sig / gain) * npix, n) * gain / npix
    Fn = np.full(n, 15.0)
    A = trace(3.0, 8.0); B = trace(3.0, 4.0); C = trace(12.0, 8.0)
    ma, mb, mc = [trace_metrics(x, Fn, fs, gain, 0.0, 0, npix, pipeline=False) for x in (A, B, C)]
    check('frame noise vs photon prediction', ma['noise'] / ma['noise_F_pred'], 1.0, 0.05)
    check('half transient size: size ratio', mb['tr_size'] / ma['tr_size'], 0.5, 0.1)
    check('half transient size: noise ratio', mb['noise'] / ma['noise'], 1.0, 0.05)
    check('4x photons: noise ratio', mc['noise'] / ma['noise'], 2.0, 0.1)
    noise_only = rng.poisson(3.0 * npix, n) * gain / npix
    t = transients(noise_only, fs)
    check('pure noise: transient size / noise', t['size'] / hf_noise(noise_only), 0.0, 0.1)
    check('half transient size: signal SD ratio (noise removed)', mb['signal_sd'] / ma['signal_sd'], 0.5, 0.07)
    check('4x photons, same transients: signal SD ratio', mc['signal_sd'] / ma['signal_sd'], 1.0, 0.1)
    a0 = activity(noise_only, fs, hf_noise(noise_only))
    check('pure noise: signal SD / frame noise', a0['signal_sd'] / hf_noise(noise_only), 0.0, 0.08)
    # the pipeline dF/F of pure noise has the same SD whatever the brightness
    for lam_px in (1.0, 20.0):
        d = pipeline_dff(rng.poisson(lam_px * npix, n) * gain / npix, np.zeros(n), fs)
        check('pipeline dF/F of pure noise (%g photons/px): SD' % lam_px, float(np.std(d)), 0.72, 0.08)
    print('self-test', 'PASSED' if ok else 'FAILED')
    return ok


if __name__ == '__main__':
    if '--selftest' in sys.argv: sys.exit(0 if selftest() else 1)
    print(__doc__)
