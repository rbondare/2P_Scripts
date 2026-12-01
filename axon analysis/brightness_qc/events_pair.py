"""Calcium bumps above noise: the compared pair plus reference recordings  (axon analysis/brightness_qc)

    miniforge3\\envs\\suite2p_venv\\python.exe events_pair.py [session_A session_B [reference_session ...]]
Default: AnimalRB24_261027_1456  AnimalRB24_261027_1534  AnimalRB24_261017_1620 (reference: the user's "looked pretty good").
A and B: the same pixels as compare_pair.py.  Reference recordings: their own accepted ROIs from every imaging plane; face motion comes from camera_sync.py
(camera trigger times in the TIFF headers), stretches without video are left out of every still / moving number.  Image shift is shown where that fails.
Output in axon analysis\\plots\\brightness_qc\\<A>_vs_<B>\\
    viewer.html                  browse all recordings (self-contained, open in a browser): movement classes behind the traces, flash trials
    movement_classes.csv         time, activity and bumps per movement class (movement_states.py)
    flash_trials.csv             every flash / square trial: image steady or moved, response beyond that of moments with the same movement
    5_activity.png               summary page
    6_traces_all_recordings.png  traces side by side, same rule for every recording
    bumps.csv, bumps_per_roi.csv, bumps_per_recording.csv

Definitions
    trace  = F(ROI) - 0.5 F(surround ring), smoothed with a Gaussian (SD 0.25 s)
    noise  = frame-to-frame (photon) noise measured on the trace; it is white, so what is left after smoothing is noise x |kernel|
    bump   = a peak that rises by at least 5 x the noise left after smoothing above its surrounding troughs (peak prominence, 20 s window)
    chance = the same detector on simulated white noise
Face still = 1 s running mean of the pad motion below the recording's cut-off, min(1.65, 1.10 x pad contrast) grey levels
(axon analysis\\state_trends\\quiet_cut.py; until 2026-12-01 this script used 2.0).  The smoothing is deliberately NOT the wider one of the state
pages (Gaussian SD 1 s): that folds short movement bursts into "still" and so miscounts bumps that last a second or two.
Downward excursions are NOT used as the noise estimate: in these axons they are pauses in activity when the face is still.
The viewer repeats the detection in JavaScript; keep the two in step (viewer.html#test prints its counts).
"""
import os, sys, csv, json, math, glob, base64
import numpy as np
from scipy import ndimage as ndi
from scipy.signal import find_peaks, peak_widths
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import brightness_qc as bq
import compare_pair as cp
import camera_sync
import movement_states as ms
import stim_sync
sys.path.append(os.path.join(os.path.dirname(HERE), 'state_trends'))
import quiet_cut

SMOOTH_S, K, WLEN_S = 0.25, 5.0, 20.0
MOVING = 2.7                         # face motion (1 s mean): clearly moving from here; the still limit is the recording's own (rec['face_cut'])
SCALE = 50.0                         # the viewer stores traces as int16, 50 steps per count
EXTRA = ['AnimalRB24_261017_1620']
COLORS = ['#2a78d6', '#eb6834', '#1baf7a', '#eda100']
SIGS = [0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.75, 1.0]
KS = [2 + 0.25 * i for i in range(33)]
STIM_NAMES = {'spontaneous': 'spont', 'moving_bar': 'bar', 'looming': 'loom', 'full_field_flash': 'flash', 'sparse_local_global_flashes': 'sparse'}
INK, INK2, GRID_C = cp.INK, cp.INK2, cp.GRID_C


# ------------------------------------------------------------------------------------------------ detection
def smooth(x, fs, s=SMOOTH_S): return ndi.gaussian_filter1d(np.asarray(x, float), s * fs, mode='reflect', truncate=4.0)


def noise_gain(fs, s=SMOOTH_S):
    """SD of smoothed white noise / SD of the frames"""
    sf = s * fs; r = int(4 * sf + 0.5); g = np.exp(-0.5 * (np.arange(-r, r + 1) / sf) ** 2); g /= g.sum()
    return float(np.sqrt(np.sum(g ** 2)))


def peaks(x, fs, noise, k=K, s=SMOOTH_S):
    """bumps of a trace: peak frames, rise (prominence), width at half rise (s), smoothed trace, noise left after smoothing"""
    sm = smooth(x, fs, s); sn = noise * noise_gain(fs, s)
    pk, pr = find_peaks(sm, prominence=k * sn, wlen=int(round(WLEN_S * fs)) | 1)
    data = (pr['prominences'], pr['left_bases'], pr['right_bases'])
    w = peak_widths(sm, pk, rel_height=0.5, prominence_data=data)[0] / fs if len(pk) else np.zeros(0)
    return pk, pr['prominences'], w, sm, sn


def segments(sm, fs, pk):
    """frame ranges used to colour a bump: from the foot (15 % of the rise) to the half decay"""
    if not len(pk): return []
    prom, lb, rb = _prom(sm, fs, pk)
    left = peak_widths(sm, pk, rel_height=0.85, prominence_data=(prom, lb, rb))[2]
    right = peak_widths(sm, pk, rel_height=0.5, prominence_data=(prom, lb, rb))[3]
    return [(int(a), int(math.ceil(b)) + 1) for a, b in zip(left, right)]


def _prom(sm, fs, pk):
    from scipy.signal import peak_prominences
    return peak_prominences(sm, pk, wlen=int(round(WLEN_S * fs)) | 1)


def chance_table(fs_list, minutes=600):
    """bumps per minute in pure white noise, for every smoothing SD and threshold"""
    out = {}
    for fs in sorted(set(round(f) for f in fs_list)):
        x = np.random.default_rng(0).standard_normal(int(minutes * 60 * fs))
        rows = []
        for s in SIGS:
            sm = smooth(x, fs, s); sn = noise_gain(fs, s)
            _, pr = find_peaks(sm, prominence=KS[0] * sn, wlen=int(round(WLEN_S * fs)) | 1)
            p = pr['prominences'] / sn
            rows.append([float(np.sum(p >= k)) / minutes for k in KS])
        out[str(fs)] = rows
    return out


def chance_at(table, fs, k, s=SMOOTH_S): return float(np.interp(k, KS, table[str(round(fs))][SIGS.index(s)]))


# ------------------------------------------------------------------------------------------------ recordings
def make_trace(name, roi, ring, fs, dark, **extra):
    fc = np.asarray(roi, float) - bq.NEUROPIL * np.asarray(ring, float)
    return _trace(name, fc, fs, float(np.mean(roi)) - dark, **extra)


def _trace(name, fc, fs, bright, **extra):
    low = bq.running_pct(smooth(fc, fs), fs, 150.0, 10)                          # slow low level: only moves the zero line
    x = np.clip(np.round((fc - low) * SCALE), -32767, 32767) / SCALE
    t = dict(name=name, x=x, fc=fc, noise=bq.hf_noise(fc), bright=bright, key=name, accepted=True, main=True, blob=False)
    t.update(extra); return t


def add_mean(rec):
    m = [t for t in rec['traces'] if t['main']]
    mean = _trace('mean of %d' % len(m), np.mean([t['fc'] for t in m], 0), rec['fs'], float(np.mean([t['bright'] for t in m])), key='mean', main=False, is_mean=True)
    rec['traces'].insert(0, mean)


def last_header(session): return [r for r in bq.header_info(session) if 'laser_pct' in r][-1]


def pair_records(na, nb):
    P = cp.setup_pair(na, nb); n_ax = P['n_ax']; recs = []
    for s, sets, key, nm in zip(P['S'], cp.pixel_sets(P), ('ia', 'ib'), (na, nb)):
        M = bq.movie_pass(nm, sets, win_s=cp.WIN_S, label=cp.label(nm))
        T = M['traces'].astype(float); fs = float(M['fs']); n = int(M['n_frames'])
        tr = [make_trace('axon %d' % q['n'], T[i], T[n_ax + i], fs, s['dark'], key=str(q['n']), accepted=q[key] is not None, main=q['member'] == 'both', blob=q['blob'])
              for i, q in enumerate(P['axons'])]
        C = cp.context(nm, n); tca = C['tca']; face = None
        v = C['beh'].get('face')
        if v is not None:
            ok = np.isfinite(v); face = np.interp(tca, C['tcam'][ok], v[ok])
        blocks = [(k, float(np.searchsorted(tca, a)) / fs, float(np.searchsorted(tca, b)) / fs) for k, (a, b) in C['blocks']]
        h = last_header(nm)
        face_cut = None if face is None else float(np.exp(quiet_cut.cut_ln(nm)))
        X = C['X']
        onsets = (np.atleast_1d(np.asarray(X['on_t'], float)), np.array([str(k).strip() for k in np.atleast_1d(X['on_key'])]))
        rec = dict(session=nm, label=cp.label(nm), fs=fs, n=n, traces=tr, face=face, face_cut=face_cut, beh=face, beh_name='face motion', blocks=blocks, group='pair',
                   tca=tca, onsets=onsets, pages_per_volume=1,
                   settings='%.0f %% laser, zoom %.1f, 1 plane, %.0f Hz' % (h['laser_pct'], h['zoom'], fs), laser=h['laser_pct'], zoom=h['zoom'], planes=1)
        add_mean(rec); recs.append(rec)
    return recs


def stim_blocks(session, frames_per_file, fs):
    """block spans from the frames per TIFF: block i = TIFF 2i (each stimulus TIFF is followed by a short one)"""
    files = sorted(glob.glob(os.path.join(bq.ZROOT, 'Stimulus_Axons', session.split('_')[0], session, 'stim_*.mat')))
    if len(frames_per_file) != 2 * len(files) + 1: return []
    edges = np.r_[0, np.cumsum(frames_per_file)]
    out = []
    for i, f in enumerate(files):
        kind = os.path.basename(f).split('__')[-1].rsplit('_', 1)[0]
        out.append((STIM_NAMES.get(kind, kind), float(edges[2 * i + 1]) / fs, float(edges[2 * i + 2]) / fs))
    return out


def dark_of(session):
    import tifffile
    f = max(bq.tif_files(session), key=os.path.getsize)
    with tifffile.TiffFile(f) as t: a = np.stack([t.pages[i].asarray() for i in range(30)])
    return bq.dark_level(np.bincount((a.astype(np.int32) + 32768).ravel(), minlength=65536))


def single_record(session):
    """a reference recording: its own accepted ROIs in every imaging plane, same surround rings and noise definition"""
    planes = [p for p in range(8) if os.path.isfile(os.path.join(bq.s2p_dir(session, p), 'F.npy'))]
    dark = dark_of(session); tr, shift = [], []
    db = np.load(os.path.join(bq.s2p_dir(session, planes[0]), 'db.npy'), allow_pickle=True).item()      # frames per TIFF, same for all planes
    for p in planes:
        ops, stat, ic = bq.load_s2p(session, p)
        shape = (int(ops['Ly']), int(ops['Lx'])); valid = np.zeros(shape, bool)
        (y0, y1), (x0, x1) = ops['yrange'], ops['xrange']; valid[y0 + 2:y1 - 2, x0 + 2:x1 - 2] = True
        acc = np.flatnonzero(ic)
        if not len(acc): continue
        masks = [cp.roi_mask(stat[i], shape) & valid for i in acc]
        union = np.any(masks, axis=0)
        rings = [cp.ring_mask(m, union, valid) for m in masks]
        M = bq.movie_pass(session, [np.flatnonzero(m) for m in masks + rings + [valid]], win_s=cp.WIN_S, label='%s plane %d' % (cp.label(session), p), plane=p)
        T = M['traces'].astype(float); fs = float(M['fs']); n = int(M['n_frames']); k = len(acc)
        tr += [make_trace('plane %d ROI %d' % (p, i), T[j], T[k + j], fs, dark, key='p%d_%d' % (p, i)) for j, i in enumerate(acc)]
        w = int(round(60 * fs)) | 1
        xo, yo = np.asarray(ops['xoff'], float), np.asarray(ops['yoff'], float)
        shift.append(np.hypot(xo - ndi.uniform_filter1d(xo, w), yo - ndi.uniform_filter1d(yo, w)))
    h = last_header(session)
    d = session.split('_')[1]
    face, face_cut, beh, beh_name = None, None, np.mean(shift, 0), 'image shift (px)'
    f, info = camera_sync.face_on_frames(session, n, int(ops.get('nplanes', 1)))
    if f is None:
        print('%s: no face motion (%s), showing the image shift' % (session, info))
    else:
        face, face_cut, beh, beh_name = f, float(np.exp(quiet_cut.cut_ln(session))), f, 'face motion'
        print('%s: face motion on %.1f %% of the 2P frames (%d video frames = camera triggers)' % (session, 100 * info['covered'], info['video_frames']))
    rec = dict(session=session, label='%s-%s %s' % (d[2:4], d[4:6], cp.label(session)), fs=fs, n=n, traces=tr, face=face, face_cut=face_cut, beh=beh, beh_name=beh_name,
               blocks=stim_blocks(session, np.asarray(db['frames_per_file']), fs), group='ref', laser=h['laser_pct'], zoom=h['zoom'], planes=len(planes),
               settings='%.0f %% laser, zoom %.1f, %d planes, %.0f Hz each' % (h['laser_pct'], h['zoom'], len(planes), fs))
    if face is not None:                                    # volume times and stimulus onsets on the ScanImage clock
        ppv = int(ops.get('nplanes', 1))
        rec.update(pages_per_volume=ppv, tca=camera_sync.trigger_times(session)[0][::ppv], onsets=stim_sync.onsets(session))
    add_mean(rec); return rec


# ------------------------------------------------------------------------------------------------ measurements
def video_mask(rec):
    """frames with camera video (None when the recording has no face motion at all)"""
    return None if rec['face'] is None else np.isfinite(rec['face'])


def still_mask(rec):
    """1 s running mean of the face motion below the cut-off; False where there is no video"""
    if rec['face'] is None: return None
    f, ok, w = rec['face'], video_mask(rec), int(round(rec['fs']))
    if ok.all(): return ndi.uniform_filter1d(f, w) < rec['face_cut']
    sm = ndi.uniform_filter1d(np.where(ok, f, 0.0), w) / np.maximum(ndi.uniform_filter1d(ok.astype(float), w), 1e-9)
    return ok & (sm < rec['face_cut'])


def roi_stats(rec, t):
    pk, rise, w, sm, sn = peaks(t['x'], rec['fs'], t['noise'])
    minutes = rec['n'] / rec['fs'] / 60; still = still_mask(rec)
    out = dict(n=len(pk), rate=len(pk) / minutes, size_pct=float(np.median(rise)) / t['bright'] * 100 if len(pk) else np.nan,
               size_noise=float(np.median(rise)) / sn if len(pk) else np.nan, width=float(np.median(w)) if len(pk) else np.nan,
               noise_rel=t['noise'] / t['bright'] * 100, thr_pct=K * sn / t['bright'] * 100, rate_still=np.nan, rate_moving=np.nan)
    if still is not None:
        for nm, m in (('rate_still', still), ('rate_moving', video_mask(rec) & ~still)):
            if m.sum(): out[nm] = float(np.sum(m[pk])) / (m.sum() / rec['fs'] / 60)
    return out


def bump_shape(items):
    """mean bump aligned at the peak, scaled so that the peak is 1 and the foot (one rise below) is 0; items = (smoothed, fs, peaks, rises)"""
    grid = np.arange(-4, 4.001, 0.1); S = []
    for sm, fs, pk, rise in items:
        t = np.arange(len(sm)) / fs
        for p, h in zip(pk, rise):
            if p / fs < 4 or p / fs > t[-1] - 4: continue
            S.append((np.interp(p / fs + grid, t, sm) - sm[p]) / h + 1)
    return grid, (np.mean(S, 0) if S else np.full(grid.shape, np.nan)), len(S)


def activity_vs_face(rec, edges, nboot=1000):
    """mean activity of the main ROIs (% of brightness, slow median removed) in 1 s bins against face motion, relative to face-still seconds"""
    fs = rec['fs']; w = int(round(fs)); nb = rec['n'] // w
    binm = lambda x: x[:nb * w].reshape(nb, w).mean(1)
    P = np.mean([binm(t['fc'] - bq.running_pct(t['fc'], fs, 300, 50)) / t['bright'] * 100 for t in rec['traces'] if t['main']], 0)
    f = binm(rec['face']); minute = np.arange(nb) // 60; groups = [np.flatnonzero(minute == m) for m in np.unique(minute)]
    def stat(idx):
        p, q = P[idx], f[idx]; still = q < rec['face_cut']
        if not still.any(): return np.full(len(edges), np.nan)
        base = p[still].mean()
        c = [p[(q >= a) & (q < b)].mean() - base if ((q >= a) & (q < b)).any() else np.nan for a, b in zip(edges[:-1], edges[1:])]
        mv = q >= MOVING
        return np.array(c + [p[mv].mean() - base if mv.any() else np.nan])
    full = stat(np.arange(nb)); rng = np.random.default_rng(0)
    boot = np.array([stat(np.concatenate([groups[i] for i in rng.integers(0, len(groups), len(groups))])) for _ in range(nboot)])
    lo, hi = np.nanpercentile(boot, [2.5, 97.5], axis=0)
    return dict(curve=full[:-1], lo=lo[:-1], hi=hi[:-1], step=full[-1], step_lo=lo[-1], step_hi=hi[-1], face=f)


def same_moment(rec, classes=((5, 8), (8, 12), (12, 20), (20, np.inf))):
    """for every bump of one ROI: how far the OTHER ROIs rise at the same moment (their own noise units; value at the moment against
    1-2 s before and after), by size class of the bump; and the same at random moments"""
    m = [t for t in rec['traces'] if t['main']]; fs = rec['fs']; L = int(2 * fs); rng = np.random.default_rng(0)
    P = [peaks(t['x'], fs, t['noise']) for t in m]
    Z = np.array([p[3] / p[4] for p in P])
    near = lambda p: Z[:, p] - 0.5 * (Z[:, p - L:p - L // 2].mean(1) + Z[:, p + L // 2:p + L].mean(1))
    vals = [[] for _ in classes]; rand = []
    for i, (pk, rise, _, _, sn) in enumerate(P):
        others = np.arange(len(m)) != i
        for p, h in zip(pk, rise / sn):
            if p < L or p > rec['n'] - L - 1: continue
            for c, (lo, hi) in enumerate(classes):
                if lo <= h < hi: vals[c].append(near(p)[others].mean())
            rand.append(near(int(rng.integers(L, rec['n'] - L - 1)))[others].mean())
    return [float(np.mean(v)) if len(v) >= 10 else np.nan for v in vals], float(np.mean(rand))


def slow_fast(rec, span=300.0):
    """mean trace of the main ROIs, per full window: SD of the slow part (Gaussian SD 3 s) and of the faster part (0.25 s minus 3 s), % of brightness"""
    fs = rec['fs']; t = rec['traces'][0]; still = still_mask(rec)
    x = 100 * (t['fc'] - bq.running_pct(t['fc'], fs, 150.0, 50)) / t['bright']
    slow = smooth(x, fs, 3.0); fast = smooth(x, fs) - slow; W = int(span * fs); seen = video_mask(rec)
    def share(a, b): return np.nan if still is None or not seen[a:b].any() else float(100 * still[a:b][seen[a:b]].mean())
    return [dict(slow=float(np.std(slow[i * W:(i + 1) * W])), fast=float(np.std(fast[i * W:(i + 1) * W])), still=share(i * W, (i + 1) * W))
            for i in range(max(1, rec['n'] // W))]


# ------------------------------------------------------------------------------------------------ figures
def paired_dots(a, recs, stats, key, ylabel, title, chance=None):
    """one dot per ROI; the two recordings of the pair are joined axon by axon"""
    pos = [0, 1] + [2.15 + 0.9 * i for i in range(len(recs) - 2)]
    vals = [np.array([stats[i][t['key']][key] for t in r['traces'] if t['main']], float) for i, r in enumerate(recs)]
    for x, y in zip(vals[0], vals[1]): a.plot(pos[:2], [x, y], color='#b9b8b0', lw=1, zorder=1)
    for p, v, r in zip(pos, vals, recs):
        j = np.zeros(len(v)) if r['group'] == 'pair' else np.linspace(-0.12, 0.12, len(v))
        a.scatter(p + j, v, s=28, color=r['color'], edgecolor='w', lw=1.2, zorder=2)
        a.plot([p - 0.3, p + 0.3], [np.nanmedian(v)] * 2, color=r['color'], lw=3.5, solid_capstyle='butt', zorder=3)
        a.text(p, 1.0, '%.2g' % np.nanmedian(v), transform=a.get_xaxis_transform(), ha='center', va='top', fontsize=8.5, color=INK, fontweight='bold')
    if chance:
        for p, r, c in zip(pos, recs, chance): a.plot([p - 0.4, p + 0.4], [c, c], color=INK, lw=1, ls=(0, (3, 2)))
        a.text(pos[-1] + 0.45, chance[-1], 'pure noise', fontsize=6.5, color=INK2, va='bottom', ha='right')
    a.set_xticks(pos); a.set_xticklabels([r['label'] for r in recs], fontsize=8)
    top = np.nanmax(np.concatenate(vals)); a.set_ylim(0, top * 1.2); a.set_xlim(-0.45, pos[-1] + 0.5)
    a.set_ylabel(ylabel); a.set_title(title, fontsize=9.5); a.yaxis.grid(True, color=GRID_C, lw=0.6); a.set_axisbelow(True)
    return vals


def direction(a, b):
    """words for a paired comparison of B against A; 'a little' = nearly all axons agree but the medians differ by 15 % or less"""
    ok = np.isfinite(a) & np.isfinite(b); a, b = a[ok], b[ok]
    up, n = int(np.sum(b > a)), len(a); r = np.median(b) / np.median(a)
    side, count = ('higher', up) if up >= n - up else ('lower', n - up)
    if count >= n - 1: word = ('a little ' if abs(r - 1) <= 0.15 else '') + side
    else: word = 'about the same' if 0.87 <= r <= 1.15 else ('higher' if r > 1 else 'lower')
    return '%s (%.2f x; %s in %d of %d axons)' % (word, r, side, count, n)


def fig_summary(OUT, recs, stats, table):
    A, B = recs[0], recs[1]; la, lb = A['label'], B['label']
    fig, ax = plt.subplots(2, 4, figsize=(20, 10), layout='constrained')
    W = [r for r in recs if r['face'] is not None]                    # A, B and every reference recording with face motion
    cut = max(r['face_cut'] for r in W)
    edges = [0, 1.2, cut, MOVING, 3.3, 4.0, 6.0]; mid = [0.8, (1.2 + cut) / 2, (cut + MOVING) / 2, 3.0, 3.65, 4.4]
    act = [activity_vs_face(r, edges) for r in W]
    still = [float(np.mean(v['face'][np.isfinite(v['face'])] < r['face_cut'])) for v, r in zip(act, W)]
    a = ax[0, 0]
    for v, r in zip(act, W):
        h, e = np.histogram(v['face'][np.isfinite(v['face'])], bins=np.arange(0, 6.01, 0.25)); a.step(e[:-1], 100 * h / h.sum(), where='post', color=r['color'], lw=2, label=r['label'])
    for c in sorted({r['face_cut'] for r in W}): a.axvline(c, color=INK2, lw=0.8, ls=':')
    a.text(min(r['face_cut'] for r in W) - 0.1, 0.97, 'still', transform=a.get_xaxis_transform(), ha='right', va='top', fontsize=8, color=INK2)
    a.set_xlabel('face motion (1 s mean)'); a.set_ylabel('% of the time with video'); a.legend(frameon=False, fontsize=8, loc='upper center')
    a.set_title('Did the animal move the same amount?\n%s: face still %s' % ('No' if max(still) - min(still) > 0.05 else 'Yes', ', '.join('%.0f %% of %s' % (100 * s, r['label']) for s, r in zip(still, W))), fontsize=9.5)
    a = ax[0, 1]
    for v, r, off in zip(act, W, (-0.05, 0.05, 0.0)):
        a.errorbar(np.array(mid) + off, v['curve'], yerr=[v['curve'] - v['lo'], v['hi'] - v['curve']], color=r['color'], lw=2, marker='o', ms=5, mec='w', capsize=0, label=r['label'])
    a.axhline(0, color=INK2, lw=0.8); a.set_xlabel('face motion'); a.set_ylabel('activity above face-still level (% of brightness)'); a.legend(frameon=False, fontsize=8)
    rs = act[1]['step'] / act[0]['step']; overlap = act[1]['step_hi'] >= act[0]['step_lo'] and act[0]['step_hi'] >= act[1]['step_lo']
    verdict = 'Yes' if overlap and 0.87 <= rs <= 1.15 else ('Nearly' if overlap else 'Not quite')
    more = ''.join('; %s +%.1f %%' % (r['label'], v['step']) for v, r in zip(act[2:], W[2:]))
    a.set_title('Same face motion, same activity?\n10-27: %s, still to moving +%.1f vs +%.1f %%%s' % (verdict, act[0]['step'], act[1]['step'], more), fontsize=9.5)

    a = ax[0, 2]; xs = np.arange(2, 10.01, 0.25); at_k = []
    for r in recs:
        rows = []
        for t in r['traces']:
            if not t['main']: continue
            _, rise, _, _, sn = peaks(t['x'], r['fs'], t['noise'], k=2.0)
            rows.append([np.sum(rise >= k * sn) / (r['n'] / r['fs'] / 60) for k in xs])
        med = np.median(rows, 0); at_k.append(float(np.interp(K, xs, med)))
        a.plot(xs, np.where(med > 0, med, np.nan), color=r['color'], lw=2, label=r['label'])
    for fs, ls in zip(sorted(set(round(r['fs']) for r in recs), reverse=True), ('--', ':')):
        c = np.array(table[str(fs)][SIGS.index(SMOOTH_S)]); a.plot(KS, np.where(c > 0, c, np.nan), color=INK, lw=1.4, ls=ls, label='pure noise, %d Hz' % fs)
    a.axvline(K, color=INK2, lw=0.8, ls=':'); a.set_yscale('log'); a.set_ylim(0.005, 40); a.set_xlim(2, 10)
    a.set_xlabel('size of rise (x noise left after smoothing)'); a.set_ylabel('bumps per ROI per minute at least this large'); a.legend(frameon=False, fontsize=7.5)
    ratio = [v / chance_at(table, r['fs'], K) for v, r in zip(at_k, recs)]
    a.set_title('What is above noise?\nAt 5 x noise: %s times the pure-noise rate' % ' / '.join('%.0f' % v for v in ratio), fontsize=9.5)

    a = ax[0, 3]; xc_ = np.arange(4); rands, seen = [], []
    for r in recs:
        v, rnd = same_moment(r); rands.append(rnd); seen += [q for q in v if np.isfinite(q)]
        a.plot(xc_, v, color=r['color'], lw=2, marker='o', ms=6, mec='w', label=r['label'])
    a.plot(xc_, [np.mean(rands)] * 4, color=INK, lw=1.4, ls='--', label='random moments')
    a.set_xticks(xc_); a.set_xticklabels(['5-8', '8-12', '12-20', '20+']); a.set_ylim(min(-0.3, min(rands) - 0.2))
    a.set_xlabel('size of the bump in one ROI (x its noise)'); a.set_ylabel('rise of the OTHER ROIs at that moment (x their noise)'); a.legend(frameon=False, fontsize=7.5)
    a.set_title('Is a bump just noise in one ROI?\n%s: the others rise %.1f-%.1f x noise with it (random: %.1f)' % ('No' if min(seen) > 1 else 'Not always', min(seen), max(seen), np.mean(rands)), fontsize=9.5)

    v = paired_dots(ax[1, 0], recs, stats, 'rate', 'bumps per minute (dot = ROI)', '', chance=[chance_at(table, r['fs'], K) for r in recs])
    ax[1, 0].set_title('How often is there a bump above noise?\n%s: %s' % (lb, direction(v[0], v[1])), fontsize=9.5)
    v = paired_dots(ax[1, 1], recs, stats, 'size_pct', 'median rise of a bump (% of brightness)', '')
    ax[1, 1].set_title('How big are they?\n%s: %s' % (lb, direction(v[0], v[1])), fontsize=9.5)
    a = ax[1, 2]; meds = []
    for i, r in enumerate(recs):
        w = slow_fast(r); y = [q['slow'] for q in w]; xx = i + np.linspace(-0.3, 0.3, len(y)); meds.append(float(np.median(y)))
        a.scatter(xx, y, s=28, color=r['color'], edgecolor='w', lw=1.2, zorder=3); a.plot([i - 0.36, i + 0.36], [meds[-1]] * 2, color=r['color'], lw=2.5, zorder=2)
        if r['face'] is not None:
            for x, q in zip(xx, w): a.annotate('%.0f' % q['still'], (x, q['slow']), xytext=(0, 6), textcoords='offset points', ha='center', fontsize=6.5, color=INK2)
    a.set_xticks(range(len(recs))); a.set_xticklabels([r['label'] for r in recs], fontsize=8); a.set_ylim(0, 1.15 * a.get_ylim()[1])
    a.set_ylabel('size of slow rises in the mean trace (SD, % of brightness)'); a.yaxis.grid(True, color=GRID_C, lw=0.6); a.set_axisbelow(True)
    a.set_title('Slow rises (several seconds): %s\ndot = 5 min; number = %% face still' % ' / '.join('%.1f %%' % q for q in meds), fontsize=9.5)
    a = ax[1, 3]; pos = [2.4 * i + j for i in range(len(W)) for j in (0, 1)]; meds = []
    cols = [np.array([stats[i][t['key']][k] for t in r['traces'] if t['main']], float) for i, r in enumerate(recs) if r['face'] is not None for k in ('rate_still', 'rate_moving')]
    for j in range(0, len(pos), 2):
        for x, y in zip(cols[j], cols[j + 1]): a.plot(pos[j:j + 2], [x, y], color='#b9b8b0', lw=1, zorder=1)
    for p, c, col in zip(pos, cols, [r['color'] for r in W for _ in (0, 1)]):
        a.scatter(np.full(len(c), p), c, s=28, color=col, edgecolor='w', lw=1.2, zorder=2); a.plot([p - 0.3, p + 0.3], [np.nanmedian(c)] * 2, color=col, lw=3.5, solid_capstyle='butt', zorder=3)
        meds.append(float(np.nanmedian(c)))
    a.set_xticks(pos); a.set_xticklabels(['%s\n%s' % (r['label'].split()[0], s) for r in W for s in ('still', 'moving')], fontsize=7.5); a.set_ylim(0)
    a.set_ylabel('bumps per minute (dot = axon)'); a.yaxis.grid(True, color=GRID_C, lw=0.6); a.set_axisbelow(True)
    mostly = all(meds[j + 1] > 1.5 * meds[j] for j in range(0, len(meds), 2))
    a.set_title('%s\nstill / moving per min: %s' % ('Bumps come mostly while moving' if mostly else 'When do bumps happen?', ', '.join('%.1f / %.1f' % (meds[j], meds[j + 1]) for j in range(0, len(meds), 2))), fontsize=9.5)
    ref = ', '.join('%s (%s, %d ROIs)' % (r['label'], r['settings'], sum(t['main'] for t in r['traces'])) for r in recs[2:])
    fig.suptitle('Bumps above noise: %s vs %s (same pixels, %d shared axons)%s' % (la, lb, sum(t['main'] for t in A['traces']), ', with ' + ref if ref else ''), fontsize=12, fontweight='bold')
    off = ''.join(' %s: camera off for %.0f %% of it, left out of the face panels.' % (r['label'], 100 * (1 - video_mask(r).mean())) for r in W[2:])
    fig.supxlabel('Bump = rise of at least 5 x the noise left after 0.25 s smoothing. Slow rises = mean trace smoothed with 3 s. Bars = medians. Error bars in panel 2: 95 %, whole minutes resampled.\n'
                  'A shared rise can be activity or movement of the brain. The reference recording has other ROIs, another field and frame rate.' + off, fontsize=8, color=INK2)
    fig.savefig(os.path.join(OUT, '5_activity.png'), dpi=130); plt.close(fig)
    return act


def draw_trace(a, rec, t, t0, t1, lw=0.9):
    """one trace in % of brightness: raw frames light, smoothed grey, bumps above noise in the recording colour"""
    fs = rec['fs']; i0, i1 = int(t0 * fs), min(int(t1 * fs), rec['n'])
    pk, _, _, sm, sn = peaks(t['x'], fs, t['noise'])
    tt = np.arange(i0, i1) / fs; f = 100 / t['bright']
    a.plot(tt / 60, t['x'][i0:i1] * f, color='#d4d3cb', lw=0.35, zorder=1)
    a.plot(tt / 60, sm[i0:i1] * f, color='#6f6e66', lw=lw, zorder=2)
    for s0, s1 in segments(sm, fs, pk):
        s0, s1 = max(s0, i0), min(s1, i1)
        if s1 > s0: a.plot(np.arange(s0, s1) / fs / 60, sm[s0:s1] * f, color=rec['color'], lw=lw + 0.8, zorder=3)
    a.set_xlim(t0 / 60, t1 / 60)
    return K * sn * f, float(np.max(sm[i0:i1]) * f), float(np.percentile(t['x'][i0:i1], 1) * f)


def fig_traces(OUT, recs, stats, n_rows=5, span=300.0):
    pick = []
    pair_keys = [t['key'] for t in recs[0]['traces'] if t['main']]
    top = sorted(pair_keys, key=lambda k: -(stats[0][k]['rate'] + stats[1][k]['rate']))[:n_rows]          # the same axons in both 10-27 recordings
    for i, r in enumerate(recs):
        m = [t for t in r['traces'] if t['main']]
        chosen = [next(t for t in m if t['key'] == k) for k in top] if r['group'] == 'pair' else sorted(m, key=lambda t: -stats[i][t['key']]['rate'])[:n_rows]
        pick.append([r['traces'][0]] + chosen)
    nrow = n_rows + 3
    fig = plt.figure(figsize=(7.2 * len(recs), 2.0 * nrow), layout='constrained')
    gs = fig.add_gridspec(nrow, len(recs), height_ratios=[1.2] + [1] * n_rows + [0.55, 1.4])
    axes = [[fig.add_subplot(gs[j, i]) for i in range(len(recs))] for j in range(nrow)]
    for j in range(n_rows + 1):
        info = [draw_trace(axes[j][i], r, pick[i][j], 0, span) for i, r in enumerate(recs)]
        lo = min(v[2] for v in info); hi = max(v[1] for v in info); hi += 0.08 * (hi - lo)
        for i, r in enumerate(recs):
            a = axes[j][i]; a.set_ylim(lo, hi); t = pick[i][j]; thr = info[i][0]
            a.plot([span / 60 * 1.012] * 2, [0, thr], color=INK, lw=2.5, clip_on=False)
            a.text(0.006, 0.97, '%s, %.1f bumps/min' % (t['name'], stats[i][t['key']]['rate']), transform=a.transAxes, fontsize=7.5, va='top', color=INK)
            still = still_mask(r)
            if still is not None:
                a.fill_between(np.arange(int(span * r['fs'])) / r['fs'] / 60, 0, 1, where=still[:int(span * r['fs'])], transform=a.get_xaxis_transform(), color='#e8e7e2', lw=0, zorder=0)
            if i == 0: a.set_ylabel('% of brightness', fontsize=8)
            a.tick_params(labelsize=7)
    for i, r in enumerate(recs):
        a = axes[0][i]
        a.set_title('%s: %s' % (r['label'], r['settings']), color=INK, pad=16)
        for key, x0, x1 in r['blocks']:
            if x0 < span: a.text((x0 + min(x1, span)) / 120, 1.01, key.replace('loom_', 'loom '), transform=a.get_xaxis_transform(), ha='center', va='bottom', fontsize=7, color=INK2)
        a = axes[n_rows + 1][i]; k = int(span * r['fs'])
        a.plot(np.arange(k) / r['fs'] / 60, r['beh'][:k], color=INK2, lw=0.6); a.set_xlim(0, span / 60); a.set_ylabel(r['beh_name'], fontsize=7.5); a.tick_params(labelsize=7); a.set_xlabel('min', fontsize=8)
        if r['face'] is not None: a.set_ylim(0, 12)                   # one face-motion scale for all
        a = axes[n_rows + 2][i]; t = r['traces'][0]; dur = r['n'] / r['fs']
        draw_trace(a, r, t, 0, dur, lw=0.5); a.set_title('whole session, %s (%.0f min)' % (t['name'], dur / 60), fontsize=8.5); a.set_xlabel('min', fontsize=8); a.tick_params(labelsize=7)
        for key, x0, x1 in r['blocks']:
            if key != 'spont': a.axvspan(x0 / 60, x1 / 60, color='#eeede8', lw=0, zorder=0)
    lo = min(a.get_ylim()[0] for a in axes[-1]); hi = max(a.get_ylim()[1] for a in axes[-1])
    longest = max(r['n'] / r['fs'] for r in recs) / 60
    for a in axes[-1]: a.set_ylim(lo, hi); a.set_xlim(0, longest)                  # one time scale for all
    fig.supxlabel('Face-motion rows: same scale (gray levels, spikes above 12 cut off); a gap = camera off (neither still nor moving).', fontsize=8, color=INK2)
    fig.suptitle('Calcium traces side by side: the first 5 minutes (mean, then %d ROIs with most bumps: the same axons in both 10-27 recordings), and the whole session on one time scale\n'
                 'Colour = bump above noise; black bar right of each panel = the size a bump must reach; grey background (top) = face still, (bottom) = stimulus on; one y scale per row' % n_rows,
                 fontsize=11, fontweight='bold')
    fig.savefig(os.path.join(OUT, '6_traces_all_recordings.png'), dpi=110); plt.close(fig)


# ------------------------------------------------------------------------------------------------ viewer and tables
def b64(x, scale): return base64.b64encode(np.clip(np.round(np.asarray(x) * scale), -32767, 32767).astype('<i2').tobytes()).decode('ascii')


def write_viewer(OUT, recs, stats, table):
    data = dict(smooth=SMOOTH_S, k=K, wlen=WLEN_S, sigs=SIGS, ks=KS, chance=table, recs=[])
    pair = [t['key'] for t in recs[0]['traces'] if t['main']]
    top_pair = sorted(pair, key=lambda k: -(stats[0][k]['rate'] + stats[1][k]['rate']))[:4]
    data['default_rows'] = dict(pair=['mean'] + sorted(top_pair, key=int))
    for i, r in enumerate(recs):
        if r['group'] == 'ref':
            data['default_rows']['ref'] = ['mean'] + sorted((t['key'] for t in r['traces'] if t['main']), key=lambda k: -stats[i][k]['rate'])[:4]
        beh_scale = 1000.0
        mv = r.get('mv')
        if mv is not None:
            mv = dict(lim=mv['lim'], r_jaw_whisk=mv['r_jaw_whisk'], trials=mv['trials'], disp=b64(np.clip(mv['disp'], 0, 32), 1000.0),
                      jaw=b64(np.where(np.isfinite(mv['jaw']), np.clip(mv['jaw'], 0, 32), -1), 1000.0))
        data['recs'].append(dict(mv=mv, label=r['label'], session=r['session'], settings=r['settings'], color=r['color'], group=r['group'], fs=r['fs'], n=r['n'], blocks=r['blocks'],
                                 beh=dict(name=r['beh_name'], scale=beh_scale, data=b64(np.where(np.isfinite(r['beh']), np.clip(r['beh'], 0, 32), -1), beh_scale), still_below=r['face_cut']),   # -1 = no video
                                 traces=[dict(key=t['key'], name=t['name'], noise=t['noise'], bright=t['bright'], main=bool(t['main']), accepted=bool(t['accepted']), blob=bool(t['blob']),
                                              data=b64(t['x'], SCALE)) for t in r['traces']]))
    data['scale'] = SCALE
    html = open(os.path.join(HERE, 'viewer_template.html'), encoding='utf-8').read()
    assert html.count('__DATA__') == 1
    p = os.path.join(OUT, 'viewer.html')
    open(p, 'w', encoding='utf-8').write(html.replace('__DATA__', json.dumps(data, separators=(',', ':'))))
    return p


def write_tables(OUT, recs, stats, table):
    with open(os.path.join(OUT, 'bumps.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['recording', 'roi', 'time_s', 'rise_counts', 'rise_pct_of_brightness', 'rise_x_noise', 'width_s', 'face_motion', 'face_still', 'stimulus_block'])
        for r in recs:
            still = still_mask(r)
            for t in r['traces']:
                pk, rise, wd, _, sn = peaks(t['x'], r['fs'], t['noise'])
                for p, h, d in zip(pk, rise, wd):
                    ts = p / r['fs']; blk = next((k for k, a, b in r['blocks'] if a <= ts < b), '')
                    w.writerow([r['label'], t['name'], '%.2f' % ts, '%.3f' % h, '%.2f' % (100 * h / t['bright']), '%.2f' % (h / sn), '%.2f' % d,
                                '' if r['face'] is None or not np.isfinite(r['face'][p]) else '%.2f' % r['face'][p], '' if still is None or not video_mask(r)[p] else int(still[p]), blk])
    keys = ['n', 'rate', 'rate_still', 'rate_moving', 'size_pct', 'size_noise', 'width', 'noise_rel', 'thr_pct']
    with open(os.path.join(OUT, 'bumps_per_roi.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['recording', 'roi', 'in_medians', 'accepted_here', 'blob', 'brightness_counts', 'frame_noise_counts'] + keys + ['pure_noise_rate'])
        for i, r in enumerate(recs):
            for t in r['traces']:
                s = stats[i][t['key']]
                w.writerow([r['label'], t['name'], int(t['main']), int(t['accepted']), int(t['blob']), '%.2f' % t['bright'], '%.3f' % t['noise']] + ['%.4g' % s[k] for k in keys]
                           + ['%.3g' % chance_at(table, r['fs'], K)])
    rows = []
    for i, r in enumerate(recs):
        m = [t for t in r['traces'] if t['main']]; med = lambda k: float(np.nanmedian([stats[i][t['key']][k] for t in m])) if np.isfinite([stats[i][t['key']][k] for t in m]).any() else float('nan')
        rows.append(dict(recording=r['label'], session=r['session'], laser_pct=r['laser'], zoom=r['zoom'], planes=r['planes'], frame_rate=round(r['fs'], 2), minutes=round(r['n'] / r['fs'] / 60, 1),
                         rois=len(m), brightness_counts=round(float(np.median([t['bright'] for t in m])), 1), frame_noise_pct=round(med('noise_rel'), 2), bump_threshold_pct=round(med('thr_pct'), 2),
                         bumps_per_min=round(med('rate'), 3), pure_noise_per_min=round(chance_at(table, r['fs'], K), 3), median_rise_pct=round(med('size_pct'), 2),
                         median_rise_x_noise=round(med('size_noise'), 2), median_width_s=round(med('width'), 2),
                         pairwise_r=round(float(np.median(np.corrcoef([smooth(t['x'], r['fs']) for t in m])[np.triu_indices(len(m), 1)])), 2),
                         slow_rise_sd_pct=round(float(np.median([q['slow'] for q in slow_fast(r)])), 2), fast_sd_pct=round(float(np.median([q['fast'] for q in slow_fast(r)])), 2),
                         face_still_pct='' if r['face'] is None else round(float(100 * still_mask(r)[video_mask(r)].mean()), 1)))
    with open(os.path.join(OUT, 'bumps_per_recording.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    return rows


def write_movement(OUT, recs):
    """movement_classes.csv and flash_trials.csv, at the default limits"""
    summary = []
    with open(os.path.join(OUT, 'movement_classes.csv'), 'w', newline='') as f, open(os.path.join(OUT, 'flash_trials.csv'), 'w', newline='') as g:
        w = csv.writer(f); w.writerow(['recording', 'class', 'minutes', 'share_pct', 'activity_pct_of_brightness', 'bumps_per_roi_per_min', 'image_limit_px'])
        q = csv.writer(g); q.writerow(['recording', 'stimulus', 'time_s', 'group', 'response_pct', 'matched_pct', 'left_over_pct'])
        for r in recs:
            if 'mv' not in r: continue
            still = still_mask(r); cls = ms.classes(r, still); mean = r['traces'][0]
            peaks_ = [peaks(t['x'], r['fs'], t['noise'])[0] for t in r['traces'] if t['main']]
            for k, name in enumerate(ms.CLASS_NAMES):
                m = cls == k; minutes = m.sum() / r['fs'] / 60
                act = 100 * mean['x'][m].mean() / mean['bright'] if k < 3 and minutes > 0.2 else np.nan
                rate = float(np.median([m[p].sum() / minutes for p in peaks_])) if k < 3 and minutes > 0.2 else np.nan
                w.writerow([r['label'], name, '%.2f' % minutes, '%.1f' % (100 * m.mean()), '%.2f' % act, '%.2f' % rate, '%.3f' % r['mv']['lim']])
                summary.append((r['label'], name, minutes, act, rate))
            rows = ms.trial_rows(r, still)
            for t in rows:
                q.writerow([r['label'], t['type'], '%.2f' % t['time_s'], t['group'], '%.2f' % t['response'], '%.2f' % t['matched'], '%.2f' % t['left_over']])
            for typ in ms.TRIAL_TYPES:
                for group in ('image steady', 'image moved'):
                    v = [t['left_over'] for t in rows if t['type'] == typ and t['group'] == group]
                    if v: print('%s %-6s %-12s n=%2d  response beyond movement %+.2f %%, %d above' % (r['label'], typ, group, len(v), np.mean(v), sum(x > 0 for x in v)))
    for row in summary: print('%-12s %-26s %5.1f min  activity %5.1f %%  bumps/min %.1f' % row)


# ------------------------------------------------------------------------------------------------ main
def main(argv):
    na, nb = argv[:2] if len(argv) >= 2 else ('AnimalRB24_261027_1456', 'AnimalRB24_261027_1534')
    extra = argv[2:] if len(argv) > 2 else (EXTRA if len(argv) < 2 else [])
    OUT = cp.out_dir(na, nb)
    recs = pair_records(na, nb) + [single_record(s) for s in extra]
    for r, c in zip(recs, COLORS): r['color'] = c
    for r in recs:
        if r['face'] is not None: r['mv'] = ms.build(r, still_mask(r), *r['onsets'])
    table = chance_table([r['fs'] for r in recs])
    stats = [{t['key']: roi_stats(r, t) for t in r['traces']} for r in recs]
    rows = write_tables(OUT, recs, stats, table)
    write_movement(OUT, recs)
    act = fig_summary(OUT, recs, stats, table)
    fig_traces(OUT, recs, stats)
    p = write_viewer(OUT, recs, stats, table)
    for row in rows: print('  '.join('%s=%s' % kv for kv in row.items()))
    for r, v in zip(recs, act): print('%s: still to moving +%.2f %% [%.2f %.2f]' % (r['label'], v['step'], v['step_lo'], v['step_hi']))
    # counts per trace, to check the JavaScript detector of the viewer against this one
    json.dump({r['label']: {t['key']: stats[i][t['key']]['n'] for t in r['traces']} for i, r in enumerate(recs)}, open(os.path.join(bq.CACHE, 'viewer_expected.json'), 'w'))
    print('written to', OUT, '| viewer %.1f MB' % (os.path.getsize(p) / 1e6))


if __name__ == '__main__':
    main(sys.argv[1:])
