"""Image and signal quality of EVERY recording, for the recordings database  (axon analysis/brightness_qc)

    miniforge3\\envs\\suite2p_venv\\python.exe qc_all.py [session ...] [--force]      no sessions = every RB22-24 folder of DATA_2P
build_recdb.py calls update() and joins the result into sessions.csv, so a normal database rebuild also measures new recordings.
Incremental: a recording is measured again only when its TIFFs, suite2p files, face export or VERSION change.
Cache C:\\Users\\rbondarenko\\2P_cache\\brightness\\qc, table <Recordings_DB>\\_build\\signal_qc.csv.  Z: data are only read.

Traces are suite2p's F.npy / Fneu.npy (accepted ROIs of every plane), so no registered movie has to be re-read.
Detector gain and dark level come from raw TIFF frames.  Blank = could not be measured, never guessed.

Columns (all medians over accepted ROIs unless said otherwise; 'photons' = photon-equivalents = counts / detector gain)
  det_gain            raw counts per photon-equivalent (mean-variance of raw frames); dark_counts = most frequent raw value
  det_gain_512        the same scaled to the pixel dwell time of a 512-pixel line: compares the detector setting between recordings
  frames_summed       raw frames added into one analysed frame (1 normally; 5 for a recording processed as a sum of planes)
  img_counts / img_photons      whole mean image above dark, per raw frame; photons per pixel, scaled to the dwell time of a 512-pixel line
  roi_counts / roi_photons      the same inside the ROIs
  roi_contrast        (ROI - surround) / surround
  roi_photons_frame   photons collected by one ROI in one analysed frame
  noise_pct           frame-to-frame noise of F - 0.5 Fneu, % of ROI brightness
  noise_smooth_pct    the same after 0.25 s smoothing: the noise a transient has to rise out of
  bumps_per_min       peaks rising >= 5 x the smoothed noise (see events_pair.py); bumps_chance = the same for pure noise
  bump_size_pct       median rise of those peaks, % of ROI brightness
  slow_rise_pct       size of the slow (several seconds) fluctuations SHARED between ROIs: sqrt(mean pairwise covariance), % of brightness,
                      median of 5-min windows (independent noise does not add to it, so it does not depend on the number of ROIs)
  roi_corr            median pairwise correlation of the smoothed traces
  motion_px           registration jitter (SD of x/y shift around its 1-min mean)
  face_still_pct      time with the face still, by the rule of state_trends/quiet_cut.py: 1 s smoothed ln(pad motion) below min(1.65, 1.10 x pad contrast)
  face_cut            the cut-off used, grey levels (1.65 and a note where the recording is not in the quiet_check survey)
"""
import os, re, sys, csv, glob, json, math, datetime
import numpy as np
from scipy import ndimage as ndi

HERE = os.path.dirname(os.path.abspath(__file__)); AX = os.path.dirname(HERE)
for _p in (HERE, os.path.join(AX, 'cross_session')):
    if _p not in sys.path: sys.path.insert(0, _p)
import brightness_qc as bq
import events_pair as ev

VERSION = 'qc2'
CACHE = os.path.join(bq.CACHE, 'qc')
XS_DIR = r'C:\Users\rbondarenko\2P_cache\xs'
DB = os.environ.get('RECDB_DIR') or os.path.join(bq.ZROOT, 'Recordings_DB')
BUILD = os.environ.get('RECDB_BUILD') or os.path.join(DB, '_build')
SESSION_RE = re.compile(r'^Animal(RB2[234])_(\d{6})_(\d{4})$')
STATE = os.path.join(AX, 'state_trends')
QUIET_LN = 0.5                      # ln(1.65), the upper limit of the face-still cut-off (state_trends/quiet_cut.py)
COLS = ['det_gain', 'det_gain_512', 'dark_counts', 'frames_summed', 'sample_hz', 'img_counts', 'img_photons', 'n_roi_qc', 'roi_counts', 'roi_photons', 'roi_contrast', 'roi_photons_frame',
        'noise_pct', 'noise_smooth_pct', 'bumps_per_min', 'bumps_chance', 'bump_size_pct', 'slow_rise_pct', 'roi_corr', 'motion_px', 'face_still_pct', 'face_cut', 'qc_note']
_chance = {}


def all_sessions():
    return sorted(n for n in os.listdir(bq.DATA) if SESSION_RE.match(n) and os.path.isdir(os.path.join(bq.DATA, n)))


def planes(s):
    return [p for p in range(12) if all(os.path.isfile(os.path.join(bq.s2p_dir(s, p), f)) for f in ('F.npy', 'Fneu.npy', 'iscell.npy', 'ops.npy', 'stat.npy'))]


def signature(s):
    parts = [VERSION]
    t = bq.tif_files(s); parts.append('%d:%d' % (len(t), sum(os.path.getsize(f) for f in t)))
    for p in planes(s):
        parts += ['%d:%.0f' % (p, os.path.getmtime(os.path.join(bq.s2p_dir(s, p), f))) for f in ('F.npy', 'iscell.npy')]
    x = os.path.join(XS_DIR, s + '_xs.mat')
    if os.path.isfile(x): parts.append('xs:%.0f' % os.path.getmtime(x))
    return '|'.join(parts)


def frame_layout(s):
    """pixels, pages per volume (planes incl. flyback x channels) and volume rate, from the header of the largest TIFF"""
    import tifffile
    files = sorted(bq.tif_files(s), key=os.path.getsize, reverse=True)
    for f in files[:3]:
        try:
            with tifffile.TiffFile(f) as t: fd = t.scanimage_metadata['FrameData']
        except Exception: continue
        ch = fd.get('SI.hChannels.channelSave', 1); nch = len(ch) if isinstance(ch, list) else 1
        vol = fd.get('SI.hStackManager.numFramesPerVolumeWithFlyback', 1) if fd.get('SI.hStackManager.enable', False) else 1
        return dict(nx=int(fd['SI.hRoiManager.pixelsPerLine']), ny=int(fd['SI.hRoiManager.linesPerFrame']), n_channels=nch, n_slices=int(fd.get('SI.hStackManager.numSlices', 1) or 1),
                    stride=max(1, int(vol or 1)) * nch, volume_hz=float(fd.get('SI.hRoiManager.scanVolumeRate' if fd.get('SI.hStackManager.enable', False) else 'SI.hRoiManager.scanFrameRate')))
    raise ValueError('no readable TIFF header')


def raw_sample(s, L, n_frames=100, n_blocks=8, border=16):
    """frames of one plane from TIFFs spread over the session: mean-variance fit (gain), dark level, mean level"""
    import tifffile
    page = L['nx'] * L['ny'] * 2
    files = bq.tif_files(s)
    big = [f for f in files if os.path.getsize(f) >= (n_frames * L['stride'] + 5) * page]
    if not big: big = [max(files, key=os.path.getsize)]
    sel = [big[i] for i in np.unique(np.linspace(0, len(big) - 1, min(n_blocks, len(big))).round().astype(int))]
    MB, MV, V = [], [], []; hist = np.zeros(65536, np.int64); total = 0.0; count = 0
    for f in sel:
        fr = []
        try:
            with tifffile.TiffFile(f) as t:
                for i in range(n_frames):
                    try: fr.append(t.pages[i * L['stride']].asarray())
                    except IndexError: break
        except Exception: continue
        if len(fr) < 20: continue
        a = np.stack(fr)
        hist += np.bincount((a.astype(np.int32) + 32768).ravel(), minlength=65536)
        total += float(a.sum(dtype=np.float64)); count += a.size
        a = a[:, border:-border, border:-border].astype(np.float32); h = len(fr) // 2
        MB.append(a[:h].mean(0).ravel()); b = a[h:]; MV.append(b.mean(0).ravel()); V.append((0.5 * np.mean(np.diff(b, axis=0) ** 2, axis=0)).ravel())
    if not MB: raise ValueError('no raw frames could be read')
    fit = bq.gain_fit(np.stack(MB), np.stack(MV), np.stack(V))
    dark = bq.dark_level(hist)
    return dict(gain=fit['gain'], r2=fit['r2'], dark=dark, level=total / count - dark, blocks=len(MB))


def face_still(s, cut):
    """% of the imaging time with the 1 s smoothed ln(pad motion) below cut (None without a usable face export)"""
    if not os.path.isfile(os.path.join(XS_DIR, s + '_xs.mat')): return None
    import xs_common as xc
    X = xc.load_xs(s)
    tc = np.atleast_1d(np.asarray(X.get('tcam', []), float)); v = np.atleast_1d(np.asarray(X.get('FacePadME', []), float)); tca = np.asarray(X['tca'], float)
    if tc.size < 100 or v.size != tc.size: return None
    ok = np.isfinite(v)
    if ok.mean() < 0.5: return None
    v = np.interp(tc, tc[ok], v[ok]); dt = float(np.median(np.diff(tc)))
    sm = ndi.gaussian_filter1d(np.log(np.maximum(v, 1e-6)), 1.0 / dt)
    inside = (tc >= tca[0]) & (tc <= tca[-1])
    if inside.sum() * dt < 0.5 * (tca[-1] - tca[0]): return None                      # camera covers less than half of the imaging
    return float(100 * np.mean(sm[inside] < cut))


def face_columns(s):
    """the face columns and a note; kept apart from measure() so that a changed cut-off rule does not force the traces to be measured again"""
    blank = {'face_still_pct': '', 'face_cut': ''}
    xs = os.path.join(XS_DIR, s + '_xs.mat')
    if not os.path.isfile(xs): return blank, ''
    cut, note = QUIET_LN, 'face cut 1.65 not checked against the video contrast'
    try:
        if STATE not in sys.path: sys.path.append(STATE)
        import quiet_cut
        cut = quiet_cut.cut_ln(s); note = ('face cut lowered to %.2f (flat video)' % math.exp(cut)) if cut < QUIET_LN - 0.01 else ''
    except (ImportError, KeyError, OSError): pass
    key = '%.0f|%.4f' % (os.path.getmtime(xs), cut); cp = os.path.join(CACHE, s + '_face.json')
    c = json.load(open(cp)) if os.path.isfile(cp) else None
    if not c or c['key'] != key:
        c = {'key': key, 'pct': face_still(s, cut)}
        json.dump(c, open(cp, 'w'))
    if c['pct'] is None: return blank, ''
    return {'face_still_pct': _fmt(c['pct']), 'face_cut': _fmt(math.exp(cut))}, note


def partial_note(s):
    """suite2p can have processed only part of a recording: compare its frames with the 2P time base of the export"""
    xs = os.path.join(XS_DIR, s + '_xs.mat'); pl = planes(s)
    if not os.path.isfile(xs) or not pl: return ''
    import scipy.io
    n = scipy.io.loadmat(xs, variable_names=['tca'])['tca'].size
    nf = np.load(os.path.join(bq.s2p_dir(s, pl[0]), 'F.npy'), mmap_mode='r').shape[1]
    return 'suite2p traces cover only the first %.0f %% of the recording' % (100.0 * nf / n) if n - nf > 0.02 * n else ''


def chance(fs):
    key = round(fs)
    if key not in _chance: _chance[key] = ev.chance_table([fs])
    return ev.chance_at(_chance[key], fs, ev.K)


def measure(s):
    row = dict.fromkeys(COLS, ''); note = []
    if not bq.tif_files(s): row['qc_note'] = 'no TIFFs'; return row
    L = frame_layout(s); R = raw_sample(s, L)
    gain, dark = R['gain'], R['dark']; dwell = L['nx'] / 512.0
    row.update(det_gain=gain, dark_counts=dark, sample_hz=L['volume_hz'], img_counts=R['level'], img_photons=R['level'] / gain * dwell, frames_summed=1)
    if R['r2'] < 0.98: note.append('gain fit poor (R2 %.3f): photon columns approximate' % R['r2'])
    if L['n_channels'] > 1: note.append('%d channels saved' % L['n_channels'])
    hdr = [r for r in bq.header_info(s) if 'laser_pct' in r]
    for key, name in (('laser_pct', 'laser'), ('zoom', 'zoom'), ('pixels_x', 'pixels')):
        vals = list(dict.fromkeys(r[key] for r in hdr))
        if len(vals) > 1: note.append('%s changed within the session: %s' % (name, ' / '.join(str(v) for v in vals)))
    pl = planes(s)
    if not pl:
        note.append('no suite2p traces: image columns only'); row['qc_note'] = '; '.join(note); return row

    # ---- suite2p: images, motion, traces
    data, img, jit, ops_planes = [], [], [], []
    for p in pl:
        ops, stat, ic = bq.load_s2p(s, p); d = bq.s2p_dir(s, p); ops_planes.append(int(ops.get('nplanes', 1) or 1))
        yr = ops.get('yrange', [0, ops['Ly']]); xr = ops.get('xrange', [0, ops['Lx']])
        img.append(float(np.mean(np.asarray(ops['meanImg'], float)[int(yr[0]):int(yr[1]), int(xr[0]):int(xr[1])])))
        xo, yo = np.asarray(ops['xoff'], float), np.asarray(ops['yoff'], float)
        F = np.load(os.path.join(d, 'F.npy'), mmap_mode='r'); Fn = np.load(os.path.join(d, 'Fneu.npy'), mmap_mode='r')
        k = int(round(60 * L['volume_hz'])) | 1
        n = min(F.shape[1], len(xo))
        jit.append(float(np.std(np.hypot(xo[:n] - ndi.uniform_filter1d(xo[:n], k), yo[:n] - ndi.uniform_filter1d(yo[:n], k)))))
        acc = np.flatnonzero(ic)
        if len(ic) != F.shape[0]: note.append('plane %d: iscell and F.npy differ in length' % p); continue
        if len(acc) == len(ic) and len(ic) > 5: note.append('every ROI accepted (uncurated?)')
        for i in acc:
            data.append((p, int(i), np.asarray(F[i], float), np.asarray(Fn[i], float), int(len(stat[i]['ypix']))))
        n_frames = F.shape[1]
        if abs(float(ops.get('fs', L['volume_hz'])) - L['volume_hz']) > 0.1 * L['volume_hz']: note.append('suite2p fs %.3g differs from header %.3g Hz' % (ops.get('fs'), L['volume_hz']))
    row['motion_px'] = float(np.mean(jit))
    # a volume recording that suite2p saw as ONE plane was combined beforehand: summed planes (mean image = n x one raw frame, offset included) or averaged ones
    raw_value = R['level'] + dark
    summed = L['n_slices'] if L['n_slices'] > 1 and max(ops_planes) == 1 and raw_value > 0 and np.mean(img) / raw_value > L['n_slices'] / 2 else 1
    counts_img = float(np.mean(img)) / summed - dark
    if summed > 1: note.append('suite2p frames are sums of the %d planes' % summed)
    if R['level'] > 0 and not 0.7 < counts_img / R['level'] < 1.4: note.append('suite2p mean image / raw frames = %.2f' % (counts_img / R['level']))
    row.update(frames_summed=summed, img_counts=counts_img, img_photons=counts_img / gain * dwell)
    if not data:
        note.append('no accepted ROIs'); row['qc_note'] = '; '.join(note); return row
    if len(pl) > 1: note.append('%d planes pooled' % len(pl))

    fs = L['volume_hz']; step = max(1, int(round(fs)))
    per, slow, sm_ds, lag1 = [], [], [], []
    for p, i, F, Fn, npix in data:
        t = ev.make_trace('r', F, Fn, fs, dark * summed)
        if t['bright'] <= 0 or not np.isfinite(t['noise']) or t['noise'] <= 0: continue
        rec = dict(fs=fs, n=len(F), face=None)
        st = ev.roi_stats(rec, t)
        counts = F.mean() / summed - dark
        per.append(dict(counts=counts, photons=counts / gain * dwell, contrast=(F.mean() - Fn.mean()) / max(Fn.mean() - dark * summed, 1e-3),
                        frame=counts / gain * summed * npix, noise=100 * t['noise'] / t['bright'], noise_s=100 * t['noise'] * ev.noise_gain(fs) / t['bright'],
                        rate=st['rate'], size=st['size_pct']))
        x = 100 * (t['fc'] - bq.running_pct(t['fc'], fs, 150.0, 50)) / t['bright']
        m = len(x) // step
        slow.append(ev.smooth(x, fs, 3.0)[:m * step].reshape(m, step).mean(1))
        q = ev.smooth(x, fs); k = max(1, int(round(0.2 * fs))); sm_ds.append(q[:len(q) // k * k].reshape(-1, k).mean(1).astype(np.float32))
        dd = np.diff(t['fc']); dd = dd - dd.mean(); lag1.append(float(np.dot(dd[1:], dd[:-1]) / np.dot(dd, dd)))
    if not per:
        note.append('no ROI above the dark level'); row['qc_note'] = '; '.join(note); return row
    if len(per) < len(data): note.append('%d ROIs at or below the dark level left out' % (len(data) - len(per)))
    med = lambda k: float(np.nanmedian([q[k] for q in per])) if np.isfinite([q[k] for q in per]).any() else ''
    row.update(n_roi_qc=len(per), roi_counts=med('counts'), roi_photons=med('photons'), roi_contrast=med('contrast'), roi_photons_frame=med('frame'),
               noise_pct=med('noise'), noise_smooth_pct=med('noise_s'), bumps_per_min=med('rate'), bumps_chance=chance(fs), bump_size_pct=med('size'))
    if not -0.56 < np.median(lag1) < -0.40: note.append('frame noise not white (lag-1 %.2f): noise and bump columns approximate' % np.median(lag1))
    if len(per) >= 3:
        n = min(len(v) for v in slow); S = np.array([v[:n] for v in slow]); W = int(round(300 * fs / step)); iu = np.triu_indices(len(slow), 1)
        wins = [S[:, a:a + W] for a in range(0, n - W + 1, W)] or [S]
        row['slow_rise_pct'] = float(np.median([math.sqrt(max(float(np.cov(w)[iu].mean()), 0.0)) for w in wins]))
        n2 = min(len(v) for v in sm_ds); C = np.corrcoef(np.array([v[:n2] for v in sm_ds])); row['roi_corr'] = float(np.nanmedian(C[iu]))
    if n_frames / fs < 600: note.append('short: %.1f min' % (n_frames / fs / 60))
    row['qc_note'] = '; '.join(dict.fromkeys(note))
    return row


def _fmt(v):
    if isinstance(v, (float, np.floating)): return '' if not np.isfinite(v) else '%.4g' % v
    return '' if v is None else str(v)


def update(names=None, build=None, force=False, verbose=True):
    """measure what is new or changed; returns {session: row} for all requested names and rewrites <build>\\signal_qc.csv"""
    names = names or all_sessions(); build = build or BUILD
    os.makedirs(CACHE, exist_ok=True)
    out = {}
    for j, s in enumerate(names):
        cp = os.path.join(CACHE, s + '.json')
        try:
            sig = signature(s)
            old = json.load(open(cp)) if os.path.isfile(cp) else None
            if old and old['sig'] == sig and not force: out[s] = dict(old['row']); continue
            t0 = datetime.datetime.now()
            row = {k: _fmt(v) for k, v in measure(s).items()}
            json.dump({'sig': sig, 'row': row}, open(cp, 'w'), indent=1)
            if verbose:
                print('[%2d/%d] %s  %.0f s  noise %s %%  bump %s %%  slow %s %%  %s' % (j + 1, len(names), s, (datetime.datetime.now() - t0).total_seconds(),
                      row['noise_smooth_pct'] or '-', row['bump_size_pct'] or '-', row['slow_rise_pct'] or '-', row['qc_note']), flush=True)
        except Exception as e:                                                     # one broken recording must not stop the database build
            row = dict.fromkeys(COLS, ''); row['qc_note'] = 'not measured: %s: %s' % (type(e).__name__, e)
            if verbose: print('[%2d/%d] %s  FAILED  %s' % (j + 1, len(names), s, row['qc_note']), flush=True)
        out[s] = row
    for s, row in out.items():                                                     # face columns and derived columns, also for cached rows
        try:
            cols, note = face_columns(s); row.update(cols)
            note = '; '.join(x for x in (partial_note(s), note) if x)
            if note: row['qc_note'] = '; '.join(x for x in (row.get('qc_note', ''), note) if x)
        except Exception as e:
            row.update(face_still_pct='', face_cut=''); print('face columns of %s not measured (%s: %s)' % (s, type(e).__name__, e), flush=True)
        try: row['det_gain_512'] = _fmt(float(row['img_counts']) / float(row['img_photons']))      # = det_gain x 512 / pixels per line
        except (KeyError, ValueError, ZeroDivisionError): row['det_gain_512'] = ''
    if os.path.isdir(build):
        table = os.path.join(build, 'signal_qc.csv')
        keep = {}
        if os.path.isfile(table):
            with open(table, newline='', encoding='utf-8') as f: keep = {r['session']: r for r in csv.DictReader(f)}
        keep.update({s: dict(session=s, **r) for s, r in out.items()})
        with open(table, 'w', newline='', encoding='utf-8') as f:
            w = csv.DictWriter(f, fieldnames=['session'] + COLS, extrasaction='ignore'); w.writeheader()
            for s in sorted(keep): w.writerow(keep[s])
    return out


if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if a != '--force']
    r = update(args or None, force='--force' in sys.argv, build=os.environ.get('QC_BUILD') or None)
    if args:
        for s, row in r.items(): print(s, '  '.join('%s=%s' % (k, row[k]) for k in COLS))
