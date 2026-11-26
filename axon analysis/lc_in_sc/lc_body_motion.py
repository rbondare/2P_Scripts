"""Movement anywhere in the camera view (outside the eye) from the 480 x 264 body video, for the saccade analysis.
usage: python lc_body_motion.py [session ...] [--force]      -> C:\\Users\\rbondarenko\\2P_cache\\body_motion\\<session>.npz
Run with miniforge3\\envs\\dlc-tf\\python.exe (needs cv2).

Per video frame: the frame is area-averaged to 120 x 66 (suppresses codec noise), motion = |frame - previous frame|, and a box around the eye is set to zero (otherwise the saccade
itself would count as body movement).  Saved:
  region  [samples x regions] mean motion in regions anchored on the eye position (ear, back, chest / forelimb, snout, head top, ball surface, whole frame), on the camera samples
          of the xs export (50 Hz), with the 12-frame keyframe pattern of the codec removed
  svd     [grid bins x 30] motion-energy SVD (Facemap style): the frame-wise motion images averaged on the 5 Hz grid of the 2P analysis, first 30 components
The video row of xs sample 0 is taken from the eye csv (stored eye trace = contiguous stretch of it)."""
import sys, os, glob, csv, time, traceback
import numpy as np, scipy.io as sio, cv2

OUT = r'C:\Users\rbondarenko\2P_cache\body_motion'
XS_DIRS = [r'C:\Users\rbondarenko\2P_cache\xs_rb24', r'C:\Users\rbondarenko\2P_cache\xs_lick', r'C:\Users\rbondarenko\2P_cache\xs']      # same order as rb24_common.load_xs_cropped
Z = r'Z:\Group Members\Rima'
ROOTS = [r'C:\Users\rbondarenko\DLC\work\{s}', Z + r'\Camera\{a}\{s}', Z + r'\Camera\{s}', Z + r'\preCamera\{a}\{s}', Z + r'\preCamera\{s}']
DT = 0.2
W, H, SC = 120, 66, 4                      # analysis size and factor from the 480 x 264 body video
# regions relative to the eye centre, in body-video pixels: (dx0, dx1, dy0, dy1); 'ball' is the bottom strip of the frame
REGIONS = {'ear': (55, 145, -45, 50), 'back': (145, 320, -30, 130), 'chest': (-20, 145, 60, 135), 'snout': (-110, -30, -10, 60), 'headtop': (-60, 55, -65, -28)}
BALL_Y = 245
NAMES = list(REGIONS) + ['ball', 'all']
EYE_HALF = (28, 24)                        # half width / height of the masked eye box, body-video pixels
N_SVD = 30


def find(name):
    a = name.split('_')[0]
    for r in ROOTS:
        d = r.format(s=name, a=a)
        v = sorted(glob.glob(os.path.join(d, 'body_results', name + '_body_[0-9]*[0-9].mp4')))
        if v: return d, v
    raise FileNotFoundError('no body video for ' + name)


def eye_info(d, name, xs_az):
    """eye centre in body-video pixels and the video row of xs sample 0"""
    path = os.path.join(d, 'eye_results', name + '_eye.csv')
    with open(path, newline='') as f:
        r = csv.reader(f); g = dict(zip(next(r), next(r))); col = next(r).index('pupil_az')
        az = np.array([float(row[col]) for row in r])
    scale = 480.0 / float(g['original_width']); ex, ey = float(g['original_eye_center_x']) * scale, float(g['original_eye_center_y']) * scale
    probe = xs_az[:500]
    for o in range(max(len(az) - len(xs_az) + 1, 0)):
        if np.allclose(az[o:o + 500], probe, atol=1e-3, equal_nan=True) and np.allclose(az[o:o + len(xs_az)], xs_az, atol=1e-3, equal_nan=True): return ex, ey, o, True
    return ex, ey, 1, False


def masks(ex, ey):
    yy, xx = np.mgrid[0:H, 0:W]; x = (xx + 0.5) * SC; y = (yy + 0.5) * SC
    eye = (np.abs(x - ex) <= EYE_HALF[0]) & (np.abs(y - ey) <= EYE_HALF[1])
    M = []
    for dx0, dx1, dy0, dy1 in REGIONS.values(): M.append((x >= ex + dx0) & (x < ex + dx1) & (y >= ey + dy0) & (y < ey + dy1) & (y < BALL_Y) & ~eye)
    M.append(y >= BALL_Y); M.append(~eye)
    return eye, M


def top_components(X, k, seed=0):
    """scores of the first k principal components of X [samples x features] (randomised SVD)"""
    X = X - X.mean(0)
    rng = np.random.default_rng(seed)
    Y = X @ rng.standard_normal((X.shape[1], k + 15)).astype(np.float32)
    for _ in range(4):
        Q, _ = np.linalg.qr(Y); Y = X @ (X.T @ Q)
    Q, _ = np.linalg.qr(Y)
    U, s, Vt = np.linalg.svd(Q.T @ X, full_matrices=False)
    return (Q @ U[:, :k]) * s[:k], s[:k] ** 2 / float((X ** 2).sum())


def run(name, force=False):
    outf = os.path.join(OUT, name + '.npz')
    if os.path.exists(outf) and not force: return name + ' cached'
    t0 = time.time(); cv2.setNumThreads(1)
    xsf = next(p for p in (os.path.join(d, name + '_xs.mat') for d in XS_DIRS) if os.path.exists(p))
    X = sio.loadmat(xsf, squeeze_me=True, variable_names=['tcam', 'tca', 'PupilAzElRaw', 'FacePadME'])
    tcam = np.asarray(X['tcam'], float); tca = np.asarray(X['tca'], float); n = len(tcam)
    nb = int(np.floor((tca[-1] - tca[0]) / DT)); bins = np.floor((tcam - tca[0]) / DT).astype(int)
    d, videos = find(name)
    ex, ey, off, exact = eye_info(d, name, np.asarray(X['PupilAzElRaw'], float)[0])
    eye, M = masks(ex, ey); idx = [np.flatnonzero(m.ravel()) for m in M]; eyei = np.flatnonzero(eye.ravel())
    region = np.full((n, len(M)), np.nan, np.float32)
    acc = np.zeros((nb, W * H), np.float32); cnt = np.zeros(nb)
    prev, row = None, 0
    for path in videos:
        cap = cv2.VideoCapture(path)
        while True:
            ok, f = cap.read()
            if not ok: break
            small = cv2.resize(cv2.cvtColor(f, cv2.COLOR_BGR2GRAY), (W, H), interpolation=cv2.INTER_AREA).astype(np.float32)
            i = row - off
            if prev is not None and 0 <= i < n:
                dm = cv2.absdiff(small, prev).ravel(); dm[eyei] = 0
                region[i] = [dm[j].mean() if len(j) else np.nan for j in idx]
                b = bins[i]
                if 0 <= b < nb: acc[b] += dm; cnt[b] += 1
            prev = small; row += 1
        cap.release()
    # remove the 12-frame keyframe pattern of the codec from the 50 Hz series
    phase = (np.arange(n) + off) % 12
    for c in range(region.shape[1]):
        v = region[:, c]; med = np.array([np.nanmedian(v[phase == p]) for p in range(12)])
        region[:, c] = v - (med - np.median(med))[phase]
    have = cnt > 0
    img = acc[have] / cnt[have, None].astype(np.float32)
    sc, ev = top_components(img.astype(np.float32), N_SVD)
    svd = np.full((nb, N_SVD), np.nan, np.float32); svd[have] = sc
    # alignment check: snout / all-frame motion against the face motion of the xs export (same camera), best lag in frames
    check = {}
    fm = np.asarray(X.get('FacePadME', []), float)
    if fm.shape == (n,):
        lags = np.arange(-25, 26); a = region[:, NAMES.index('snout')].astype(float)
        a = np.nan_to_num(a - np.nanmean(a)); b = np.nan_to_num(fm - np.nanmean(fm))
        r = [float(np.corrcoef(a[25 + l:n - 25 + l], b[25:n - 25])[0, 1]) for l in lags]
        check = dict(lag=int(lags[int(np.nanargmax(r))]), r=float(np.nanmax(r)))
    os.makedirs(OUT, exist_ok=True)
    np.savez_compressed(outf, region=region, names=np.array(NAMES), svd=svd, svd_explained=ev, off=off, off_exact=exact, eye_xy=np.array([ex, ey]), frames_video=row, check_lag=check.get('lag', 999), check_r=check.get('r', np.nan))
    return '%s  video frames %d, samples %d, row of sample 0: %d (%s) | snout vs xs face motion: r %.2f at lag %s frames | %.0f %% of motion variance in %d components | %.0f s' % (
        name, row, n, off, 'from eye csv' if exact else 'ASSUMED', check.get('r', np.nan), check.get('lag', '?'), 100 * ev.sum(), N_SVD, time.time() - t0)


if __name__ == '__main__':
    import concurrent.futures as cf
    force = '--force' in sys.argv; names = [a for a in sys.argv[1:] if not a.startswith('--')]
    if not names:                                        # every session with a matched saccade result
        cache = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'plots', 'lc_in_sc', 'cache')
        names = sorted(os.path.basename(p)[5:-4] for p in glob.glob(os.path.join(cache, 'sacc_Animal*.pkl')))
    if len(names) == 1:
        print(run(names[0], force), flush=True)
    else:
        with cf.ProcessPoolExecutor(max_workers=int(os.environ.get('NW', 6))) as ex:
            futs = {ex.submit(run, n, force): n for n in names}
            for f in cf.as_completed(futs):
                try: print(f.result(), flush=True)
                except Exception as e: print('FAILED', futs[f], type(e).__name__, e, flush=True)
    print('BODY_DONE')
