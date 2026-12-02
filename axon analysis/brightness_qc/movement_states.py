"""Movement classes and stimulus trials of the viewer  (axon analysis/brightness_qc, called by events_pair.py)

Image distance from rest   1 s mean of the distance (px) between the registration shift of a frame and the shift the image has while the face is
                           still (running mean of the face-still frames, 300 s window).  Brain movement in the image plane; depth is NOT measured.
Limit                      95th percentile of that distance while the face is still ("moves no more than at rest").  The viewer can scale it.
Classes (per 2P frame)     0 still                       face still, distance within the limit
                           1 face moving, image steady   distance within the limit
                           2 image moved                 distance above the limit (or jaw above the optional jaw limit)
                           3 camera off                  no video
Jaw                        1 s mean motion energy of the box under the whisker pad (me_fan_down = Behav.JawME; whisker shafts hang into it).
                           Jaw and whisking cannot be separated into classes here: while the whisking index is above its on-level (1.76, MPEG-4: these recordings) the jaw box is at its
                           face-still level 0-1.5 % of the time (these three recordings; tracked jaw, 14:56: 2.8 %).  Correlation of the two
                           1 s traces 0.69 / 0.87 / 0.74.  So the jaw is shown, with an optional limit, and is not part of the default classes.
Stimulus trials            every white flash (flash), cyan full-field flash (fff) and training square onset, each with 10 matched moments:
                           no stimulus onset, the closest time course of face, jaw and whisker motion (six 0.5 s steps, -1 to +2 s) and of the
                           image distance, at least 3 s apart.
Response of a trial        mean of the unsmoothed trace 0.7 to 2 s after onset minus the 1 s before.  It starts at 0.7 s because the white flash
                           (0.5 s) leaks into the detector while it is on (0.24 counts on the 10-17 flyback frames, back to baseline after 0.5 s).
"""
import os

import numpy as np
import scipy.io as sio
from scipy import ndimage as ndi

import brightness_qc as bq
import camera_sync

XS_V2 = r'C:\Users\rbondarenko\2P_cache\xs_v2'
TRIAL_TYPES = ('flash', 'fff', 'square')
RESPONSE_S, BASE_S = (0.7, 2.0), 1.0
N_MATCH = 10
CLASS_NAMES = ('still', 'face moving, image steady', 'image moved', 'camera off')


def _mean1s(v, w):
    """1 s running mean that ignores frames without a value; NaN where the frame itself has none"""
    ok = np.isfinite(v)
    m = ndi.uniform_filter1d(np.where(ok, v, 0.0), w) / np.maximum(ndi.uniform_filter1d(ok.astype(float), w), 1e-9)
    return np.where(ok, m, np.nan)


def _jaw_whisk(rec):
    """jaw-box motion and whisking index on the 2P frames (NaN without video)"""
    s, n = rec['session'], rec['n']
    p = os.path.join(XS_V2, s + '_xs.mat')
    if rec['group'] == 'pair' and os.path.isfile(p):                     # aggregated: the same traces as Behav.JawME / WhiskIndex
        m = sio.loadmat(p, squeeze_me=True, variable_names=['tcam', 'JawME', 'WhiskIndex'])
        tc = np.asarray(m['tcam'], float)
        out = []
        for name in ('JawME', 'WhiskIndex'):
            v = np.asarray(m[name], float); ok = np.isfinite(v)
            out.append(np.interp(rec['tca'], tc[ok], v[ok]))
        return out
    got, info = camera_sync.columns_on_frames(s, n, rec['pages_per_volume'], ('me_fan_down', 'whisk_index'))
    if got is None: raise ValueError('%s: no jaw / whisker motion (%s)' % (s, info))
    return got['me_fan_down'], got['whisk_index']


def _image_xy(s):
    planes = [p for p in range(8) if os.path.isfile(os.path.join(bq.s2p_dir(s, p), 'F.npy'))] or [0]
    ops = [bq.load_s2p(s, p)[0] for p in planes]
    return (np.mean([np.asarray(o['xoff'], float) for o in ops], 0), np.mean([np.asarray(o['yoff'], float) for o in ops], 0))


def build(rec, still, on_t, on_key):
    """rec: events_pair record with tca; still: its face-still mask; on_t / on_key: stimulus onsets on the same clock as tca"""
    n, fs = rec['n'], rec['fs']; w = int(round(fs))
    face = rec['face']
    jaw, whisk = _jaw_whisk(rec)
    xo, yo = _image_xy(rec['session'])
    if len(xo) != n: raise ValueError('%s: %d registration shifts, %d frames' % (rec['session'], len(xo), n))
    st = still.astype(float); W = int(300 * fs) | 1
    wg = ndi.uniform_filter1d(st, W); thin = wg * W < 3 * fs             # windows with under 3 s of stillness: interpolate
    ref = [np.interp(np.arange(n), np.flatnonzero(~thin), (ndi.uniform_filter1d(v * st, W) / np.maximum(wg, 1e-12))[~thin]) for v in (xo, yo)]
    disp = ndi.uniform_filter1d(np.hypot(xo - ref[0], yo - ref[1]), w)
    lim = float(np.percentile(disp[still], 95))
    mv = dict(disp=disp, lim=lim, jaw=_mean1s(jaw, w), r_jaw_whisk=float(np.corrcoef(*[v[np.isfinite(face)] for v in (_mean1s(jaw, w), _mean1s(whisk, w))])[0, 1]))

    # stimulus trials and their matched moments
    on = np.searchsorted(rec['tca'], on_t)
    busy = np.zeros(n, bool)
    for i in on: busy[max(i - w, 0):i + 3 * w] = True
    half = max(w // 2, 1)

    def usable(c): return all(np.isfinite(v[c - w:c + 2 * w]).all() for v in (face, jaw, whisk))

    def feat(c):
        bins = lambda v: np.log(np.maximum(v[c - w:c - w + 6 * half].reshape(6, half).mean(1), 0.05))
        return np.r_[bins(face), [disp[c - w:c].mean(), disp[c:c + 2 * w].mean()], bins(jaw), bins(whisk)]
    pool = np.array([c for c in range(2 * w, n - 5 * w, 2) if not busy[c - w:c + 2 * w].any() and usable(c)])
    F = np.array([feat(c) for c in pool]); sd = F.std(0) + 1e-9
    trials = []
    for i, t, key in zip(on, on_t, on_key):
        if key not in TRIAL_TYPES or i < 2 * w or i >= n - 5 * w: continue
        nb = []
        if usable(i):
            d = np.sqrt((((F - feat(i)) / sd) ** 2).mean(1))
            for j in np.argsort(d, kind='stable'):
                if all(abs(int(pool[j]) - q) >= 3 * w for q in nb): nb.append(int(pool[j]))
                if len(nb) == N_MATCH: break
        trials.append(dict(type=str(key), i=int(i), nb=nb))
    mv['trials'] = trials
    return mv


def classes(rec, still, mult=1.0, jaw_lim=np.inf):
    mv = rec['mv']
    off = ~np.isfinite(rec['face'])
    moved = (mv['disp'] > mv['lim'] * mult) | (np.nan_to_num(mv['jaw']) > jaw_lim)
    return np.where(off, 3, np.where(moved, 2, np.where(still, 0, 1)))


def response(rec, trace, i):
    """% of brightness: 0.7-2 s after frame i minus the second before it"""
    fs = rec['fs']; x = trace['x']
    a, b, w = int(round(RESPONSE_S[0] * fs)), int(round(RESPONSE_S[1] * fs)), int(round(BASE_S * fs))
    return 100 * (x[i + a:i + b].mean() - x[i - w:i].mean()) / trace['bright']


def trial_rows(rec, still, mult=1.0, jaw_lim=np.inf, trace=None):
    """one row per trial: group (image steady | image moved | camera off), response, matched response, left over"""
    cls = classes(rec, still, mult, jaw_lim); w = int(round(rec['fs'])); t = trace or rec['traces'][0]
    out = []
    for q in rec['mv']['trials']:
        c = cls[q['i'] - w:q['i'] + 2 * w]
        group = 'camera off' if (c == 3).any() or not q['nb'] else ('image moved' if (c == 2).any() else 'image steady')
        resp = response(rec, t, q['i'])
        matched = float(np.mean([response(rec, t, j) for j in q['nb']])) if q['nb'] else np.nan
        out.append(dict(type=q['type'], frame=q['i'], time_s=q['i'] / rec['fs'], group=group, response=resp, matched=matched, left_over=resp - matched))
    return out
