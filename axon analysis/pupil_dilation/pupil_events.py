"""Pupil dilation events: detection and labelling (test version, 2026-11-25).

trace    equivalent diameter 2*sqrt(PupilArea/pi), % of the recording's 99.5th percentile; bad-pupil stretches <= 1 s interpolated, longer ones split the trace;
         0.2 s median filter on the 50 Hz trace, no other smoothing
event    rise from a local low to the next local high of >= 5 % (same units); start = last sample at or below low + 10 % of the rise; duration = start -> peak,
         >= 0.5 s required, > 10 s flagged 'slow'
class    screen luminance   starts <= 11 s after a flash or a block edge, or <= 32 s after a full-field flash (chirp) trial onset
         time-locked        starts 0.2-2 s after a looming / bar / square onset
         spontaneous        > 6 s since the last looming / bar / square onset (and none in the next 0.2 s), not a corridor block
         during stimulation everything else
still    whisking state off on >= 90 % of start-1 .. start+1.5 s (and ball < 30 mm/s where the ball is usable); None = no whisking data
"""
import numpy as np
from scipy.ndimage import median_filter, gaussian_filter1d

DELTA, ONSET_FRAC, MIN_DUR, SLOW_DUR = 5.0, 0.10, 0.5, 10.0
MED_S, MAX_GAP_S = 0.2, 1.0
STILL_WIN, STILL_MAX_WHISK, RUN_MM_S = (-1.0, 1.5), 0.10, 30.0
LOCKED_KEYS = ('loom_expand', 'loom_recede', 'bar', 'square')
CLASSES = ('spontaneous', 'time-locked', 'screen luminance', 'during stimulation')


def trace(X, med_s=MED_S, gauss_s=0.0):
    """50 Hz diameter trace: dict(t, q = unsmoothed % of p99.5, s = smoothed, fs, ref_px)"""
    t = np.asarray(X['tcam'], float)
    area = np.asarray(X['PupilArea'], float).copy(); area[(np.asarray(X['PupilBad'], float) > 0) | (area <= 0)] = np.nan
    d = 2 * np.sqrt(area / np.pi); ref = float(np.nanpercentile(d, 99.5)); q = 100 * d / ref
    fs = 1 / np.median(np.diff(t)); ok = np.isfinite(q); idx = np.where(ok)[0]
    brk = np.where(np.diff(t[idx]) > MAX_GAP_S)[0]                      # video gaps and long bad stretches
    s = np.full(len(q), np.nan); k = int(round(med_s * fs)) | 1
    for a, b in zip(np.r_[idx[0], idx[brk + 1]], np.r_[idx[brk], idx[-1]] + 1):
        if b - a < int(2 * fs): continue
        y = np.interp(t[a:b], t[a:b][ok[a:b]], q[a:b][ok[a:b]])
        if med_s > 0: y = median_filter(y, k, mode='nearest')
        if gauss_s > 0: y = gaussian_filter1d(y, gauss_s * fs, mode='nearest')
        s[a:b] = y
    return dict(t=t, q=q, s=s, fs=fs, ref_px=ref)


def _turning(x, delta):
    """(trough, peak) index pairs: rises of at least delta, ended by a fall of at least delta (or the end of the stretch)"""
    out = []; lo = hi = 0; up = False
    v = x.tolist()
    for i in range(1, len(v)):
        if up:
            if v[i] > v[hi]: hi = i
            elif v[hi] - v[i] >= delta: out.append((lo, hi)); up = False; lo = i
        else:
            if v[i] < v[lo]: lo = i
            elif v[i] - v[lo] >= delta: up = True; hi = i
    if up: out.append((lo, hi))
    return out


def detect(tr, delta=DELTA, min_dur=MIN_DUR):
    t, s = tr['t'], tr['s']; ok = np.isfinite(tr['q'])
    fin = np.isfinite(s); gap = np.r_[False, np.diff(t) > MAX_GAP_S]                  # gap = the video restarts at this sample: no event may span it
    first = fin & (np.r_[True, ~fin[:-1]] | gap); last = fin & np.r_[~fin[1:] | gap[1:], True]; ev = []
    for a, b in zip(np.where(first)[0], np.where(last)[0] + 1):
        x = s[a:b]
        for lo, hi in _turning(x, delta):
            if lo == 0: continue                                        # already rising when the data start: start unknown
            on = lo + np.where(x[lo:hi + 1] <= x[lo] + ONSET_FRAC * (x[hi] - x[lo]))[0][-1]
            i, p = a + on, a + hi; dur = t[p] - t[i]
            if dur < min_dur: continue
            ev.append(dict(i=int(i), peak=int(p), t=float(t[i]), t_peak=float(t[p]), pre=float(s[i]), rise=float(s[p] - s[i]), dur=float(dur), slow=bool(dur > SLOW_DUR),
                           interp=float(np.mean(~ok[i:p + 1]))))
    return ev


def stimuli(X):
    on = np.atleast_1d(np.asarray(X.get('on_t', []), float))
    key = np.array([str(k).strip() for k in np.atleast_1d(X.get('on_key', []))]) if on.size else np.array([], str)
    span = np.asarray(X.get('blk_span', []), float).reshape(-1, 2)
    bkey = [str(k).strip() for k in np.atleast_1d(X.get('blk_key', []))] if len(span) else []
    return on, key, span, bkey


def label(ev, X, tr, loco=None):
    """adds cls, stim, cond (screen condition = block type) and still to every event.  loco = (time, speed mm/s) or None"""
    on, key, span, bkey = stimuli(X)
    edges = span[np.isfinite(span).all(1)].ravel() if len(span) else np.array([])
    tc = tr['t']; won = np.asarray(X.get('WhiskOn', []), float)
    locked = np.isin(key, LOCKED_KEYS)
    for e in ev:
        T = e['t']

        def since(m):
            m = m & (on <= T); return T - on[m].max() if m.any() else np.inf
        lum = (on.size > 0 and (since(key == 'flash') <= 11 or since(key == 'fff') <= 32)) or bool(((T - edges >= -0.5) & (T - edges <= 11)).any())
        corridor = any(k.startswith('other') and a <= T <= b for k, (a, b) in zip(bkey, span))
        dt = since(locked) if on.size else np.inf
        e['stim'] = ''
        if lum: e['cls'] = 'screen luminance'
        elif corridor: e['cls'] = 'during stimulation'
        elif 0.2 <= dt <= 2.0: e['cls'] = 'time-locked'; m = locked & (on <= T); e['stim'] = str(key[m][np.argmax(on[m])])
        elif dt > 6 and not (on.size and (locked & (on > T) & (on <= T + 0.2)).any()): e['cls'] = 'spontaneous'
        else: e['cls'] = 'during stimulation'
        inside = [j for j, (a, b) in enumerate(span) if a <= T <= b]
        nxt = [j for j, (a, b) in enumerate(span) if 0 < a - T <= 45]
        e['cond'] = bkey[inside[0]] if inside else bkey[min(nxt, key=lambda j: span[j][0])] if nxt else 'none'
        a, b = np.searchsorted(tc, [T + STILL_WIN[0], T + STILL_WIN[1]])
        w = won[a:b] if won.size == tc.size else np.array([]); fin = np.isfinite(w)
        still = None if w.size == 0 or fin.mean() < 0.5 else bool(w[fin].mean() <= STILL_MAX_WHISK)
        if still and loco is not None:
            m = (loco[0] >= T + STILL_WIN[0]) & (loco[0] <= T + STILL_WIN[1]); v = loco[1][m]
            if np.isfinite(v).any() and np.nanmean(v) >= RUN_MM_S: still = False
        e['still'] = still
    return ev


def aligned(tr, times, rel):
    """smoothed pupil at times + rel (events x len(rel)); NaN where no sample within 0.1 s"""
    fin = np.isfinite(tr['s']); tf, sf = tr['t'][fin], tr['s'][fin]
    Q = np.asarray(times, float)[:, None] + rel[None, :]
    V = np.interp(Q, tf, sf); j = np.clip(np.searchsorted(tf, Q), 1, len(tf) - 1)
    V[np.minimum(np.abs(Q - tf[j - 1]), np.abs(Q - tf[j])) > 0.1] = np.nan
    return V
