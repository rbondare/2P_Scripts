"""Compare events with quiet-of-events moments in which the mouse moved the same way.  Used by figures 4 and 5.

    miniforge3\\python.exe -B matching.py          self-test on made-up data with a known answer

No model of how movement drives the axons is needed.  Every event gets up to K moments of the same recording (without the event) whose movement time course,
in bins from 2 s before to 4 s after, is the closest; moments further away than CALIPER (root mean square, in SD of each behaviour) are not accepted.
extra = the axon change at the event minus the mean change at its moments.  The behaviour alone decides which moments are taken; the axon signal is not looked at.
CALIBRATION  the same procedure with some of the chosen moments standing in for the events.  They hold no event, so what comes out is the method's own bias.
"""
import numpy as np

DT = 0.2
BINS = [(-2, -1), (-1, 0), (0, 0.5), (0.5, 1), (1, 1.5), (1.5, 2), (2, 3), (3, 4)]
K, CALIPER, SEP_S = 5, 1.0, 4.0


def scaled(x, allowed):
    """in units of its own SD over the allowed time"""
    v = x[allowed & np.isfinite(x)]
    return (x - v.mean()) / (v.std() + 1e-12)


def window(x, idx, a, b):
    """mean of x from a to b seconds after each position; NaN when more than a fifth is missing"""
    i0 = idx + int(round(a / DT)); i1 = idx + int(round(b / DT))
    cs = np.r_[0.0, np.cumsum(np.nan_to_num(x))]; cn = np.r_[0.0, np.cumsum(np.isfinite(x))]
    ok = (i0 >= 0) & (i1 <= len(x)) & (i1 > i0)
    i0c, i1c = np.clip(i0, 0, len(x)), np.clip(i1, 0, len(x))
    n = cn[i1c] - cn[i0c]
    return np.where(ok & (n >= 0.8 * (i1 - i0)), (cs[i1c] - cs[i0c]) / np.maximum(n, 1), np.nan)


def features(series, idx, bins=BINS, relative=()):
    """one column per behaviour and time bin.  Series listed in `relative` (the pupil) are taken as change from the second before, plus their level before"""
    cols = []
    for k, x in enumerate(series):
        if k in relative:
            before = window(x, idx, -1, 0)
            cols += [window(x, idx, a, b) - before for a, b in bins if a >= 0] + [window(x, idx, -2, 0)]
        else:
            cols += [window(x, idx, a, b) for a, b in bins]
    return np.stack(cols, 1)


def change(y, idx, base, resp):
    return window(y, idx, *resp) - window(y, idx, *base)


def positions(allowed, lo_s, hi_s):
    """every position whose whole stretch from lo_s to hi_s lies in the allowed time"""
    a, b = int(round(lo_s / DT)), int(round(hi_s / DT)); c = np.r_[0, np.cumsum(allowed)]
    i = np.arange(max(0, -a), len(allowed) - b)
    return i[c[i + b] - c[i + a] == b - a]


def compare(y, series, events, pool, base, resp, bins=BINS, k=K, caliper=CALIPER, calibrate=True, relative=()):
    """y = axon signal, series = behaviours (scaled), events / pool = grid positions.  -> dict, or None if there is nothing to compare with"""
    events = np.asarray(events, int); events = events[(events >= 0) & (events < len(y))]
    Fe, ye = features(series, events, bins, relative), change(y, events, base, resp)
    Fp, yp = features(series, pool, bins, relative), change(y, pool, base, resp)
    ok = np.isfinite(Fp).all(1) & np.isfinite(yp); Fp, yp, pool = Fp[ok], yp[ok], pool[ok]
    ok = np.isfinite(Fe).all(1) & np.isfinite(ye); Fe, ye, events = Fe[ok], ye[ok], events[ok]
    if not len(events) or len(pool) < 10: return None
    sep = int(round(SEP_S / DT)); chosen = []
    for f in Fe:
        d = np.sqrt(((Fp - f) ** 2).mean(1)); got = []
        for j in np.argsort(d):
            if d[j] > caliper or len(got) == k: break
            if all(abs(pool[j] - pool[g]) >= sep for g in got): got.append(int(j))
        chosen.append(got)
    has = np.array([bool(c) for c in chosen])
    out = dict(n=len(events), n_matched=int(has.sum()), raw=ye, events=events)
    if has.sum() < 1: return out
    out.update(extra=np.array([ye[i] - yp[chosen[i]].mean() for i in np.flatnonzero(has)]), matched_events=events[has],
               moments=[pool[chosen[i]] for i in np.flatnonzero(has)], raw_matched=float(ye[has].mean()), at_moments=float(np.mean([yp[chosen[i]].mean() for i in np.flatnonzero(has)])))
    if calibrate:
        bias, null = [], []
        for j in range(min(k, 3)):
            pseudo = np.array([pool[c[j]] for c in chosen if len(c) > j])
            if len(pseudo) < 3: continue
            rest = pool[np.array([np.min(np.abs(p - pseudo)) >= sep for p in pool])]
            got = compare(y, series, pseudo, rest, base, resp, bins, k, caliper, calibrate=False, relative=relative)
            if got is not None and 'extra' in got: bias.append(float(got['extra'].mean())); null.append(got['extra'])
        out['calibration'] = float(np.mean(bias)) if bias else np.nan
        out['null_extra'] = np.concatenate(null) if null else np.array([])      # per-trial left-over of the stand-in events: what no stimulus gives
    return out


def selftest():
    """axons that follow movement in a curved way, plus noise.  Events at the start of movement bursts: nothing extra must come out; an added response must"""
    rng = np.random.default_rng(0); n = int(40 * 60 / DT)
    drive = np.zeros(n)
    for s in rng.integers(100, n - 100, 300): drive[s:s + int(rng.uniform(1, 6) / DT)] += rng.uniform(0.5, 2.0)
    kern = np.exp(-np.arange(0, 3, DT) / 0.8); kern /= kern.sum()
    move = np.convolve(drive, kern)[:n]
    y = 8.0 * np.tanh(move) + rng.standard_normal(n) * 1.0
    beh = [move + rng.standard_normal(n) * 0.1]
    allowed = np.ones(n, bool)
    starts = np.flatnonzero((drive[1:] > 0) & (drive[:-1] == 0)) + 1
    events = starts[(starts > 50) & (starts < n - 50)][::5]
    free = allowed.copy()
    for e in events: free[max(0, e - 30):e + 30] = False
    pool = positions(free, -2, 4); series = [scaled(beh[0], allowed)]
    plain = compare(y, series, events, pool, (-2, 0), (0, 4))
    y2 = y.copy()
    for e in events: y2[e:e + int(4 / DT)] += 3.0
    added = compare(y2, series, events, pool, (-2, 0), (0, 4))
    naive = float(np.nanmean(change(y, events, (-2, 0), (0, 4))))
    print('self-test: %d events, %d matched. Movement only: raw change %+.2f, extra %+.2f, calibration %+.2f.  With +3 added: extra %+.2f' % (
        plain['n'], plain['n_matched'], naive, plain['extra'].mean(), plain['calibration'], added['extra'].mean()))
    assert naive > 2.0, 'the test events should come with a large movement-driven change'
    assert abs(plain['extra'].mean()) < 0.1 * naive, 'movement alone must leave (almost) nothing'
    assert abs(added['extra'].mean() - plain['extra'].mean() - 3.0) < 0.2, 'an added response must be recovered'
    print('self-test passed')


if __name__ == '__main__':
    selftest()
