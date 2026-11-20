"""Stimulus-evoked LC-axon responses: what is left when the mouse does not move, does the response habituate, and does it lead the behaviour?
usage: python lc_stim.py [session ...] [--force]     -> cache/stim_<session>.pkl     figures: lc_fig_B.py

Per session and stimulus type (flash, fff, expanding / receding loom, bar):
 1. TRIAL TABLE  order, block, position inside the block, axon amplitude (population mean of the signal-like ROIs, 30 s high-passed, response minus baseline window of stim_response.py),
    evoked face motion / whisking / pupil of the same trial.
 2. QUIET TRIALS vs QUIET PSEUDO-ONSETS.  Quiet = evoked face motion AND whisking <= the median of the same measure at pseudo-onsets (random times outside every stimulus window [-3, +12 s]).
    Null = axon amplitude at the pseudo-onsets that meet the same criterion (so regression to the mean / the arousal-gated baseline is in the null).  Effect = mean(quiet trials) - mean(quiet pseudo-onsets), bootstrap CI over trials.
 3. NATIVE-RATE LATENCY  axon (population mean Fc / F0 at 30 Hz) vs face motion / whisking / pupil (camera rate) trial averages around the onset: time to 25 % of the peak, bootstrap over trials.
"""
import sys, os, time, traceback
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lc_common import *

KEYS = ('flash', 'fff', 'loom_expand', 'loom_recede', 'bar')
BEH = ('face', 'whisk', 'pupil', 'shift')
rng_g = np.random.default_rng(11)


def window_amps(c, e0, ons, key):
    return sr.amp(c, e0, ons, key)


def cuts(on_all, nb, e0):
    m = np.zeros(nb, bool)
    for o in on_all:
        a = int(np.floor((o - 3 - e0) / DT)); b = int(np.floor((o + 12 - e0) / DT)) + 1; m[max(a, 0):max(b, 0)] = True
    return m


def trial_positions(blk):
    pos = np.zeros(len(blk), int)
    for b in np.unique(blk):
        ii = np.where(blk == b)[0]; pos[ii] = np.arange(len(ii))
    return pos


def lat25(m, t, lo=0.0, hi=1.8, sign=1.0):
    """time of the first 25% crossing of the peak (sign = +1 rise, -1 fall) of the mean trace m between lo and hi s; NaN if no clear peak"""
    w = (t >= lo) & (t <= hi); y = sign * m; base = y[t < 0]; sd = np.nanstd(base)
    pk_i = np.argmax(np.where(w, y, -np.inf)); pk = y[pk_i]
    if not np.isfinite(pk) or pk < 4 * sd: return np.nan
    thr = 0.25 * pk; j = np.where((t >= 0) & (t <= t[pk_i]) & (y >= thr))[0]
    if len(j) == 0: return np.nan
    j0 = j[0]
    if j0 == 0: return float(t[0])
    x0, x1, y0, y1 = t[j0 - 1], t[j0], y[j0 - 1], y[j0]; return float(x0 + (thr - y0) / (y1 - y0 + 1e-12) * (x1 - x0))


def boot_latency(W, t, sign, lo, hi, n=400, seed=0):
    """W trials x t; latency of the trial mean and bootstrap 95% CI"""
    obs = lat25(np.nanmean(W, 0), t, lo, hi, sign); r = np.random.default_rng(seed); L = []
    for _ in range(n):
        ii = r.integers(0, len(W), len(W)); L.append(lat25(np.nanmean(W[ii], 0), t, lo, hi, sign))
    L = np.array(L); ok = np.isfinite(L)
    return dict(lat=obs, lo=float(np.nanpercentile(L, 2.5)) if ok.sum() > 50 else np.nan, hi=float(np.nanpercentile(L, 97.5)) if ok.sum() > 50 else np.nan, frac_defined=float(ok.mean()))


def cam_trials(tcam, y, ons, t):
    out = np.full((len(ons), len(t)), np.nan, np.float32); ok = np.isfinite(y)
    for i, o in enumerate(ons):
        tt = o + t
        if tt[0] < tcam[0] or tt[-1] > tcam[-1]: continue
        out[i] = np.interp(tt, tcam[ok], y[ok])
    return out


def run(name, force=False):
    outf = os.path.join(CACHE, 'stim_%s.pkl' % name)
    if os.path.exists(outf) and not force: return pickle.load(open(outf, 'rb'))
    t0 = time.time(); R = dict(name=name, error=None, keys={})
    try:
        S = Sess(name, with_rejected=False, verbose=False); X = S.X; nb = S.nb; e0 = S.edges[0]
        on_t, on_key, on_blk = stim_onsets(X)
        if S.sig.sum() < 3 or len(on_t) == 0: raise ValueError('no signal-like ROIs or no stimuli')
        P = sr.hp(S.population('sig')); beh = {b: sr.hp(zs(S.beh[b])) for b in BEH if b in S.beh}
        cum = {'P': sr.cum_of(P)}; cum.update({b: sr.cum_of(v) for b, v in beh.items()})
        blocked = cuts(on_t, nb, e0); okc = np.where(~blocked)[0]
        # native-rate material
        fs = S.fs; tca = S.tca; nat = None
        if fs > 20:
            Fc = np.atleast_2d(X['F']).astype(np.float32) - 0.5 * np.atleast_2d(X['Fneu']).astype(np.float32); sg = np.where(S.sig)[0]
            F0 = np.nanmedian(Fc[sg], 1); tcam = np.asarray(X['tcam'], float)
            camy = {}
            for b, k in (('face', 'FacePadME'), ('whisk', 'WhiskIndex')):
                if k in X and np.size(X[k]) == tcam.size: camy[b] = np.log(np.maximum(np.asarray(X[k], float), 1e-6))
            if 'PupilArea' in X and np.size(X['PupilArea']) == tcam.size:
                pa = np.asarray(X['PupilArea'], float).copy(); bad = np.asarray(X['PupilBad'], float) > 0; pa[bad] = np.nan; camy['pupil'] = pa
            nat = True
        for key in KEYS:
            m = on_key == key
            if m.sum() < 8: continue
            ons = on_t[m]; blk = on_blk[m]; d = dict(n=int(m.sum()), on=ons - S.t[0], blk=blk, pos=trial_positions(blk), order=np.arange(len(ons)))
            d['A'] = {nm: sr.amp(c, e0, ons, key) for nm, c in cum.items()}
            # behaviour for the quiet criterion is measured from 0.3 s on for the flash (the first frames of the face video can carry the light of the screen / a startle twitch)
            bw = (0.3, sr.AWIN[key][1]) if key == 'flash' else sr.AWIN[key]
            bam = lambda c, o: sr.win_mean(c, e0, o, bw) - sr.win_mean(c, e0, o, sr.BWIN[key])
            d['A_q'] = {b: bam(cum[b], ons) for b in beh}
            # pseudo-onsets outside every stimulus window (the same response / baseline windows)
            lo_b, hi_b = int(40 / DT), nb - int(20 / DT); cand = okc[(okc > lo_b) & (okc < hi_b)]; ps = rng_g.choice(cand, size=min(6000, len(cand)), replace=False)
            pons = e0 + ps * DT; pA = {nm: sr.amp(c, e0, pons, key) for nm, c in cum.items()}; pQ = {b: bam(cum[b], pons) for b in beh}
            d['pseudo'] = {nm: v.astype(np.float32) for nm, v in pA.items()}
            qb = [b for b in ('face', 'whisk') if b in beh]
            if qb:
                thr = {b: np.nanmedian(pQ[b]) for b in qb}
                qt = np.ones(len(ons), bool); qp = np.ones(len(pons), bool)
                for b in qb: qt &= np.isfinite(d['A_q'][b]) & (d['A_q'][b] <= thr[b]); qp &= np.isfinite(pQ[b]) & (pQ[b] <= thr[b])
                d['quiet'] = qt; d['quiet_thr'] = thr; ap = pA['P'][qp]; ap = ap[np.isfinite(ap)]; at = d['A']['P'][qt]
                d['quiet_stats'] = dict(n_quiet=int(qt.sum()), n_pseudo=int(len(ap)), mean_quiet=float(np.nanmean(at)) if len(at) else np.nan, mean_pseudo=float(ap.mean()) if len(ap) else np.nan)
                if len(at) >= 3 and len(ap) > 50:
                    r_ = np.random.default_rng(1); bs = np.array([np.nanmean(at[r_.integers(0, len(at), len(at))]) - ap.mean() for _ in range(2000)])
                    nul = np.array([ap[r_.integers(0, len(ap), len(at))].mean() - ap.mean() for _ in range(2000)])
                    d['quiet_stats'].update(effect=float(np.nanmean(at) - ap.mean()), lo=float(np.percentile(bs, 2.5)), hi=float(np.percentile(bs, 97.5)),
                                            p=float((1 + (np.abs(nul) >= abs(np.nanmean(at) - ap.mean())).sum()) / (1 + len(nul))))
            # native latency
            if nat and key in ('flash', 'loom_expand', 'loom_recede'):
                t_, Wc = native_triggered_nat(tca, fs, Fc[sg], ons)
                if t_ is not None:
                    dff = (Wc / F0[None, :, None]).mean(1); L = {'axon': boot_latency(dff, t_, +1, 0.0, 1.8)}; trs = {'axon': (t_, dff.astype(np.float32))}
                    for b, y in camy.items():
                        C = cam_trials(tcam, y, ons, t_); C = C - np.nanmean(C[:, t_ < 0], 1, keepdims=True); trs[b] = (t_, C)
                        L[b] = boot_latency(C, t_, -1 if b == 'pupil' else +1, 0.0, 1.8 if b != 'pupil' else 2.5)
                    d['latency'] = L; d['native_mean'] = {k: (v[0], np.nanmean(v[1], 0).astype(np.float32), (np.nanstd(v[1], 0) / np.sqrt(len(v[1]))).astype(np.float32)) for k, v in trs.items()}
                    d['n_native'] = int(len(dff))
            R['keys'][key] = d
    except Exception as e:
        R['error'] = '%s: %s' % (type(e).__name__, e); traceback.print_exc()
    R['seconds'] = time.time() - t0; pickle.dump(R, open(outf, 'wb'))
    print('%s done in %.0f s%s  keys %s' % (name, R['seconds'], '' if R['error'] is None else '  ERROR ' + R['error'], {k: v['n'] for k, v in R['keys'].items()}), flush=True); return R


def native_triggered_nat(tca, fs, Y, ons, pre=1.0, post=3.0):
    npre, npost = int(round(pre * fs)), int(round(post * fs)); k = np.arange(-npre, npost + 1)
    i0 = np.searchsorted(tca, ons); ok = (i0 - npre >= 0) & (i0 + npost < Y.shape[1]); i0 = i0[ok]
    if len(i0) < 4: return None, None
    idx = i0[:, None] + k[None, :]; W = Y[:, idx].transpose(1, 0, 2).astype(np.float32)
    return k / fs, W - W[:, :, :npre].mean(2, keepdims=True)


if __name__ == '__main__':
    import concurrent.futures as cf
    args = [a for a in sys.argv[1:] if not a.startswith('--')]; force = '--force' in sys.argv
    if args: names = args
    else:
        names = []
        for n in usable():
            try:
                R = pickle.load(open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'plots', 'recording_figures', 'cache', n + '.pkl'), 'rb'))
                if any(k in R.get('stim', {}) for k in KEYS): names.append(n)
            except Exception: pass
    if len(names) == 1: run(names[0], force)
    else:
        with cf.ProcessPoolExecutor(max_workers=int(os.environ.get('NW', 4))) as ex:
            for f in [ex.submit(run, n, force) for n in names]:
                try: f.result()
                except Exception as e: print('FAILED', e)
    print('STIM_DONE')
