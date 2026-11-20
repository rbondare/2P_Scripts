"""Per-recording analysis of every aggregated RB24 session (no pooling).  usage: python analyse_rb24.py [session ...]   (default: all 20; 4 worker processes)
Writes plots/rb24_recordings/cache/<session>.pkl  (read by fig_recording.py, flags.py, fig_compare.py).

Per recording (same recipes as the summary-figure set, so numbers are comparable with it):
  population   P = mean BestDFF of the signal-like ROIs (V3 criterion); raster of all accepted ROIs (1 s smoothing, ordered by the correlation with P)
  correlations ROI x ROI correlation of the band-passed (1..30 s) dF/F of ALL accepted ROIs (clustered order) + coherence summary vs random sets of rejected ROIs;
               axon-behaviour cross-correlation (state_signal.analyse: peak r, lag, circular-shift null, rejected-ROI control, per-ROI sign test, ridge R2)
  events       stimulus-locked averages (stim_response.analyse: raw and after removing the concurrent face / whisking / ball movement) + lick-bout / pump locked averages (raw)
  facts        everything flags.py needs (coverage of the video / ball channels, brightness, camera frame stalls, valid fraction of a partial session ...)
"""
import sys, os, glob, pickle, time, zlib, traceback, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rb24_common import *
import state_signal as ss
import stim_response as sr
from scipy.cluster import hierarchy

ss.BEHS = ss.BEHS + ['jaw']          # JawME (chin / tongue / lick) as one more behaviour channel
BP = xc.bandpass
XS_TASK2 = r'C:\Users\rbondarenko\2P_cache\xs_lick'         # task tables exported later (RB22 / RB23, 1452); 1540 / 1626 are in xs_rb24_task, added below
CAM_DIRS = [r'Z:\Group Members\Rima\Camera'] + [r'Z:\Group Members\Rima\preCamera\Animal%s' % a for a in ('RB22', 'RB23', 'RB24')]


def zs(v): return (v - np.nanmean(v)) / np.nanstd(v)


def frame_stalls(name):
    """camera hardware ticks (frames.csv): a DROPPED frame = interval of 1.5 .. 10 x the median (one frame lost = 2 x, bursts up to 9 lost); longer intervals (> 10 x, i.e. > 0.2 s) are the
    deliberate camera pauses between stimulus blocks (10-16 s) and are NOT drops.  None if there is no frames.csv"""
    for d in CAM_DIRS:
        fs = glob.glob(os.path.join(d, name, '*_frames.csv'))
        if fs:
            tk = np.loadtxt(fs[0], delimiter=',', skiprows=1, usecols=1, dtype=np.int64)
            iv = np.diff(tk).astype(float) / 1e9; med = np.median(iv); st = (iv > 1.5 * med) & (iv <= 10 * med); pa = iv > 10 * med
            lost = float((iv[st] / med - 1).sum())
            return dict(n_frames=int(len(tk)), n_stalls=int(st.sum()), lost_frames=int(np.round(lost)), lost_frac=float(lost / (len(tk) + lost)), period_s=float(med), n_pauses=int(pa.sum()), pause_s=float(iv[pa].sum()))
    return None


def roi_corr(S):
    """ROI x ROI correlation of band-passed dF/F of all accepted ROIs, hierarchical order (average linkage, optimal leaf order)"""
    D = np.stack([BP(r) for r in S.dff]); ok = np.isfinite(D).mean(0) > 0.9
    Z = D[:, ok]; Z = (Z - np.nanmean(Z, 1, keepdims=True)) / np.nanstd(Z, 1, keepdims=True); Z = np.nan_to_num(Z)
    C = np.corrcoef(Z); C = np.nan_to_num(C); np.fill_diagonal(C, 1.0)
    if len(C) >= 3:
        dist = squareform_safe(1 - C); L = hierarchy.linkage(dist, 'average'); L = hierarchy.optimal_leaf_ordering(L, dist); order = hierarchy.leaves_list(L)
    else: order = np.arange(len(C))
    iu = np.triu_indices(len(C), 1)
    sg = S.sig; both = np.outer(sg, sg)[iu]
    return dict(C=C[np.ix_(order, order)].astype(np.float32), order=order, sig_ordered=sg[order], r_med_all=float(np.median(C[iu])), r_med_sig=float(np.median(C[iu][both])) if both.any() else np.nan,
                n=len(C), frac_frames=float(ok.mean()))


def squareform_safe(M):
    from scipy.spatial.distance import squareform
    M = (M + M.T) / 2; np.fill_diagonal(M, 0); return squareform(np.clip(M, 0, None), checks=False)


def raster(S, P):
    """smoothed dF/F of all accepted ROIs, signal-like first, each block ordered by the correlation with P"""
    okp = np.isfinite(P); M = np.array([xc.nsmooth(r, 1.0 / DT) for r in S.dff])
    sc = np.array([np.corrcoef(r[np.isfinite(r) & okp], P[np.isfinite(r) & okp])[0, 1] if (np.isfinite(r) & okp).sum() > 50 else -1 for r in S.dff])
    sg = np.where(S.sig)[0]; ot = np.where(~S.sig)[0]
    order = np.concatenate([sg[np.argsort(-sc[sg])], ot[np.argsort(-sc[ot])]])
    return M[order].astype(np.float32), order, int(len(sg))


def task_file(name):
    for d in (XS_V2, XS_TASK2, r'C:\Users\rbondarenko\2P_cache\xs_rb24_task'):
        f = os.path.join(d, name + '_task.mat')
        if os.path.exists(f): return f
    return None


def task_events(S, name):
    """lick-bout / pump / reward-collection locked averages of the population signal (raw, high-passed > 30 s) from the lick-task event table of the task deep dive"""
    f = task_file(name)
    if f is None: return None
    T = sio.loadmat(f, squeeze_me=True)
    ev = {}
    def fin(k):
        v = np.atleast_1d(np.asarray(T.get(k, []), float)); return v[np.isfinite(v)]
    ev['lick_bout'] = fin('bout_on'); ev['pump'] = fin('rew_t'); ev['collect'] = fin('cons_on')
    P = sr.hp(S.population('sig')); e0 = S.edges[0]; out = {}
    behs = {b: sr.hp(zs(S.beh[b])) for b in ('face', 'jaw', 'whisk', 'pupil') if b in S.beh and np.isfinite(S.beh[b]).mean() > 0.3}
    series = {'P': P}; series.update({'b_' + b: v for b, v in behs.items()}); cums = {k: sr.cum_of(v) for k, v in series.items()}
    WIN, BW, AW = (-5, 10), (-3, -0.5), (0, 3)
    t0, t1 = S.t[0], S.t[-1]
    for k, ons in ev.items():
        ons = ons[(ons > t0 + 6) & (ons < t1 - 11)]
        if len(ons) < 5: continue
        rel, C = sr.align(P, e0, ons, WIN); d = dict(n=int(len(ons)), rel=rel, P=C - np.nanmean(C[:, (rel >= BW[0]) & (rel < BW[1])], 1, keepdims=True), beh={}, z={}, amp={})
        for b, v in behs.items():
            _, Cb = sr.align(v, e0, ons, WIN); d['beh'][b] = Cb - np.nanmean(Cb[:, (rel >= BW[0]) & (rel < BW[1])], 1, keepdims=True)
        for nm, cc in cums.items():
            a = sr.win_mean(cc, e0, ons, AW) - sr.win_mean(cc, e0, ons, BW)
            spans = np.tile([t0, t1], (len(ons), 1))
            nul = np.array([np.nanmean(sr.win_mean(cc, e0, o2, AW) - sr.win_mean(cc, e0, o2, BW)) for o2 in (sr.shift_in_blocks(ons, spans) for _ in range(500))])
            d['amp'][nm] = float(np.nanmean(a)); d['z'][nm] = float((np.nanmean(a) - nul.mean()) / nul.std())
        out[k] = d
    return out


def analyse_session(name, force=False):
    outf = os.path.join(CACHE, name + '.pkl')
    if os.path.exists(outf) and not force: return pickle.load(open(outf, 'rb'))
    t0 = time.time(); seed = zlib.crc32(name.encode()); ss.rng = np.random.default_rng(seed); sr.rng = np.random.default_rng(seed + 1)
    R = dict(name=name, meta=meta(name), error=None)
    try:
        S = Sess(name, with_rejected=True, verbose=False)
        R['crop'] = None if '_crop' not in S.X else [int(v) for v in np.atleast_1d(S.X['_crop'])]
        R['n_roi'] = S.nroi; R['n_sig'] = int(S.sig.sum()); R['n_noise'] = int(S.noise.sum()); R['n_neuropil'] = int(S.neuropil.sum()); R['n_rej'] = 0 if S.rej is None else int(S.rej['dff'].shape[0])
        R['dur_min'] = S.dur / 60; R['fs'] = S.fs; R['planes'] = int(np.atleast_1d(S.X.get('n_planes_timeca', 1))[0])
        R['F0_med'] = float(np.nanmedian(np.nanmedian(S.F0, 1))); R['F_med'] = float(np.nanmedian(np.nanmedian(S.Fg, 1)))
        R['loco_ok'] = S.loco_ok; R['loco_note'] = S.loco_note; R['loco_cov'] = S.loco_cov; R['loco_run_frac'] = getattr(S, 'loco_run_frac', np.nan)
        R['beh_cov'] = {k: float(np.isfinite(v).mean()) for k, v in S.beh.items()}
        w = np.asarray(S.X.get('WhiskOn', []), float); R['whisk_on_frac'] = float(np.nanmean(w)) if w.size and np.isfinite(w).any() else np.nan
        R['t'] = S.t - S.t[0]; R['t_abs0'] = float(S.t[0])
        pop_all = np.nanmean(S.dff, 0)
        use_sig = S.sig.sum() >= 3
        if not use_sig:      # no signal-like ROIs (partial / dim session): analyse the mean of ALL accepted ROIs and say so
            R['population'] = 'all accepted ROIs (fewer than 3 signal-like)'; S.sig = np.ones(S.nroi, bool) & ~S.neuropil; S.noise = np.zeros(S.nroi, bool)
        else: R['population'] = 'signal-like ROIs'
        R['n_pop'] = int(S.sig.sum())
        P = S.population('sig'); R['P'] = P.astype(np.float32); R['P_all'] = pop_all.astype(np.float32)
        R['raster'], R['raster_order'], R['n_raster_sig'] = raster(S, P)
        R['beh'] = {k: S.beh[k].astype(np.float32) for k in ('face', 'whisk', 'jaw', 'pupil', 'loco', 'loco_raw', 'shift') if k in S.beh}
        # stimulus structure
        X = S.X
        R['stim'] = dict(blk_key=[str(k) for k in np.atleast_1d(X['blk_key'])], blk_span=np.atleast_2d(np.asarray(X['blk_span'], float)) - S.t[0] if np.size(X['blk_span']) else np.zeros((0, 2)),
                         blk_int=np.atleast_1d(np.asarray(X['blk_interrupted'], float)), on_t=np.atleast_1d(np.asarray(X['on_t'], float)) - S.t[0], on_key=[str(k) for k in np.atleast_1d(X['on_key'])])
        R['corr'] = roi_corr(S)
        print('  %s: state ...' % name, flush=True)
        R['state'] = ss.analyse(S)
        R['state'].pop('beh_grid', None); R['state'].pop('t', None); R['state'].pop('P', None); R['state'].pop('P_pipe', None)
        print('  %s: stimuli ...' % name, flush=True)
        try: R['stim_resp'] = sr.analyse(S)
        except Exception as e: R['stim_resp'] = dict(keys={}, why='error: %s' % e)
        for k, d in R['stim_resp'].get('keys', {}).items(): d.pop('null', None)
        try:
            R['task'] = task_events(S, name)
            tf = task_file(name)
            if R['task'] is not None:
                T = sio.loadmat(tf, squeeze_me=True); lt = np.atleast_1d(np.asarray(T['lick_t'], float)); lt = lt[np.isfinite(lt)]
                c, _ = np.histogram(lt, bins=S.edges); R['lick_rate'] = xc.nsmooth(c / DT, 1.0 / DT).astype(np.float32); R['n_licks'] = int(len(lt))
        except Exception as e:
            R['task'] = None; R['task_error'] = str(e)
        R['frames'] = frame_stalls(name)
    except Exception as e:
        R['error'] = '%s: %s' % (type(e).__name__, e); traceback.print_exc()
    R['seconds'] = time.time() - t0
    pickle.dump(R, open(outf, 'wb'))
    print('%s done in %.0f s%s' % (name, R['seconds'], '' if R['error'] is None else '  ERROR ' + R['error']), flush=True)
    return R


if __name__ == '__main__':
    import concurrent.futures as cf
    names = [a for a in sys.argv[1:] if not a.startswith('--')] or SESSIONS; force = '--force' in sys.argv
    if len(names) == 1: analyse_session(names[0], force)
    else:
        with cf.ProcessPoolExecutor(max_workers=int(os.environ.get('NW', 4))) as ex:
            for fut in [ex.submit(analyse_session, n, force) for n in names]: fut.result()
    print('ANALYSE_DONE')
