"""Per-recording data of the single-event / single-trial figure set (axon analysis/recording_figures).   usage: python rec_data.py [session ...] [--force]   (default: every usable recording; 4 processes)
Writes plots/recording_figures/cache/<session>.pkl.  Nothing is pooled.  Same recipes as the summary-figure set (paper_figures / cross_session), so numbers agree with the cached analyses
(plots/rb24_recordings/cache = state, stimulus averages, task events;  plots/lick_classes/cache = lick classes with their single events).

What is stored (all on the 0.2 s grid, BestDFF dF/F, ROI rows = rows of the aggregated CaData = rows of the xs file):
  outlines   suite2p footprints of every accepted ROI (matched by position) and of all other ROIs, mean / max images             (rec_outlines.py)
  roi        per-ROI r with face motion / whisking (lag 0) / pupil (+1.2 s) on the band-passed 1-30 s dF/F, PCA of the signal-like ROIs, pairwise r vs distance
  tuning     axon mean (z) per decile of face / whisking / pupil / ball                                                              (event_triggered.tuning)
  events     bouts of face motion / whisking, pupil dilation, locomotion onset, saccade-like eye movements (event_triggered.hyst_onsets etc.):
             SINGLE events (axon mean, behaviours; baseline -8..-3 s subtracted), mean +- SEM, circular-shift null band, response per event, ROI x time average
  stim       per stimulus type: SINGLE trials of every ROI (30 s high-passed, baseline subtracted, stim_response.py recipe), block / time of every trial, ROI x trial response
"""
import sys, os, pickle, time, zlib, traceback, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import xs_common_path  # noqa
from rb24_common import *            # Sess, xc, meta, paths (adds cross_session + paper_figures to sys.path)
import event_triggered as et
import stim_response as sr
import rec_outlines as ro
from scipy.stats import spearmanr

HERE_ = os.path.dirname(os.path.abspath(__file__))
AX_ = os.path.dirname(HERE_)
OUT_ = os.path.join(AX_, 'plots', 'recording_figures'); CACHE_ = os.path.join(OUT_, 'cache'); os.makedirs(CACHE_, exist_ok=True)
RB_CACHE = os.path.join(AX_, 'plots', 'rb24_recordings', 'cache')
BP = xc.bandpass
EVENT_ORDER = ['face_bout', 'whisk_bout', 'pupil_dilation', 'loco_onset', 'saccade']


def zs(v): v = np.asarray(v, float); return (v - np.nanmean(v)) / np.nanstd(v)


def usable_sessions():
    """recordings of plots/recording_pages/INDEX.md (usable = analysed, no EXCL flag of rb24_recordings/flags.py)"""
    import re
    txt = open(os.path.join(AX_, 'plots', 'recording_pages', 'INDEX.md'), encoding='utf-8').read().split('## No page')[0]
    return ['Animal' + m for m in re.findall(r'\| \[(RB\d+_\d+_\d+)\]', txt)]


def corr_rows(Rm, y):
    ok = np.isfinite(y); out = np.full(len(Rm), np.nan)
    for i, r in enumerate(Rm):
        m = ok & np.isfinite(r)
        if m.sum() > 300: out[i] = np.corrcoef(r[m], y[m])[0, 1]
    return out


def shifted(y, lag_s):
    k = int(round(lag_s / DT)); b = np.full_like(y, np.nan)
    if k >= 0: b[:len(y) - k] = y[k:]
    else: b[-k:] = y[:len(y) + k]
    return b


def roi_block(S, rng):
    """per-ROI coupling, PCA of the signal-like ROIs, pairwise r vs distance (um)"""
    out = {}
    Dbp = np.stack([BP(r) for r in S.dff]); beh = {k: BP(S.beh[k]) for k in ('face', 'whisk', 'pupil') if k in S.beh}
    out['r'] = {k: corr_rows(Dbp, shifted(v, et.BEH_LAG_S.get(k, 0.0))).astype(np.float32) for k, v in beh.items()}
    sg = np.where(S.sig)[0]
    if len(sg) >= 3:
        Z = Dbp[sg]; ok = np.isfinite(Z).all(0); Z = Z[:, ok]; Z = (Z - Z.mean(1, keepdims=True)) / Z.std(1, keepdims=True)
        C = np.corrcoef(Z); w, V = np.linalg.eigh(C); o = np.argsort(w)[::-1]; w, V = w[o], V[:, o]
        out['pca'] = dict(var_frac=(w / w.sum())[:8].astype(float), rows=sg, loadings=V[:, :2].astype(float))
        cen = np.asarray(S.X['centroid'], float)[:, :2][sg]; py, px = [v if np.isfinite(v) else 1.0 for v in ro.um_per_px(S.name)]
        xy = cen * np.array([py, px])
        if len(sg) >= 8:
            iu = np.triu_indices(len(sg), 1); d = np.hypot(*(xy[iu[0]] - xy[iu[1]]).T); r = C[iu]; rho = spearmanr(d, r)[0]; nul = []
            for _ in range(500):
                p = rng.permutation(len(sg)); xp = xy[p]; dd = np.hypot(*(xp[iu[0]] - xp[iu[1]]).T); nul.append(spearmanr(dd, r)[0])
            nul = np.abs(np.array(nul)); out['space'] = dict(rho=float(rho), p=float((1 + (nul >= abs(rho)).sum()) / (1 + len(nul))), n=int(len(sg)), dist=d.astype(np.float32), r=r.astype(np.float32))
    return out


def events_block(S, X, P, rng):
    """single events + averages of the behavioural event types (event_triggered recipes)"""
    nb = len(S.t); on_t = np.asarray(X['on_t'], float) if np.size(X.get('on_t', [])) else np.array([]); forbid = et.stim_forbid(S.t, on_t)
    beh = {k: zs(S.beh[k]) for k in ('face', 'whisk', 'pupil') if k in S.beh}
    if S.loco_ok and 'loco' in S.beh: beh['loco'] = zs(S.beh['loco'])
    idxs = {}
    for key in ('face', 'whisk'):
        if key not in beh: continue
        s = xc.nsmooth(beh[key], 1.0 / DT); fin = s[np.isfinite(s)]
        if len(fin) < 500: continue
        lo, mid, hi = np.percentile(fin, [35, 50, 65]); idxs[key + '_bout'] = et.hyst_onsets(s, lo, mid, hi, int(5 / DT), int(3 / DT), forbid)
    if 'pupil' in beh:
        s = xc.nsmooth(beh['pupil'], 2.0 / DT); fin = s[np.isfinite(s)]
        if len(fin) > 500: lo, mid, hi = np.percentile(fin, [35, 50, 65]); idxs['pupil_dilation'] = et.hyst_onsets(s, lo, mid, hi, int(8 / DT), int(10 / DT), forbid)
    if 'loco' in beh:
        sp = xc.nsmooth(np.expm1(S.beh['loco']), 1.0 / DT); idxs['loco_onset'] = et.hyst_onsets(sp, 10, 30, 50, int(5 / DT), int(3 / DT), forbid)
    sacc_info = {}
    try:
        tc = np.asarray(X['tcam'], float); ae = np.asarray(X['PupilAzElRaw'], float); bad = np.asarray(X['PupilBad'], float) > 0
        if ae.ndim == 2 and np.isfinite(ae).mean() > 0.5:
            ts, thr = et.detect_saccades(tc, ae[0], ae[1], bad); ii = np.searchsorted(S.t, ts); ii = ii[(ii > 0) & (ii < nb)]; ii = ii[~forbid[ii]]; idxs['saccade'] = ii
            sacc_info = dict(rate_per_min=float(len(ts) / ((tc[-1] - tc[0]) / 60)), thr_deg=float(thr))
    except Exception:
        pass
    out = {}
    for name in EVENT_ORDER:
        if name not in idxs: continue
        post, pre = ((0, 2), (-3, -1)) if name == 'saccade' else ((0, 5), (-6, -1))
        tr = et.trig({k: v for k, v in beh.items()}, idxs[name], P, nb, rng, post=post, pre=pre)
        if tr.get('n', 0) < 3: out[name] = dict(n=int(tr.get('n', 0))); continue
        idx = tr['onset_idx']; Wp = et.base(et.windows(P, idx))
        d = dict(n=int(tr['n']), lags=et.LAGS, t_ev=(S.t[idx] - S.t[0]).astype(np.float32), Wp=Wp.astype(np.float16), mean=tr['P'][0].astype(np.float32), sem=tr['P'][1].astype(np.float32), null_band=tuple(b.astype(np.float32) for b in tr['null_band']),
                 R=float(tr['R']), Rz=float(tr['Rz']), p=float(tr['p']), null95=(float(np.percentile(tr['null_R'], 2.5)), float(np.percentile(tr['null_R'], 97.5))), R_events=np.asarray(tr['R_events'], np.float32), win=tr['win'], sd=float(tr['sd']))
        d['Wb'] = {k: et.base(et.windows(v, idx)).astype(np.float16) for k, v in beh.items()}
        d['beh_mean'] = {k: (np.nanmean(Wb.astype(np.float32), 0)) for k, Wb in d['Wb'].items()}
        d['roi_avg'] = np.stack([np.nanmean(et.base(et.windows(r, idx)), 0) for r in S.dff]).astype(np.float16)
        if name == 'saccade': d.update(sacc_info)
        out[name] = d
    return out


def stim_block(S, X, R_cache):
    on_t = np.atleast_1d(np.asarray(X['on_t'], float)); on_key = np.atleast_1d(np.asarray(X['on_key'])).astype(str); on_blk = np.atleast_1d(np.asarray(X['on_blk'], int))
    if len(on_t) == 0: return {}
    binter = np.atleast_1d(np.asarray(X['blk_interrupted'], float)).astype(bool); keep = np.isfinite(on_t) & ~binter[on_blk - 1]
    on_t, on_key, on_blk = on_t[keep], on_key[keep], on_blk[keep]; e0 = S.edges[0]
    D = np.stack([sr.hp(r) for r in S.dff]); out = {}
    ck = (R_cache.get('stim_resp') or {}).get('keys', {})
    for key in sr.KEYS:
        m = on_key == key
        if m.sum() < 5: continue
        ons = on_t[m]; A = []; rel = None
        for r in D:
            rel, C = sr.align(r, e0, ons, sr.WIN[key]); A.append(C - np.nanmean(C[:, (rel >= sr.BWIN[key][0]) & (rel < sr.BWIN[key][1])], 1, keepdims=True))
        A = np.stack(A).astype(np.float32)                                    # roi x trial x time
        aw = (rel >= sr.AWIN[key][0]) & (rel < sr.AWIN[key][1])
        d = dict(rel=rel, on=(ons - S.t[0]).astype(np.float32), blk=on_blk[m], A=A.astype(np.float16), amp_roi=np.nanmean(A[:, :, aw], 2).astype(np.float32), n=int(m.sum()))
        if key in ck:                                                          # consistency with the cached population analysis
            c = ck[key]; d['cache_ok'] = bool(c['P'].shape[0] == d['n']); d['P'] = c['P'].astype(np.float32); d['res_mv'] = c['res_mv'].astype(np.float32) if 'res_mv' in c else None
            d['beh'] = {b: v.astype(np.float32) for b, v in c['beh'].items()}; d['z'] = c['z']; d['amp'] = {k: np.asarray(v, np.float32) for k, v in c['amp'].items() if k in ('P', 'res_mv', 'b_face', 'b_whisk', 'b_pupil')}
        else:
            d['cache_ok'] = False; d['P'] = np.nanmean(A[S.sig], 0).astype(np.float32)
        out[key] = d
    return out


def build(name, force=False):
    outf = os.path.join(CACHE_, name + '.pkl')
    if os.path.exists(outf) and not force: return pickle.load(open(outf, 'rb'))
    t0 = time.time(); seed = zlib.crc32(name.encode()); rng = np.random.default_rng(seed); R = dict(name=name, error=None)
    try:
        Rc = pickle.load(open(os.path.join(RB_CACHE, name + '.pkl'), 'rb')); R['meta'] = Rc['meta']
        S = Sess(name, with_rejected=False, verbose=False); X = S.X
        assert S.sig.sum() >= 3, 'fewer than 3 signal-like ROIs'
        R.update(n_roi=S.nroi, sig=S.sig.copy(), noise=S.noise.copy(), neuropil=S.neuropil.copy(), fs=S.fs, dur_s=float(S.dur), t0=float(S.t[0]))
        R['outlines'] = ro.load(name, np.atleast_2d(X['centroid']))
        P = S.population('sig'); R['P'] = P.astype(np.float32)
        print('  %s: ROI block ...' % name, flush=True)
        R['roi'] = roi_block(S, rng)
        R['tuning'] = {}
        for key in ('pupil', 'face', 'whisk', 'loco'):
            if key in S.beh and (key != 'loco' or S.loco_ok):
                d = et.tuning(P, zs(S.beh[key]), et.BEH_LAG_S[key])
                if d: R['tuning'][key] = d
        print('  %s: events ...' % name, flush=True)
        R['events'] = events_block(S, X, P, rng)
        print('  %s: stimuli ...' % name, flush=True)
        R['stim'] = stim_block(S, X, Rc)
    except Exception as e:
        R['error'] = '%s: %s' % (type(e).__name__, e); traceback.print_exc()
    R['seconds'] = time.time() - t0
    pickle.dump(R, open(outf, 'wb'))
    print('%s done in %.0f s%s' % (name, R['seconds'], '' if R['error'] is None else '  ERROR ' + R['error']), flush=True)
    return R


if __name__ == '__main__':
    import concurrent.futures as cf
    args = [a for a in sys.argv[1:] if not a.startswith('--')]; names = args or usable_sessions(); force = '--force' in sys.argv
    if len(names) == 1: build(names[0], force)
    else:
        with cf.ProcessPoolExecutor(max_workers=int(os.environ.get('NW', 4))) as ex:
            for f in [ex.submit(build, n, force) for n in names]:
                try: f.result()
                except Exception as e: print('FAILED', e)
    print('DATA_DONE')
