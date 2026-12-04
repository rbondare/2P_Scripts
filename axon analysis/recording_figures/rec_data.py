"""Per-recording data of the first-look figure set (axon analysis/recording_figures).   usage: python rec_data.py [session ...] [--force]   (default: every aggregated recording; 4 processes)
Writes plots/recording_figures/cache/<session>.pkl.  Nothing is pooled.  The population signal, stimulus averages and lick classes are those of the cached analyses
(plots/rb24_recordings/cache, plots/lick_classes/cache); run analyse_rb24.py (and lick_classes.py) first for a new recording.

What is stored (all on the 0.2 s grid, BestDFF dF/F, ROI rows = rows of the aggregated CaData = rows of the xs file):
  outlines   suite2p footprints of every accepted ROI (matched by position) and of all other ROIs, mean / max images             (rec_outlines.py)
  roi        per-ROI r with face motion / whisking (lag 0) / pupil (+1.2 s) on the band-passed 1-30 s dF/F, PCA of the signal-like ROIs, pairwise r vs distance
  best       the 3 ROIs with the best signal (cross-frame SNR of brightness_qc/rank_signal.py; never chosen by their agreement with behaviour)
  states     face still / moving (state_trends/quiet_cut.py), whisking on, onsets of movement, whisking, pupil dilations, saccades
  zoom       the 3 min stretch with the most variable whisking and pupil (behaviour only)
  quality    signal-to-noise and its rank (plots/signal_quality/ranking.csv), frame noise and image motion (recordings database), face-still share
  tuning     axon mean (z) per decile of face / whisking / pupil / ball                                                              (event_triggered.tuning)
  events     SINGLE events of face-movement starts, whisking starts, pupil dilations, locomotion onsets, saccades; windows of v4_functions/v4_defaults.m;
             mean +- SEM, circular-shift null band, response per event, ROI x time average
  stim       per stimulus type: SINGLE trials of every ROI (30 s high-passed, baseline subtracted, stim_response.py recipe), block / time of every trial, ROI x trial response
"""
import sys, os, csv, pickle, time, zlib, traceback, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import xs_common_path  # noqa
from rb24_common import *            # Sess, xc, meta, load_db, ALL_SESSIONS, paths (adds cross_session + paper_figures to sys.path)
import event_triggered as et
import stim_response as sr
import rec_outlines as ro
from scipy.stats import spearmanr

HERE_ = os.path.dirname(os.path.abspath(__file__))
AX_ = os.path.dirname(HERE_)
for _d in ('brightness_qc', 'state_trends', 'pupil_dilation'):
    if os.path.join(AX_, _d) not in sys.path: sys.path.append(os.path.join(AX_, _d))
import rank_signal as rk             # best ROIs: the same score as plots/signal_quality
import quiet_cut                     # the face still / moving rule
import state_trends as stt           # face_state: the 0.2 s states exactly as the state pages draw them
import pupil_events as pe            # the pupil-dilation definition

OUT_ = os.path.join(AX_, 'plots', 'recording_figures'); CACHE_ = os.path.join(OUT_, 'cache'); os.makedirs(CACHE_, exist_ok=True)
RB_CACHE = os.path.join(AX_, 'plots', 'rb24_recordings', 'cache')
RANKING = os.path.join(AX_, 'plots', 'signal_quality', 'ranking.csv')
BP = xc.bandpass
EVENT_ORDER = ['face_start', 'whisk_start', 'pupil_dilation', 'loco_onset', 'saccade']
# windows of v4_functions/v4_defaults.m (start_*, pupil_*, ball_*, sacc_*): shown window, baseline, response (s from the onset); trig = behaviour drawn in row b
EV_SPEC = {'face_start': dict(win=(-5, 8), base=(-3, -1), resp=(0, 2), trig='face'),
           'whisk_start': dict(win=(-5, 8), base=(-3, -1), resp=(0, 2), trig='whisk'),
           'pupil_dilation': dict(win=(-3, 5), base=(-3, -2), resp=(0, 2), trig='pupil'),
           'loco_onset': dict(win=(-10, 20), base=(-8, -3), resp=(0, 5), trig='loco'),
           'saccade': dict(win=(-3, 4), base=(-1, -0.2), resp=(0.2, 1.4), trig='pupil')}
STILL_BEFORE_S, BOUT_MIN_S, CAM_GAP_S = 1.0, 1.0, 0.25     # a movement / whisking start: >= 1 s on after >= 1 s off, no camera pause inside
SACC_FREE = (-12.0, 3.0)                                    # a saccade is used only without a stimulus onset from 12 s before to 3 s after it
STIM_FORBID = (2.0, 6.0)                                    # other events: not within 2 s before to 6 s after a stimulus onset
N_NULL, NULL_MIN_SHIFT_S = 500, 60.0
N_BEST = 3
ZOOM_S, ZOOM_STEP_S = 180.0, 10.0


def zs(v): v = np.asarray(v, float); return (v - np.nanmean(v)) / np.nanstd(v)


def usable_sessions():
    """recordings of plots/recording_pages/INDEX.md (usable = analysed, no EXCL flag of rb24_recordings/flags.py); used by pupil_dilation/"""
    import re
    txt = open(os.path.join(AX_, 'plots', 'recording_pages', 'INDEX.md'), encoding='utf-8').read().split('## No page')[0]
    return ['Animal' + m for m in re.findall(r'\| \[(RB\d+_\d+_\d+)\]', txt)]


def all_sessions():
    """every aggregated RB22 / RB23 / RB24 recording with an analysis cache (the first-look figure set leaves none out)"""
    return sorted(n for n in ALL_SESSIONS if os.path.exists(os.path.join(RB_CACHE, n + '.pkl')))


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
        cen = np.asarray(S.X['centroid'], float).reshape(S.nroi, -1)[:, :2][sg]; py, px = [v if np.isfinite(v) else 1.0 for v in ro.um_per_px(S.name)]
        xy = cen * np.array([py, px])
        if len(sg) >= 8:
            iu = np.triu_indices(len(sg), 1); d = np.hypot(*(xy[iu[0]] - xy[iu[1]]).T); r = C[iu]; rho = spearmanr(d, r)[0]; nul = []
            for _ in range(500):
                p = rng.permutation(len(sg)); xp = xy[p]; dd = np.hypot(*(xp[iu[0]] - xp[iu[1]]).T); nul.append(spearmanr(dd, r)[0])
            nul = np.abs(np.array(nul)); out['space'] = dict(rho=float(rho), p=float((1 + (nul >= abs(rho)).sum()) / (1 + len(nul))), n=int(len(sg)), dist=d.astype(np.float32), r=r.astype(np.float32))
    return out


# ------------------------------------------------------------------ the best ROIs
def filled(x):
    ok = np.isfinite(x)
    return x if ok.all() else np.interp(np.arange(len(x)), np.flatnonzero(ok), x[ok])


def best_block(S, X, O):
    """cross-frame SNR of every accepted ROI (bumps found on even frames, measured on odd frames: noise scores 0), the recipe and the exclusions of
    brightness_qc/rank_signal.py: not on a control bleb the user picked, and r >= 0.2 with the sum of the others.  Behaviour plays no part."""
    n = S.nroi
    F = np.atleast_2d(np.asarray(X['F'], float)); Fn = np.atleast_2d(np.asarray(X['Fneu'], float))
    fin = np.isfinite(F - Fn).mean(1) > 0.9
    fc = [filled(F[i] - rk.bq.NEUROPIL * Fn[i]) if fin[i] else np.zeros(F.shape[1]) for i in range(n)]
    good = np.array([fin[i] and rk.bq.hf_noise(F[i][np.isfinite(F[i])]) > 0 for i in range(n)])
    snr = np.full(n, np.nan)
    for i in np.flatnonzero(good):
        e = rk.roi_events(fc[i], S.fs); h = rk.height(rk.mean_shape(e, 'held'), e['t'])
        snr[i] = h if np.isfinite(h) else 0.0
    bleb = np.zeros(n, bool)
    if O is not None:
        rows = np.flatnonzero(O['row_stat'] >= 0)
        bleb[rows] = rk.on_bleb(S.name, [(0, int(O['row_stat'][i])) for i in rows])
    cand = np.flatnonzero(good & ~bleb); shared = np.full(n, np.nan)
    if len(cand) >= 3: shared[cand] = rk.shared_r([fc[i] for i in cand], S.fs)
    use = cand[shared[cand] >= rk.R_MIN] if len(cand) >= 3 else cand
    fallback = len(use) < N_BEST
    if fallback: use = cand
    rows = use[np.argsort(-snr[use])][:N_BEST]
    return dict(rows=rows.astype(int), snr=snr[rows].astype(float), snr_roi=snr.astype(np.float32), shared=shared.astype(np.float32), bleb=bleb, n_candidates=int(len(use)), fallback=bool(fallback),
                dff=S.dff[rows].astype(np.float32), mean=np.nanmean(S.dff[rows], 0).astype(np.float32), s2p=[int(O['row_stat'][i]) if O is not None else -1 for i in rows])


# ------------------------------------------------------------------ behaviour states and event onsets
def camera(X, name, size=None):
    v = np.asarray(X.get(name, []), float)
    return v if size is None or v.size == size else np.array([])


def bout_starts(tc, on, off):
    """times of the starts of runs of `on` lasting >= BOUT_MIN_S that follow >= STILL_BEFORE_S of `off`, with no camera pause inside either"""
    fps = 1.0 / np.median(np.diff(tc)); nb = int(round(STILL_BEFORE_S * fps)); nm = int(round(BOUT_MIN_S * fps))
    gaps = np.cumsum(np.r_[0, (np.diff(tc) > CAM_GAP_S).astype(int)])
    out = [tc[a] for a, b, v in quiet_cut.runs(on) if v and a >= nb and b - a >= nm and off[a - nb:a].all() and gaps[a + nm - 1] == gaps[a - nb]]
    return np.asarray(out, float)


def states_block(name, S, X):
    """what the detectors see: face still / moving, whisking on, and the onset times (s, 2P clock) of every event type"""
    out = dict(onsets={}, notes={}); tc = camera(X, 'tcam')
    if tc.size < 100: return out
    me = camera(X, 'FacePadME', tc.size)
    if 'face' in S.beh and me.size and np.isfinite(me).mean() > 0.3:
        try:
            cut_ln = quiet_cut.cut_ln(name)
            q, a = stt.face_state(name, S.edges, cut_ln, S.beh['face'])
            moving, _ = quiet_cut.moving_frames(tc, me, np.exp(cut_ln))
            out.update(quiet=q, quiet_frac=float(q.sum() / max((q | a).sum(), 1)), cut=float(np.exp(cut_ln)), cut_lowered=bool(quiet_cut.lowered(name)))
            out['onsets']['face_start'] = bout_starts(tc, moving, ~moving & np.isfinite(me))
        except KeyError as e:
            out['notes']['face'] = str(e)
    wo = camera(X, 'WhiskOn', tc.size)
    if 'whisk' in S.beh and wo.size and np.isfinite(wo).any():
        out['whisk_on'] = xc.bin_rows(tc, wo, S.edges)[0] > 0.5
        out['whisk_on_frac'] = float(np.nanmean(wo))
        out['onsets']['whisk_start'] = bout_starts(tc, wo == 1, wo == 0)
    area = camera(X, 'PupilArea', tc.size); bad = camera(X, 'PupilBad', tc.size)
    if 'pupil' in S.beh and area.size and bad.size and np.isfinite(area).mean() > 0.3:
        ev = pe.detect(pe.trace(X))
        out['onsets']['pupil_dilation'] = np.array([e['t'] for e in ev], float)
    ae = np.asarray(X.get('PupilAzElRaw', []), float)
    if ae.ndim == 2 and ae.shape[1] == tc.size and bad.size and np.isfinite(ae).mean() > 0.5:
        ts, thr = et.detect_saccades(tc, ae[0], ae[1], bad > 0)
        out['onsets']['saccade'] = np.asarray(ts, float); out['sacc_thr_deg'] = float(thr); out['sacc_rate_per_min'] = float(len(ts) / ((tc[-1] - tc[0]) / 60))
    return out


def zoom_window(S):
    """(t0, t1) in s from the start: the ZOOM_S stretch in which whisking and pupil vary most (interquartile range of the z-scored 1 s traces),
    among stretches with >= 90 % video coverage.  The axons are not looked at."""
    n = len(S.t); L = int(ZOOM_S / DT); end = float(S.t[-1] - S.t[0])
    if n <= L: return (0.0, end)
    keys = [k for k in ('whisk', 'pupil') if k in S.beh]
    if not keys: return (float((n - L) // 2 * DT), float(((n - L) // 2 + L) * DT))
    Z = [zs(xc.nsmooth(S.beh[k], 1.0 / DT)) for k in keys]
    starts = np.arange(0, n - L + 1, int(ZOOM_STEP_S / DT)); score = []; cover = []
    for a in starts:
        cov = min(np.isfinite(S.beh[k][a:a + L]).mean() for k in keys); cover.append(cov); s = 0.0
        for z in Z:
            w = z[a:a + L]; w = w[np.isfinite(w)]
            if len(w) > L // 4: s += float(np.subtract(*np.percentile(w, [75, 25])))
        score.append(s)
    score = np.array(score); cover = np.array(cover); ok = cover >= min(0.9, cover.max())
    a = int(starts[ok][np.argmax(score[ok])])
    return (float(a * DT), float((a + L) * DT))


# ------------------------------------------------------------------ events
def aligned(x, idx, k):
    ii = idx[:, None] + k[None, :]; W = np.full(ii.shape, np.nan); v = (ii >= 0) & (ii < len(x)); W[v] = x[ii[v]]
    return W


def event_stats(P, idx, spec, nb, rng):
    """single events of the population signal around grid indices idx: baseline-subtracted traces, response per event and a circular-shift null
    (the same onsets shifted by one random common offset >= NULL_MIN_SHIFT_S)"""
    k = np.arange(int(round(spec['win'][0] / DT)), int(round(spec['win'][1] / DT)) + 1); lags = k * DT
    bsel = (lags >= spec['base'][0] - 1e-9) & (lags <= spec['base'][1] + 1e-9); rsel = (lags >= spec['resp'][0] - 1e-9) & (lags <= spec['resp'][1] + 1e-9)
    base = lambda W: W - np.nanmean(W[:, bsel], 1, keepdims=True)
    W = aligned(P, idx, k); ok = np.isfinite(W).all(1)
    if ok.sum() < 3: return dict(n=int(ok.sum())), idx[ok], k, base
    idx = idx[ok]; Wp = base(W[ok]); resp = Wp[:, rsel].mean(1); R = float(resp.mean()); sd = float(np.nanstd(P))
    nul_tr, nul_R = [], []; lo = int(NULL_MIN_SHIFT_S / DT)
    for _ in range(N_NULL):
        Wn = aligned(P, (idx + rng.integers(lo, nb - lo)) % nb, k); okn = np.isfinite(Wn).all(1)
        if okn.sum() < max(3, 0.6 * len(idx)): continue
        Wn = base(Wn[okn]); nul_tr.append(Wn.mean(0)); nul_R.append(float(Wn[:, rsel].mean(1).mean()))
    nul_tr = np.array(nul_tr); nul_R = np.array(nul_R)
    d = dict(n=int(len(idx)), lags=lags, Wp=Wp.astype(np.float16), mean=Wp.mean(0).astype(np.float32), sem=(Wp.std(0) / np.sqrt(len(Wp))).astype(np.float32),
             null_band=(np.percentile(nul_tr, 2.5, 0).astype(np.float32), np.percentile(nul_tr, 97.5, 0).astype(np.float32)), R=R, Rz=R / sd, sd=sd,
             p=float((1 + (np.abs(nul_R) >= abs(R)).sum()) / (1 + len(nul_R))), R_events=resp.astype(np.float32), null95=(float(np.percentile(nul_R, 2.5)), float(np.percentile(nul_R, 97.5))),
             base=spec['base'], resp=spec['resp'])
    return d, idx, k, base


def events_block(S, X, P, states, rng):
    nb = len(S.t); on_t = np.atleast_1d(np.asarray(X.get('on_t', []), float)); on_t = on_t[np.isfinite(on_t)]
    forbid = et.stim_forbid(S.t, on_t, *STIM_FORBID)
    beh = {k: zs(S.beh[k]) for k in ('face', 'whisk', 'pupil') if k in S.beh}
    if S.loco_ok and 'loco' in S.beh: beh['loco'] = zs(S.beh['loco'])
    onsets = {k: np.floor((v - S.edges[0]) / DT).astype(int) for k, v in states.get('onsets', {}).items()}
    if 'loco' in beh:
        sp = xc.nsmooth(np.expm1(S.beh['loco']), 1.0 / DT); onsets['loco_onset'] = et.hyst_onsets(sp, 10, 30, 50, int(5 / DT), int(3 / DT), forbid)     # detector unchanged: stimulus periods excluded while detecting
    out = {}
    for name in EVENT_ORDER:
        if name not in onsets: continue
        spec = EV_SPEC[name]; ii = np.asarray(onsets[name], int); inside = (ii >= 0) & (ii < nb); ii = ii[inside]; n_det = int(len(ii))
        if name == 'saccade':
            ts = states['onsets']['saccade'][inside]
            keep = np.array([not ((on_t >= t + SACC_FREE[0]) & (on_t <= t + SACC_FREE[1])).any() for t in ts], bool) if len(ts) else np.zeros(0, bool)
        else:
            keep = ~forbid[ii]
        ii = ii[keep]
        d, idx, k, base = event_stats(P, ii, spec, nb, rng)
        d['n_det'] = n_det; d['n_free'] = int(len(ii)); d['trig'] = spec['trig']
        if name == 'saccade': d.update(rate_per_min=states.get('sacc_rate_per_min'), thr_deg=states.get('sacc_thr_deg'))
        if 'Wp' in d:
            d['t_ev'] = (S.t[idx] - S.t[0]).astype(np.float32)
            d['Wb'] = {b: base(aligned(v, idx, k)).astype(np.float16) for b, v in beh.items()}
            d['beh_mean'] = {b: np.nanmean(W.astype(np.float32), 0) for b, W in d['Wb'].items()}
            d['roi_avg'] = np.stack([np.nanmean(base(aligned(r, idx, k)), 0) for r in S.dff]).astype(np.float16)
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


# ------------------------------------------------------------------ quality numbers
def num(v):
    try: return float(v)
    except (TypeError, ValueError): return np.nan


def quality_block(name, S, states):
    rank = list(csv.DictReader(open(RANKING, encoding='utf-8'))) if os.path.exists(RANKING) else []
    r = next((x for x in rank if x['session'] == name), {}); db = load_db().get(name, {})
    return dict(snr_best10=num(r.get('snr_best10')), snr_median=num(r.get('snr_median_roi')), rank=int(r['rank']) if r else None, n_ranked=len(rank), marks=r.get('marks', ''),
                rank_best_s2p=int(r['best_roi_s2p']) if r else -1, noise_pct=num(db.get('noise_smooth_pct')), motion_px=num(db.get('motion_px')), bumps_per_min=num(db.get('bumps_per_min')),
                bumps_chance=num(db.get('bumps_chance')), qc_note=db.get('qc_note', ''), face_still_pct=100 * states['quiet_frac'] if 'quiet_frac' in states else np.nan,
                whisk_on_pct=100 * states['whisk_on_frac'] if 'whisk_on_frac' in states else np.nan, minutes=float(S.dur / 60))


def build(name, force=False):
    outf = os.path.join(CACHE_, name + '.pkl')
    if os.path.exists(outf) and not force: return pickle.load(open(outf, 'rb'))
    t0 = time.time(); seed = zlib.crc32(name.encode()); rng = np.random.default_rng(seed); R = dict(name=name, error=None)
    try:
        Rc = pickle.load(open(os.path.join(RB_CACHE, name + '.pkl'), 'rb')); R['meta'] = Rc['meta']
        S = Sess(name, with_rejected=False, verbose=False); X = S.X
        R['sig_fallback'] = bool(S.sig.sum() < 3)
        if R['sig_fallback']:                                                  # as analyse_rb24.py: mean of all accepted (not neuropil-like) ROIs
            S.sig = ~S.neuropil; S.noise = np.zeros(S.nroi, bool)
        R.update(n_roi=S.nroi, sig=S.sig.copy(), noise=S.noise.copy(), neuropil=S.neuropil.copy(), fs=S.fs, dur_s=float(S.dur), t0=float(S.t[0]))
        try: R['outlines'] = ro.load(name, np.atleast_2d(X['centroid']))
        except Exception as e: R['outlines'] = None; R['outline_error'] = '%s: %s' % (type(e).__name__, e)
        P = S.population('sig'); R['P'] = P.astype(np.float32)
        print('  %s: ROI blocks ...' % name, flush=True)
        R['roi'] = roi_block(S, rng)
        R['best'] = best_block(S, X, R['outlines'])
        R['states'] = states_block(name, S, X)
        R['zoom'] = zoom_window(S)
        R['quality'] = quality_block(name, S, R['states'])
        R['tuning'] = {}
        for key in ('pupil', 'face', 'whisk', 'loco'):
            if key in S.beh and (key != 'loco' or S.loco_ok):
                d = et.tuning(P, zs(S.beh[key]), et.BEH_LAG_S[key])
                if d: R['tuning'][key] = d
        print('  %s: events ...' % name, flush=True)
        R['events'] = events_block(S, X, P, R['states'], rng)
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
    args = [a for a in sys.argv[1:] if not a.startswith('--')]; names = args or all_sessions(); force = '--force' in sys.argv
    if len(names) == 1: build(names[0], force)
    else:
        with cf.ProcessPoolExecutor(max_workers=int(os.environ.get('NW', 4))) as ex:
            for f in [ex.submit(build, n, force) for n in names]:
                try: f.result()
                except Exception as e: print('FAILED', e)
    print('DATA_DONE')
