"""Stage A: check the activity measure, then one strip per recording of a same-field group and the test "same behaviour, same activity?"

    miniforge3\\python.exe -B stage_a.py [A] [--force]        (needs prepare.py; the base miniforge python, because the bleb files need h5py)
The measure, the state categories, the reading rule and the limits of the checks are in sbf.py.  If a check fails, no figure is made (--force overrides).
Output  plots/state_by_field/  A_state.png  A_activity.csv  A_sensitivity.csv  A_checks.txt
"""
import os, sys, csv, math, pickle, argparse
import numpy as np
from scipy import ndimage as ndi
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sbf
import paw_motion
import sets as SS
import brightness_qc as bq
import quiet_cut as qc
from rb24_common import xc, Sess
from state_blebs import load_blebs

INK, INK2, GRID_C = '#191919', '#666666', '#dddddd'
STILL_C, BAD_C, RUN_C = '#c9871a', '#e8e8e8', '#2f6f9f'
STYLE = {'261105_1423': ('#191919', 'o'), '261105_1520': ('#8c8c8c', 's'), '261105_1549': ('#f47230', '^'), '261106_1317': ('#257de0', 'D'),
         '261104_1540': ('#00a888', 'v'), '261106_1529': ('#6a4ce2', 'P'), '261027_1456': ('#191919', 'o'), '261027_1534': ('#257de0', 'D')}


# ------------------------------------------------------------------------------------------------ one recording
def excluded_5min(drift):
    """5-min windows left out: plane drifted away, or the brightness fell abruptly (water drying; that window and all after it)"""
    bad = drift['sim'] < sbf.SIM_MIN
    for w in range(1, len(drift['field'])):
        if drift['field'][w] < (1 - sbf.DROP_MAX) * drift['field'][w - 1]: bad[w:] = True; break
    return bad


def good_windows(C, present, bad5, win_s):
    i = np.flatnonzero(present)
    ok = np.isfinite(C[:, i[0], i[0]])
    w5 = np.minimum((np.arange(len(C)) * win_s // 300).astype(int), len(bad5) - 1)
    return ok & ~bad5[w5]


def load(prep, name, dim=None, rng=None):
    """fibre traces of one recording; dim = factor by which the light is turned down (with the matching extra photon noise), for the darkening check"""
    axons = prep['axons']; fibres = sorted({a['fibre'] for a in axons})
    info = SS.info(name); fs = info['fs']; dark = sbf.dark_level(name); d = bq.s2p_dir(name)
    tca = np.asarray(sbf.xs_vars(name, ['tca'])['tca'], float)
    F = np.load(os.path.join(d, 'F.npy'), mmap_mode='r'); Fn = np.load(os.path.join(d, 'Fneu.npy'), mmap_mode='r')
    assert F.shape[1] == len(tca), '%s: suite2p has %d frames, the time base %d' % (name, F.shape[1], len(tca))
    X = np.full((len(fibres), len(tca)), np.nan); raw = np.zeros((len(fibres), len(tca))); count = np.zeros(len(fibres))
    n30 = int(round(30 * fs)); n300 = int(round(300 * fs)); bright, noise = [], []
    acc = [np.zeros(len(tca)) for _ in fibres]; frac = np.zeros(len(fibres))
    for a in axons:
        i = a[name]
        if i < 0: continue
        f, fn = np.asarray(F[i], float), np.asarray(Fn[i], float)
        if dim is not None:                                            # noise variance of a photon detector falls only in proportion to the light
            sf, sfn = bq.hf_noise(f), bq.hf_noise(fn); extra = math.sqrt(dim - dim * dim)
            f = dark + dim * (f - dark) + rng.standard_normal(len(f)) * extra * sf
            fn = dark + dim * (fn - dark) + rng.standard_normal(len(fn)) * extra * sfn
        k = fibres.index(a['fibre']); acc[k] += sbf.trace(f, fn, fs, dark); count[k] += 1
        frac[k] += (f.mean() - fn.mean()) / (f.mean() - dark)         # share of the ROI's light that is the axon's own
        n = len(f) // n30; bright.append(f[:n * n30].reshape(n, n30).mean(1) - dark)
        fc = f - bq.NEUROPIL * fn
        noise.append([100 * bq.hf_noise(fc[w:w + n300]) / max(f[w:w + n300].mean() - dark, 1e-3) for w in range(0, max(len(f) - n300 // 2, 1), n300)])
    for k in range(len(fibres)):
        if count[k]: X[k] = acc[k] / count[k]
    noise = np.median(np.array(noise), 0)
    return dict(name=name, fs=fs, t=tca - tca[0], t0=tca[0], X=X, present=count > 0, bright=np.median(np.array(bright), 0), noise=noise, n_roi=int(count.sum()),
                frac=np.where(count > 0, frac / np.maximum(count, 1), np.nan))


def windows(r, bad5, win_s=sbf.WIN_S):
    C = sbf.window_cov(r['X'], r['t'], r['fs'], win_s)
    B = sbf.behaviour(r['name'], len(C), r['t0'], win_s)
    return dict(C=C, present=r['present'], good=good_windows(C, r['present'], bad5, win_s), **B)


def selection(W, cat, win_s=sbf.WIN_S, first_s=None, no_flash=False):
    lo, hi = [(c[2], c[3]) for c in sbf.CATS if c[0] == cat][0]
    s = W['good'].copy()
    if lo is not None: s &= np.isfinite(W['share']) & (W['share'] >= lo) & (W['share'] < hi)
    if first_s is not None: s &= np.arange(len(s)) * win_s < first_s
    if no_flash: s &= ~W['flash']
    return s.astype(float)


def face_matched(WS, ref):
    """all-moving windows weighted so that every recording has the reference's distribution of face-motion levels"""
    sel = {n: selection(W, 'moving') for n, W in WS.items()}
    edges = np.quantile(WS[ref]['face'][sel[ref] > 0], np.linspace(0, 1, 6)); edges[0], edges[-1] = -np.inf, np.inf
    pref = np.histogram(WS[ref]['face'][sel[ref] > 0], edges)[0] / (sel[ref] > 0).sum()
    out = {}
    for n, W in WS.items():
        s = sel[n] > 0; w = np.zeros(len(s))
        if s.any():
            b = np.clip(np.searchsorted(edges, W['face'][s], side='right') - 1, 0, 4); p = np.bincount(b, minlength=5) / s.sum()
            w[s] = pref[b] / p[b]
        out[n] = w
    return out


def verdicts(res, ref, yard):
    """the reading rule of sbf.py, per recording"""
    y = res[yard]['ratio'] if yard else np.nan
    for n, d in res.items():
        d['differs'] = ''
        if n in (ref, yard) or not np.isfinite(d['ratio']) or d['ratio'] <= 0: continue
        outside = d['ratio_lo'] > 1 or d['ratio_hi'] < 1
        beyond = not np.isfinite(y) or abs(math.log(d['ratio'])) > abs(math.log(y))
        d['differs'] = 'yes' if outside and beyond else 'no'
    return res


def table(WS, ref, yard, sels, win_s=sbf.WIN_S, n_boot=sbf.N_BOOT):
    """compare() for the recordings with enough windows; the reference must have enough too"""
    use = {n: W for n, W in WS.items() if (sels[n] > 0).sum() >= sbf.MIN_WIN}
    if ref not in use: return {}
    res = sbf.compare(use, ref, sels, win_s=win_s, n_boot=n_boot)
    return verdicts(res, ref, yard if yard in res else None)


# ------------------------------------------------------------------------------------------------ added after the face-movement result: history, pupil, optics, running
RUN_CATS = [('norun', 'not running', -0.01, 0.2), ('partly', 'partly', 0.2, 0.8), ('run', 'running\n(>= 80 % of window)', 0.8, 1.01)]


def old_cache(name):
    return pickle.load(open(os.path.join(sbf.AX, 'plots', 'rb24_recordings', 'cache', name + '.pkl'), 'rb'))


def paw_per_frame(name, tc):
    """forepaw-strip motion of every camera frame (paw_motion.py), smoothed 0.5 s"""
    v = np.load(paw_motion.cache_path(name)).astype(float); n = min(len(v), len(tc))
    assert abs(len(v) - len(tc)) <= 5, '%s: %d video frames, %d camera times' % (name, len(v), len(tc))
    out = np.full(len(tc), np.nan); out[:n] = v[:n]; out = np.where(np.isfinite(out), out, np.nanmedian(out))
    return ndi.gaussian_filter1d(out, 0.5 / np.median(np.diff(tc)))


def calibrate_paw(recs, WS, log):
    """threshold on paw motion, fitted on 1 s bins of the recordings whose ball the older pipeline accepts (ball > 50 mm/s = running, < 10 = not).  No axon data enter."""
    P, Y, used = [], [], []
    for n in recs:
        R = old_cache(n)
        if not R['loco_ok']: continue
        used.append(sbf.label(n)); tg = R['t'] + R['t_abs0'] - recs[n]['t0']; sp = np.expm1(np.asarray(R['beh']['loco_raw'], float))
        nb = int(min(tg[-1], WS[n]['tc'][-1])); bi = np.searchsorted(tg, np.arange(nb + 1)); ci = np.searchsorted(WS[n]['tc'], np.arange(nb + 1))
        for i in range(nb):
            if bi[i + 1] - bi[i] >= 3 and ci[i + 1] > ci[i] and np.isfinite(sp[bi[i]:bi[i + 1]]).any():
                Y.append(np.nanmean(sp[bi[i]:bi[i + 1]])); P.append(WS[n]['paw'][ci[i]:ci[i + 1]].mean())
    P, Y = np.array(P), np.array(Y); run, rest = P[Y > 50], P[Y < 10]
    cand = np.quantile(P, np.linspace(0.01, 0.99, 197)); acc = [(np.mean(run > c) + np.mean(rest <= c)) / 2 for c in cand]
    thr = float(cand[int(np.argmax(acc))])
    rank = np.argsort(np.argsort(np.r_[run, rest])) + 1; auc = (rank[:len(run)].sum() - len(run) * (len(run) + 1) / 2) / (len(run) * len(rest))
    log('\nRUNNING FROM THE BODY CAMERA (added after the face result): paw-strip motion against the ball in %s' % ', '.join(used))
    log('  %d running and %d not-running 1 s bins: AUC %.3f, balanced accuracy %.2f at threshold %.2f gray levels' % (len(run), len(rest), auc, max(acc), thr))
    return thr, auc


def run_share(W, thr, win_s=sbf.WIN_S):
    out = np.full(len(W['C']), np.nan); fps = 1.0 / np.median(np.diff(W['tc']))
    for w in range(len(out)):
        i0, i1 = np.searchsorted(W['tc'], [w * win_s, (w + 1) * win_s])
        if i1 - i0 >= 0.8 * win_s * fps: out[w] = np.mean(W['paw'][i0:i1] > thr)
    return out


def run_selection(W, cat):
    r = np.nan_to_num(W['run'], nan=-1.0)
    inside = {'norun': r <= 0.2, 'partly': (r > 0.2) & (r < 0.8), 'run': r >= 0.8}[cat]
    return (W['good'] & np.isfinite(W['run']) & inside).astype(float)


def pooled_ratio(WS, a_items, b_items, sel_a, sel_b, n_boot=2000, seed=3):
    """activity of a_items / b_items, each pooled over its recordings (same fibres: covariances averaged over all their windows)"""
    nf = len(WS[a_items[0]]['present']); rng = np.random.default_rng(seed)
    pres = np.logical_and.reduce([WS[n]['present'] for n in a_items + b_items]).astype(float)

    def value(items, sel, fw, draw):
        C = np.concatenate([WS[n]['C'] for n in items])
        w = np.concatenate([sbf.block_weights(sel[n], sbf.WIN_S, rng) if draw else sel[n] for n in items])
        return sbf.activity(C, w, fw * pres)

    n_a, n_b = int(sum(sel_a[n].sum() for n in a_items)), int(sum(sel_b[n].sum() for n in b_items))
    if min(n_a, n_b) < sbf.MIN_WIN: return None
    r0 = value(a_items, sel_a, np.ones(nf), False) / value(b_items, sel_b, np.ones(nf), False)
    boot = []
    for _ in range(n_boot):
        fw = np.bincount(rng.integers(0, nf, nf), minlength=nf).astype(float)
        x, y = value(a_items, sel_a, fw, True), value(b_items, sel_b, fw, True)
        boot.append(x / y if y > 0 else np.nan)
    lo, hi = np.nanpercentile(boot, [2.5, 97.5])
    return dict(ratio=float(r0), lo=float(lo), hi=float(hi), n_a=n_a, n_b=n_b)


def day(name): return name.split('_')[1]


def running_analysis(G, WS, log):
    names = G['members'] + list(G['border'])
    values = {}
    for cat, _, _, _ in RUN_CATS:
        for n in names:
            s = run_selection(WS[n], cat)
            if s.sum() >= sbf.MIN_WIN: values[cat, n] = sbf.compare({n: WS[n]}, n, {n: s}, n_boot=1000)[n]
    ref_day = [n for n in G['members'] if day(n) == day(G['ref'])]
    other = [n for n in names if day(n) > day(G['ref'])]
    run_sel = {n: run_selection(WS[n], 'run') for n in names}; rest_sel = {n: run_selection(WS[n], 'norun') for n in names}
    face_sel = {n: selection(WS[n], 'moving') for n in names}
    pooled = {}
    pooled['within'] = pooled_ratio(WS, ref_day, ref_day, run_sel, rest_sel)
    if other:
        pooled['days_run'] = pooled_ratio(WS, other, ref_day, run_sel, run_sel)
        pooled['days_face'] = pooled_ratio(WS, other, ref_day, face_sel, face_sel)
    for n in names:
        r = WS[n]['run'][WS[n]['good'] & np.isfinite(WS[n]['run'])]
        log('  %s: running in %.0f %% of the time (video)' % (sbf.label(n), 100 * r.mean()))
    for k, text in (('within', '%s: running / not running windows' % sbf.label(G['ref'])[:5]), ('days_run', 'other day / reference day, running windows only'), ('days_face', 'other day / reference day, all face-moving windows')):
        d = pooled.get(k)
        if d: log('  %s: %.2f [%.2f, %.2f]  (%d and %d windows)' % (text, d['ratio'], d['lo'], d['hi'], d['n_a'], d['n_b']))
    return values, pooled


def post_hoc_variants(G, recs, WS):
    """further checks on the face-movement comparison, added after seeing it"""
    names = G['members'] + list(G['border']); out = []
    sel = {}
    for n in names:
        W = WS[n]; sh = W['share']
        before = np.array([i >= 2 and np.isfinite(sh[i - 2:i]).all() and sh[i - 2:i].min() >= 0.95 for i in range(len(sh))])
        sel[n] = selection(W, 'moving') * before
    out.append(('added: moving also in the 40 s before', 'moving', table(WS, G['ref'], G['yard'], sel, n_boot=1000)))
    ref = G['ref']; ms = {n: selection(WS[n], 'moving') * np.isfinite(WS[n]['pupil']) for n in names}
    edges = np.quantile(WS[ref]['pupil'][ms[ref] > 0], np.linspace(0, 1, 5)); edges[0], edges[-1] = -np.inf, np.inf
    pref = np.histogram(WS[ref]['pupil'][ms[ref] > 0], edges)[0] / (ms[ref] > 0).sum(); w = {}
    for n in names:
        s = ms[n] > 0; v = np.zeros(len(s))
        if s.any():
            b = np.clip(np.searchsorted(edges, WS[n]['pupil'][s], side='right') - 1, 0, 3); v[s] = pref[b] / (np.bincount(b, minlength=4) / s.sum())[b]
        w[n] = v
    out.append(('added: matched on pupil size', 'moving', table(WS, G['ref'], G['yard'], w, n_boot=1000)))
    W2 = {}
    for n in names:
        k = 1.0 / np.clip(np.nan_to_num(recs[n]['frac'], nan=1.0), 0.2, None); W2[n] = dict(WS[n]); W2[n]['C'] = WS[n]['C'] * np.outer(k, k)[None]
    for cat in ('all', 'moving'):
        out.append(('added: % of axon-only brightness', cat, table(W2, G['ref'], G['yard'], {n: selection(WS[n], cat) for n in names}, n_boot=1000)))
    out.append(('added: running windows only (video)', 'run', table(WS, G['ref'], G['yard'], {n: run_selection(WS[n], 'run') for n in names}, n_boot=1000)))
    return out


# ------------------------------------------------------------------------------------------------ checks
def spot_traces(name, fs, t0):
    """control spots (hand-picked bright spots that are not axons), processed like the axons; picks with calcium-like transients are left out (as V4)"""
    raw = load_blebs(name)
    if raw is None: return None
    F, Fn = raw
    S = Sess(name, with_rejected=False, verbose=False)
    assert F.shape[1] == len(S.tca), '%s: spot traces and recording differ in length' % name
    _, _, F0 = xc.best_dff_grid(xc.bin_rows(S.tca, F, S.edges), xc.bin_rows(S.tca, Fn, S.edges))
    F0n = np.stack([np.interp(S.tca, S.t, f) for f in F0])
    calcium = xc.signal_like_v3((F - 0.5 * Fn - F0n) / np.maximum(F0n, xc.FLOOR), F - 0.5 * Fn, S.fs)[0]
    dark = sbf.dark_level(name)
    return np.array([sbf.trace(f, fn, fs, dark) for f, fn in zip(F[~calcium], Fn[~calcium])])


def alignment_check(r, W, log):
    """imaging against the older per-recording cache (built independently): same time base and same moving windows?"""
    R = pickle.load(open(os.path.join(sbf.AX, 'plots', 'rb24_recordings', 'cache', r['name'] + '.pkl'), 'rb'))
    tg = R['t'] + R['t_abs0'] - r['t0']; mine = np.interp(tg, r['t'], np.nanmean(r['X'][r['present']], 0)); old = np.asarray(R['P'], float)
    hp = lambda x: x - ndi.uniform_filter1d(np.nan_to_num(x), int(60 / 0.2))
    a, b = hp(mine), hp(np.nan_to_num(old)); lags = np.arange(-25, 26)
    c = [np.corrcoef(a[25:-25], np.roll(b, k)[25:-25])[0, 1] for k in lags]; k = int(np.argmax(c))
    face = np.asarray(R['beh']['face'], float); cut = qc.cut_ln(r['name']); old_share = []
    for w in range(len(W['share'])):
        m = (tg >= w * sbf.WIN_S) & (tg < (w + 1) * sbf.WIN_S) & np.isfinite(face)
        old_share.append(np.mean(face[m] >= cut) if m.any() else np.nan)
    ok = np.isfinite(old_share) & np.isfinite(W['share'])
    rs = np.corrcoef(np.array(old_share)[ok], W['share'][ok])[0, 1]
    log('  %s: mean trace vs old cache r %.2f at lag %+.1f s;  moving share per window vs old face trace r %.2f' % (sbf.label(r['name']), c[k], lags[k] * 0.2, rs))
    return abs(lags[k] * 0.2) <= 1.0


def checks(prep, G, recs, WS, bad, log):
    passed = True
    log('ALIGNMENT (same clock for imaging and behaviour)')
    for n in recs: passed &= alignment_check(recs[n], WS[n], log)

    log('\nDARKENING: half the photons with the matching extra noise; the activity must change by less than %.0f %%' % (100 * sbf.DARK_TOL))
    rng = np.random.default_rng(5)
    for n in [G['ref']] + [m for m in G['members'] if m != G['ref'] and m != G['yard']]:
        d = load(prep, n, dim=0.5, rng=rng); W = windows(d, bad[n])
        w, fw = selection(WS[n], 'all'), recs[n]['present'].astype(float)
        a, b = sbf.activity(WS[n]['C'], w, fw), sbf.activity(W['C'], w, fw)
        log('  %s: %.3f -> %.3f %%  (ratio %.3f; frame noise / brightness %.1f -> %.1f %%)' % (sbf.label(n), a, b, b / a, np.median(recs[n]['noise']), np.median(d['noise'])))
        passed &= abs(b / a - 1) < sbf.DARK_TOL

    log('\nCONTROL SPOTS (not axons): shared fluctuation must be at most %.2f of the axons\'' % sbf.SPOT_MAX)
    spots = {}
    for n in recs:
        B = spot_traces(n, recs[n]['fs'], recs[n]['t0'])
        if B is None: log('  %s: no spots picked' % sbf.label(n)); continue
        C = sbf.window_cov(B, recs[n]['t'], recs[n]['fs'])
        spots[n] = dict(C=C, present=np.ones(len(B), bool), n=len(B))
        a = sbf.activity(WS[n]['C'], selection(WS[n], 'all'), recs[n]['present'].astype(float))
        b = sbf.activity(C, selection(WS[n], 'all'), np.ones(len(B)))
        log('  %s: %d spots %.3f %%, axons %.3f %%  (ratio %.2f)' % (sbf.label(n), len(B), b, a, b / a))
        passed &= b / a <= sbf.SPOT_MAX

    log('\nDATABASE slow_rise_pct (all accepted ROIs, 5-min windows) next to the new whole-recording value (shared axons, 20 s windows)')
    for n in recs:
        log('  %s: database %s   new %.2f' % (sbf.label(n), SS.sessions_table()[n]['slow_rise_pct'], sbf.activity(WS[n]['C'], selection(WS[n], 'all'), recs[n]['present'].astype(float))))
    return passed, spots


# ------------------------------------------------------------------------------------------------ figure
def spans(bad5, minutes):
    return [(5 * w, minutes if w == len(bad5) - 1 else 5 * (w + 1)) for w in np.flatnonzero(bad5)]


def binned(t, x, step, how=np.nanmean):
    n = int(t[-1] // step) + 1; e = np.searchsorted(t, step * np.arange(n + 1)); out = np.full(n, np.nan)
    for i in range(n):
        v = x[e[i]:e[i + 1]]
        if len(v) and np.isfinite(v).any(): out[i] = how(v)
    return (np.arange(n) + 0.5) * step / 60.0, out


PLANNED = ('10 s windows', '60 s windows', 'first 20 min only', 'no flash / loom windows', 'matched on face-motion level')
STATE_TEXT = {'moving': 'when moving throughout', 'mostly': 'when mostly moving', 'still': 'when often still'}


def findings(G, res, rows, WS):
    """members that differ under the reading rule of sbf.py, and in how many of the planned checks that still holds"""
    out = []
    for cat in STATE_TEXT:
        for n, d in res.get(cat, {}).items():
            if n not in G['members'] or n in (G['ref'], G['yard']) or d['differs'] != 'yes': continue
            v = [r for r in rows if r[0] in PLANNED and r[1] == cat and r[2] == sbf.label(n)]
            gap = float(WS[n]['share'][selection(WS[n], cat) > 0].mean() - WS[G['ref']]['share'][selection(WS[G['ref']], cat) > 0].mean())
            out.append(dict(name=n, cat=cat, ratio=d['ratio'], lo=d['ratio_lo'], hi=d['ratio_hi'], holds=sum(r[8] == 'yes' for r in v), of=len(v), gap=gap))
    return sorted(out, key=lambda f: -(f['holds'] / max(f['of'], 1)))


def headline(G, res, rows, WS):
    F = findings(G, res, rows, WS)
    if not F: return 'Same face movement, same activity?  Yes: no recording differs from %s beyond the same-day repeat' % sbf.label(G['ref']), ''
    say = lambda f: '%s is %.2fx %s (%d of %d checks%s)' % (sbf.label(f['name']), f['ratio'], STATE_TEXT[f['cat']], f['holds'], f['of'], '; but it was stiller in those windows' if f['gap'] < -0.15 else '')
    solid = [f for f in F if f['of'] and f['holds'] / f['of'] >= 0.75]; weak = [f for f in F if f not in solid]
    first = 'Same face movement, same activity?  ' + ('No: ' + '; '.join(say(f) for f in solid) if solid else 'No firm difference')
    return first, ('Weaker: ' + ';  '.join(say(f) for f in weak) if weak else '')


def figure(gkey, G, prep, recs, WS, bad, res, spot_res, rows_s, run_values, spot_run, pooled, auc, path):
    names = G['members'] + list(G['border'])
    tmax = max(recs[n]['t'][-1] for n in names) / 60.0
    traces = {n: binned(recs[n]['t'], np.nanmean(recs[n]['X'][recs[n]['present']], 0), 0.5) for n in names}
    ylim = np.nanpercentile(np.concatenate([v for _, v in traces.values()]), [0.3, 99.7]) * np.array([1.1, 1.25])
    pups = {n: binned(WS[n]['tc'], WS[n]['pup'], 4.0, np.nanmedian) for n in names}
    pmax = np.nanmax(np.concatenate([v for _, v in pups.values()])) * 1.05          # no clipping: a clipped trace looks like a tracking fault
    bmax = max(recs[n]['bright'].max() for n in names) * 1.05
    nrow = len(names); top_h, test_h = 2.3 * nrow, 5.0; H = top_h + test_h + 1.9
    fig = plt.figure(figsize=(18, H))
    outer = fig.add_gridspec(2, 1, height_ratios=[top_h, test_h], hspace=1.35 / ((top_h + test_h) / 2), left=0.012, right=0.992, top=1 - 0.8 / H, bottom=0.95 / H)
    rows = outer[0].subgridspec(nrow, 3, width_ratios=[2.7, 1.9, 11.0], hspace=0.42, wspace=0.14)
    for i, n in enumerate(names):
        r, W = recs[n], WS[n]; col = STYLE[sbf.short(n)][0]
        a = fig.add_subplot(rows[i, 0]); img = prep['img'][n]
        lo, hi = np.nanpercentile(img, [8, 99.6])
        a.imshow(img, cmap='gray', vmin=lo, vmax=hi, interpolation='nearest', extent=(prep['box'][2] * 0.25, prep['box'][3] * 0.25, prep['box'][1] * 0.25, prep['box'][0] * 0.25))
        for _, ci, cj, m in prep['outl'][n]:
            Z = np.zeros((len(ci) + 2, len(cj) + 2)); Z[1:-1, 1:-1] = m
            a.contour(np.r_[cj[0] - 1, cj, cj[-1] + 1] * 0.25, np.r_[ci[0] - 1, ci, ci[-1] + 1] * 0.25, Z, levels=[0.5], colors=['#00e0c0'], linewidths=0.45, alpha=0.8)
        a.set_xlim(prep['box'][2] * 0.25, prep['box'][3] * 0.25); a.set_ylim(prep['box'][1] * 0.25, prep['box'][0] * 0.25); a.axis('off')
        still = 100 * (1 - np.average(W['share'][W['good'] & np.isfinite(W['share'])]))
        running = 100 * np.average(W['run'][W['good'] & np.isfinite(W['run'])])
        a.set_title('%s  %s' % (sbf.label(n), sbf.TASK[sbf.short(n)]), fontsize=9.5, fontweight='bold', color=col, loc='left')
        b = fig.add_subplot(rows[i, 1])
        for x0, x1 in spans(bad[n], r['t'][-1] / 60): b.axvspan(x0, x1, color=BAD_C, lw=0)
        b.plot((np.arange(len(r['bright'])) + 0.5) * 0.5, r['bright'], color=INK, lw=1.2)
        b.set_xlim(0, tmax); b.set_ylim(0, bmax); b.tick_params(labelsize=7, colors=INK2); [b.spines[s].set_visible(False) for s in ('top', 'right')]
        b.set_title('noise %.0f %% -> %.0f %%' % (r['noise'][0], r['noise'][-1]), fontsize=8, color=INK2, loc='left')
        if i == 0: b.set_ylabel('brightness\n(counts)', fontsize=7.5, color=INK2)
        sub = rows[i, 2].subgridspec(4, 1, height_ratios=[3.0, 0.42, 0.42, 1.0], hspace=0.08)
        c = fig.add_subplot(sub[0]); s = fig.add_subplot(sub[1], sharex=c); q = fig.add_subplot(sub[2], sharex=c); p = fig.add_subplot(sub[3], sharex=c)
        for ax_ in (c, s, q, p):
            for x0, x1 in spans(bad[n], r['t'][-1] / 60): ax_.axvspan(x0, x1, color=BAD_C, lw=0)
            [ax_.spines[k].set_visible(False) for k in ('top', 'right', 'bottom')]; ax_.tick_params(labelsize=7, colors=INK2)
        c.plot(*traces[n], color=INK, lw=0.5); c.set_ylim(*ylim); c.set_xlim(0, tmax); plt.setp(c.get_xticklabels(), visible=False); c.tick_params(axis='x', length=0)
        extra = '  ·  %s (%d of %d fibres)' % (G['border'][n], r['present'].sum(), len(r['present'])) if n in G['border'] else ''
        c.set_title('face still %.0f %% of the time  ·  running %.0f %%  ·  %.0f min%s' % (still, running, r['t'][-1] / 60, extra), fontsize=8.5, color=INK2, loc='left')
        for ax_, share_of, colour, text in ((s, 1.0 - W['moving'].astype(float), STILL_C, 'still'), (q, W['running'].astype(float), RUN_C, 'running')):
            tm, v = binned(W['tc'], share_of, 4.0)
            ax_.fill_between(tm, 0, v, step='mid', color=colour, lw=0); ax_.set_ylim(0, 1); ax_.set_yticks([]); ax_.spines['left'].set_visible(False)
            plt.setp(ax_.get_xticklabels(), visible=False); ax_.tick_params(axis='x', length=0)
            if i == 0: ax_.set_ylabel(text, fontsize=7.5, color=colour, rotation=0, ha='right', va='center')
        p.plot(*pups[n], color='#7a5ea8', lw=0.7); p.set_ylim(0, pmax); p.set_yticks([0, 2000]); p.spines['bottom'].set_visible(True)
        if i == 0: c.set_ylabel('axons (%)', fontsize=7.5, color=INK2); p.set_ylabel('pupil', fontsize=7.5, color='#7a5ea8')
        if i == nrow - 1: p.set_xlabel('minutes', fontsize=8, color=INK2)
        else: plt.setp(p.get_xticklabels(), visible=False)

    # ---- the test
    test = outer[1].subgridspec(1, 4, width_ratios=[0.03, 1.0, 1.0, 0.82], wspace=0.17)
    a, b, c = fig.add_subplot(test[1]), fig.add_subplot(test[2]), fig.add_subplot(test[3])
    off = np.linspace(-0.3, 0.3, len(names))

    def dot(ax_, x, n, v, lo, hi):
        col, mk = STYLE[sbf.short(n)]
        if not np.isfinite(v): return
        ax_.plot([x] * 2, [lo, hi], color=col, lw=1.4, zorder=2)
        ax_.plot(x, v, mk, ms=7.5, mfc=col if n in G['members'] else 'white', mec=col, mew=1.4, zorder=3)

    for k, (cat, text, _, _) in enumerate(sbf.CATS):
        y = res.get(cat, {}).get(G['yard'], {}).get('ratio', np.nan) if G['yard'] else np.nan
        if np.isfinite(y) and y > 0:
            h = abs(math.log(y)); b.fill_between([k - 0.42, k + 0.42], math.exp(-h), math.exp(h), color='#d9d9d9', lw=0, zorder=0)
        for j, n in enumerate(names):
            d = res.get(cat, {}).get(n)
            if d is None: continue
            dot(a, k + off[j], n, d['value'], d['lo'], d['hi'])
            if n != G['ref']: dot(b, k + off[j], n, d['ratio'], d['ratio_lo'], d['ratio_hi'])
            sp = spot_res.get(cat, {}).get(n)
            if sp is not None: a.plot(k + off[j], sp, 'x', ms=6, color=STYLE[sbf.short(n)][0], mew=1.2, zorder=3)
    for k, (cat, _, _, _) in enumerate(RUN_CATS):
        for j, n in enumerate(names):
            d = run_values.get((cat, n))
            if d: dot(c, k + off[j], n, d['value'], d['lo'], d['hi'])
            if (cat, n) in spot_run: c.plot(k + off[j], spot_run[cat, n], 'x', ms=6, color=STYLE[sbf.short(n)][0], mew=1.2, zorder=3)
    for ax_, cats in ((a, sbf.CATS), (b, sbf.CATS), (c, RUN_CATS)):
        ax_.set_xticks(range(len(cats))); ax_.set_xticklabels([q[1] for q in cats], fontsize=8.5); ax_.set_xlim(-0.5, len(cats) - 0.5)
        [ax_.spines[q].set_visible(False) for q in ('top', 'right')]; ax_.tick_params(labelsize=8, colors=INK2); ax_.yaxis.grid(True, color=GRID_C, lw=0.7); ax_.set_axisbelow(True)
    ylo = min(a.get_ylim()[0], c.get_ylim()[0]); yhi = max(a.get_ylim()[1], c.get_ylim()[1]); a.set_ylim(ylo, yhi); c.set_ylim(ylo, yhi)
    for ax_ in (a, c): ax_.axhline(0, color=INK2, lw=0.8)
    a.set_ylabel('shared activity (% of brightness)', fontsize=9)
    a.set_title('How active were the shared axons?   (x = control spots)', fontsize=9.5, loc='left')
    b.axhline(1, color=INK, lw=0.8); b.set_yscale('log'); b.set_ylabel('ratio to %s' % sbf.label(G['ref']), fontsize=9)
    lims = b.get_ylim(); ticks = [v for v in (0.25, 0.35, 0.5, 0.7, 1.0, 1.4, 2.0, 2.8) if lims[0] <= v <= lims[1]]
    b.set_yticks(ticks); b.set_yticklabels(['%g' % v for v in ticks]); b.minorticks_off()
    b.set_title('Relative to %s   (grey = spread of the same-day repeat)' % sbf.label(G['ref']), fontsize=9.5, loc='left')
    c.set_title('Same values, split by running (body camera)', fontsize=9.5, loc='left')
    handles = [plt.Line2D([], [], marker=STYLE[sbf.short(n)][1], ls='', mfc=STYLE[sbf.short(n)][0] if n in G['members'] else 'white', mec=STYLE[sbf.short(n)][0], mew=1.4, ms=7.5,
                          label='%s%s' % (sbf.label(n), ' (reference)' if n == G['ref'] else ' (same-day repeat)' if n == G['yard'] else ' (borderline)' if n in G['border'] else '')) for n in names]
    fig.legend(handles=handles, loc='lower center', ncol=len(names), fontsize=8.5, frameon=False, bbox_to_anchor=(0.5, 0.05 / H))

    def above(ax_, text, pts, size, bold=True, colour=INK):
        ax_.annotate(text, xy=(0, 1), xycoords='axes fraction', xytext=(0, pts), textcoords='offset points', fontsize=size, fontweight='bold' if bold else 'normal', color=colour, annotation_clip=False)

    first, second = headline(G, res, rows_s, WS)
    above(a, 'PLANNED TEST', 54, 8.5, False, INK2); above(a, first, 36, 11.5); above(a, second, 21, 8.5, False, INK2)
    above(c, 'ADDED AFTER SEEING THE PLANNED TEST', 54, 8.5, False, INK2)
    w, d = pooled.get('within'), pooled.get('days_run')
    if w: above(c, 'On 11-05, running goes with %.2fx the activity' % w['ratio'], 36, 11.5)
    odd = ['%s = %sx' % (sbf.label(n)[:5], r[5][:4]) for n in G['border'] for r in rows_s if r[0] == 'added: running windows only (video)' and r[2] == sbf.label(n) and r[8] == 'yes' and float(r[5]) > 1]
    if d: above(c, 'Both running: 11-06 %.2fx [%.2f, %.2f]%s' % (d['ratio'], d['lo'], d['hi'], ',  but ' + ', '.join(odd) if odd else ''), 21, 8.5, False, INK2)
    fig.suptitle('%s: one field, %d shared axons on %d fibres.  Does activity follow what the mouse was doing?' % (G['title'], len(prep['axons']), len({q['fibre'] for q in prep['axons']})),
                 fontsize=13, fontweight='bold', color=INK, x=0.012, ha='left', y=1 - 0.12 / H)
    fig.text(0.012, 1 - 0.47 / H, 'Left: max projection (each scaled to itself) with the shared axons.  Middle: raw brightness (bleaching, water).  Right: mean of the shared axons, same scales for all, with face still (orange), '
             'running seen by the body camera (blue) and pupil area.  Grey stretches are left out (plane drifted).', fontsize=8.5, color=INK2)
    fig.savefig(path, dpi=115); plt.close(fig); print('written', path)


# ------------------------------------------------------------------------------------------------ run
def run(gkey, force=False):
    G = sbf.GROUPS[gkey]; sbf.register(gkey)
    prep = pickle.load(open(os.path.join(sbf.CACHE, gkey + '_prep.pkl'), 'rb'))
    names = G['members'] + list(G['border'])
    bad = {n: excluded_5min(prep['drift'][n]) for n in names}
    lines = []

    def log(s): print(s, flush=True); lines.append(s)

    recs = {n: load(prep, n) for n in names}
    WS = {n: windows(recs[n], bad[n]) for n in names}
    log('left out (plane drift / sudden darkening): ' + '; '.join('%s %s' % (sbf.label(n), ', '.join('%d-%d min' % s for s in spans(bad[n], recs[n]['t'][-1] / 60))) for n in names if bad[n].any()))
    passed, spots = checks(prep, G, recs, WS, bad, log)
    log('\nALL CHECKS PASSED' if passed else '\nA CHECK FAILED')
    open(os.path.join(sbf.OUT, gkey + '_checks.txt'), 'w').write('\n'.join(lines) + '\n')
    if not passed and not force: print('no figure made (--force to override)'); return

    # ---- main result
    res, spot_res = {}, {}
    for cat, _, _, _ in sbf.CATS:
        sels = {n: selection(WS[n], cat) for n in names}
        res[cat] = table(WS, G['ref'], G['yard'], sels)
        spot_res[cat] = {n: sbf.activity(S['C'], sels[n], np.ones(S['n'])) for n, S in spots.items() if (sels[n] > 0).sum() >= sbf.MIN_WIN}
    with open(os.path.join(sbf.OUT, gkey + '_activity.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['recording', 'role', 'state', 'windows', 'activity_pct', 'lo', 'hi', 'ratio_to_ref', 'ratio_lo', 'ratio_hi', 'differs', 'control_spots_pct', 'fibres'])
        for cat, _, _, _ in sbf.CATS:
            for n in names:
                role = 'reference' if n == G['ref'] else 'same-day repeat' if n == G['yard'] else 'borderline' if n in G['border'] else 'member'
                d = res[cat].get(n); nw = int(selection(WS[n], cat).sum())
                if d is None: w.writerow([sbf.label(n), role, cat, nw] + [''] * 7 + ['', int(recs[n]['present'].sum())]); continue
                sp = spot_res[cat].get(n)
                w.writerow([sbf.label(n), role, cat, nw] + ['%.3f' % d[k] for k in ('value', 'lo', 'hi', 'ratio', 'ratio_lo', 'ratio_hi')] + [d['differs'], '' if sp is None else '%.3f' % sp, int(recs[n]['present'].sum())])
    for cat, _, _, _ in sbf.CATS:
        print('--', cat)
        for n, d in res[cat].items():
            print('   %s  windows %3d  %.2f %% [%.2f, %.2f]  ratio %.2f [%.2f, %.2f]  %s' % (sbf.label(n), d['n_win'], d['value'], d['lo'], d['hi'], d['ratio'], d['ratio_lo'], d['ratio_hi'], d['differs']))

    # ---- sensitivity
    rows = []

    def add(variant, cat, tb):
        for n, d in tb.items():
            if n == G['ref']: continue
            rows.append([variant, cat, sbf.label(n), d['n_win'], '%.3f' % d['value'], '%.3f' % d['ratio'], '%.3f' % d['ratio_lo'], '%.3f' % d['ratio_hi'], d['differs']])

    for cat in ('all', 'moving', 'mostly', 'still'): add('main (20 s)', cat, res[cat])
    for ws in (10.0, 60.0):
        W2 = {n: windows(recs[n], bad[n], ws) for n in names}
        for cat in ('all', 'moving', 'mostly', 'still'):
            add('%d s windows' % ws, cat, table(W2, G['ref'], G['yard'], {n: selection(W2[n], cat, ws) for n in names}, win_s=ws, n_boot=500))
    for cat in ('all', 'moving', 'mostly', 'still'):
        add('first 20 min only', cat, table(WS, G['ref'], G['yard'], {n: selection(WS[n], cat, first_s=1200.0) for n in names}, n_boot=500))
        add('no flash / loom windows', cat, table(WS, G['ref'], G['yard'], {n: selection(WS[n], cat, no_flash=True) for n in names}, n_boot=500))
    add('matched on face-motion level', 'moving', table(WS, G['ref'], G['yard'], face_matched(WS, G['ref']), n_boot=500))

    # ---- added after the result above
    for n in names: WS[n]['paw'] = paw_per_frame(n, WS[n]['tc'])
    thr, auc = calibrate_paw(recs, WS, log)
    for n in names: WS[n]['run'] = run_share(WS[n], thr)
    for n in names: WS[n]['running'] = WS[n]['paw'] > thr
    run_values, pooled = running_analysis(G, WS, log)
    spot_run = {}
    for n, S in spots.items():
        for cat, _, _, _ in RUN_CATS:
            sel = run_selection(WS[n], cat)
            if sel.sum() >= sbf.MIN_WIN: spot_run[cat, n] = sbf.activity(S['C'], sel, np.ones(S['n']))
    log('  control spots by running state: ' + ';  '.join('%s %s %.2f %%' % (sbf.label(n), c, v) for (c, n), v in spot_run.items()))
    for variant, cat, tb in post_hoc_variants(G, recs, WS): add(variant, cat, tb)
    open(os.path.join(sbf.OUT, gkey + '_checks.txt'), 'w').write('\n'.join(lines) + '\n')
    with open(os.path.join(sbf.OUT, gkey + '_sensitivity.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['variant', 'state', 'recording', 'windows', 'activity_pct', 'ratio_to_ref', 'ratio_lo', 'ratio_hi', 'differs']); w.writerows(rows)
    with open(os.path.join(sbf.OUT, gkey + '_running.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['recording', 'running_state', 'windows', 'activity_pct', 'lo', 'hi'])
        for (cat, n), d in run_values.items(): w.writerow([sbf.label(n), cat, d['n_win'], '%.3f' % d['value'], '%.3f' % d['lo'], '%.3f' % d['hi']])

    pickle.dump(dict(res=res, spot_res=spot_res, rows=rows, run_values=run_values, pooled=pooled, paw_thr=thr, paw_auc=auc), open(os.path.join(sbf.CACHE, gkey + '_results.pkl'), 'wb'))
    figure(gkey, G, prep, recs, WS, bad, res, spot_res, rows, run_values, spot_run, pooled, auc, os.path.join(sbf.OUT, gkey + '_state.png'))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('group', nargs='?', default='A'); ap.add_argument('--force', action='store_true'); args = ap.parse_args()
    run(args.group, args.force)
