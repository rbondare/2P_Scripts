"""Activity around four lick / trial classes of the lick task, per recording, raw and movement-matched (RB22 / RB23 / RB24).   usage: python lick_classes.py [session ...]   (default: all of SESSIONS; 4 processes)

CLASSES (user's choice 2026-11-19 'wait vs grey break', 'square onset for both + hit also on first lick'):
  spont      lick bout in the pre-square WAIT, more than 3 s before the end of that wait (task_deep_dive class wait_early; a bout = >= 3 licks, gaps < 0.5 s; onset of the bout)
  grey       lick bout in the long GREY BREAKS between the sub-sessions and in the tail after the last trial, >= 20 s after the break began (the first seconds still hold post-trial licking);
             nothing is rewarded in a break
  hit        square trials with a lick 0.1 - 3 s after the onset: aligned to the square ONSET (hit_on) and to the first lick of the window (hit_lick)
  miss       square trials without a lick in that window: aligned to the square onset
  (level 1 / 2: the reward comes at the onset (+ RewardDelay) whether or not the mouse licks, so a miss still gets a free pump; level 3: no lick, no pump.  freepump_miss = share of misses with a pump
             that does not depend on licking, rew_kind 1 / 2.)

RAW      mean +- SEM of the population signal (30 s high-passed best dF/F of the signal-like ROIs, baseline -3..-0.5 s per event) and of face / jaw / whisking / pupil / lick rate, -5 .. +10 s.
MATCHED  engine of cross_session/matched_behaviour.py (as task_deep_dive): every event window (0-3 s after the event; hit / miss / first lick also 3-8 s) is paired with 2 control windows of the SAME
         session with the same face / whisking / jaw / lick rate (/ ball) in the window and the same pupil state before it; controls = a 1 s grid of the session excluding every window that touches
         [-3, +12] s around a square onset (and [-3, +8] s around an event of the class itself).  The licking windows of the pool are other lick bouts, so a lick class is compared with equally
         vigorous licking.  Estimate 'matched' = mean(event - matched controls); null = whole design circularly shifted (the full pipeline re-run); benchmark = surrogate axon traces built from the
         behaviour only.  Same for the noise-like ROIs (control population, numbers only).
CHECKS   jaw / face motion triggered on ALL lick bouts (the lick clock: the jaw must peak at lag ~0), rig lick counts vs the lick log (Task.check_segments), events per class.
"""
import sys, os, glob, pickle, time, zlib, warnings, numpy as np
warnings.filterwarnings('ignore', category=RuntimeWarning)
HERE = os.path.dirname(os.path.abspath(__file__)); AX = os.path.dirname(HERE)
for p in (os.path.join(AX, 'rb24_recordings'), os.path.join(AX, 'task_deep_dive'), os.path.join(AX, 'cross_session'), os.path.join(AX, 'paper_figures')):
    if p not in sys.path: sys.path.insert(0, p)
import rb24_common as rc                     # crops partial sessions in xc.load_xs, DB meta
import xs_common as xc
import dd_common as dd
import dd_matched as dm
import matched_behaviour as mb
from xs_common import DT

OUT = os.path.join(AX, 'plots', 'lick_classes'); CACHE = os.path.join(OUT, 'cache'); os.makedirs(CACHE, exist_ok=True)
CACHE_ROOT = r'C:\Users\rbondarenko\2P_cache'
XS_DIRS = [os.path.join(CACHE_ROOT, 'xs_lick'), rc.XS_RB24, os.path.join(CACHE_ROOT, 'xs')]
TASK_DIRS = [os.path.join(CACHE_ROOT, 'xs_lick'), rc.XS_V2, os.path.join(CACHE_ROOT, 'xs_rb24_task'), os.path.join(CACHE_ROOT, 'xs')]
SESSIONS = ['AnimalRB22_261028_1539', 'AnimalRB22_261029_1516',
            'AnimalRB23_261028_1714', 'AnimalRB23_261029_1704', 'AnimalRB23_261030_1546', 'AnimalRB23_261112_1746',
            'AnimalRB24_261029_1752', 'AnimalRB24_261030_1744', 'AnimalRB24_261104_1540', 'AnimalRB24_261105_1423', 'AnimalRB24_261105_1520', 'AnimalRB24_261106_1317', 'AnimalRB24_261109_1506',
            'AnimalRB24_261111_1452', 'AnimalRB24_261111_1626', 'AnimalRB24_261028_1826']
CLASSES = ['spont', 'grey', 'hit_on', 'hit_lick', 'miss_on']
TAU = np.arange(-5.0, 10.0 + DT / 2, DT)
GREY_MIN_S = 20.0
MIN_EV = 8


def animal(nm): return nm.replace('Animal', '')[:4]
def short(nm): a, d, t = nm.replace('Animal', '').split('_'); return '%s %s-%s %s' % (a, d[2:4], d[4:6], t)


def find(dirs, fn):
    for d in dirs:
        f = os.path.join(d, fn)
        if os.path.exists(f): return d
    return None


def setup(name):
    xd = find(XS_DIRS, name + '_xs.mat'); td = find(TASK_DIRS, name + '_task.mat')
    if xd is None or td is None: raise FileNotFoundError('%s: xs %s task %s' % (name, xd, td))
    xc.XS_DIR = xd; dd.XS_V2 = td
    return xd, td


def first_lick_times(T):
    out = np.full(T.n, np.nan)
    for t in range(T.n):
        rel = T.lick - T.on[t]; m = (T.lick_tr == t + 1) & (rel >= T.lw[0]) & (rel < T.lw[1])
        if m.any(): out[t] = T.lick[m].min()
    return out


def class_events(T, R):
    """event times (2P clock, s) per class"""
    ev = {}
    ev['spont'] = T.bouts('wait_early')
    b = np.concatenate([T.bouts('brk'), T.bouts('tail')]) if (len(T.bouts('brk')) + len(T.bouts('tail'))) else np.zeros(0)
    if len(b):
        j = T.in_break(b); ok = j >= 0; b, j = b[ok], j[ok]; since = b - np.array([T.brk[k]['t0'] for k in j]); b = b[since >= GREY_MIN_S]
    ev['grey'] = np.sort(b)
    fl = first_lick_times(T); hit = np.isfinite(fl)
    # the task table's own hit flag must agree with 'a lick in the window'
    ev['hit_on'] = T.on[hit]; ev['hit_lick'] = fl[hit]; ev['miss_on'] = T.on[~hit]
    return ev, hit, fl


def aligned(series, idx, tau_bins):
    ii = idx[:, None] + tau_bins[None, :]; o = np.full(ii.shape, np.nan, np.float32); v = (ii >= 0) & (ii < len(series)); o[v] = series[ii[v]]; return o


def analyse(name, n_null=200, n_sur=40, force=False):
    outf = os.path.join(CACHE, name + '.pkl')
    if os.path.exists(outf) and not force: return pickle.load(open(outf, 'rb'))
    t0 = time.time(); xd, td = setup(name)
    R, T = dm.make_rec(name); S = R.S
    res = dict(name=name, meta=rc.meta(name), xs_dir=xd, task_dir=td, error=None)
    try:
        ev, hit, fl = class_events(T, R)
        tau_b = np.round(TAU / DT).astype(int); bsel = (TAU >= -3) & (TAU <= -0.5)
        res.update(n_trials=int(T.n), n_hit=int(hit.sum()), n_hit_script=int(T.hit.sum()), n_sig=R.n_sig, n_roi=S.nroi, dur_min=S.dur / 60, fs=S.fs, names=list(R.names), level_counts={int(k): int((T.lvl == k).sum()) for k in np.unique(T.lvl)},
                   pump_miss=float(np.mean(T.rew_kind[~hit] != 0)) if (~hit).any() else np.nan, freepump_miss=float(np.mean(np.isin(T.rew_kind[~hit], (1, 2)))) if (~hit).any() else np.nan, rew_kinds={int(k): int((T.rew_kind == k).sum()) for k in np.unique(T.rew_kind)}, rdel=T.rdel,
                   seg_check=T.check_segments(), n_breaks=len(T.brk), counts={c: int(len(ev[c])) for c in CLASSES}, bout_counts=T.bout_class_counts, t0=float(R.e0), dur_s=float(S.dur))
        # ---------------------------------------------------------------- raw aligned traces
        ser = {'P': R.P}
        if S.noise.sum() >= 3: ser['ctl'] = (lambda x: x - xc.nsmooth(x, R.par['hp_s'] / DT))(S.population('noise'))
        for b in ('face', 'jaw', 'whisk', 'pupil', 'loco'):
            if b in R.beh: ser[b] = R.beh[b]
        if 'lick' in S.beh: ser['lick_rate'] = xc.nsmooth(S.beh['lick'], 1.0 / DT)
        res['raw'] = {}
        for c in CLASSES:
            bins = dm.tb(R, ev[c]); bins = bins[(bins >= 50) & (bins < R.nb - 80)]
            d = dict(n=int(len(bins)), tau=TAU)
            for k, v in ser.items():
                M = aligned(v, bins, tau_b)
                if k in ('P', 'ctl'): M = M - np.nanmean(M[:, bsel], 1, keepdims=True)
                d[k] = M.mean(0) if len(M) == 0 else np.nanmean(M, 0)
                d[k + '_sem'] = (np.nanstd(M, 0) / np.sqrt(np.maximum(np.isfinite(M).sum(0), 1))) if len(M) else np.full(len(TAU), np.nan)
                if k == 'P': d['P_trials'] = M.astype(np.float16)
            res['raw'][c] = d
        # ---------------------------------------------------------------- lick-clock check: jaw / face triggered on ALL lick bouts
        bb = dm.tb(R, T.bout_on); bb = bb[(bb >= 20) & (bb < R.nb - 20)]; tl = np.arange(-10, 11); lta = {}
        for k in ('jaw', 'face', 'P'):
            if k in ser and len(bb): M = aligned(ser[k], bb, tl); lta[k] = np.nanmean(M, 0)
        res['lta'] = dict(tau=tl * DT, n=int(len(bb)), **lta)
        # ---------------------------------------------------------------- matched contrasts
        g0, g1 = [int(round(g / DT)) for g in R.par['guard']]; lg0, lg1 = [int(round(g / DT)) for g in R.par['lick_guard']]
        cons = []
        for c in CLASSES:
            bins = dm.tb(R, ev[c])
            if len(bins) < MIN_EV: continue
            block = [(R.allon, g0, g1)] + ([(bins, lg0, lg1)] if c in ('spont', 'grey') else [])
            specs = [('', (0.0, 3.0))] + ([('late_', (3.0, 8.0))] if c in ('hit_on', 'hit_lick', 'miss_on') else [])
            for tag, spec in specs: cons.append(dict(key=tag + c, cls=c, kind='vs_pool', spec=spec, focal=bins, blockers=block))
        hp = lambda x: x - xc.nsmooth(x, R.par['hp_s'] / DT); outs = {'P': R.P}
        if S.noise.sum() >= 3: outs['control'] = hp(S.population('noise'))
        res['matched'] = {}
        for on, y in outs.items():
            R.set_outcome(y); R.par['n_sur'] = n_sur if on == 'P' else 0; res['matched'][on] = {}
            for c in cons:
                rng = np.random.default_rng(zlib.crc32((name + on + c['key']).encode()))
                try: rr = mb.run_contrast(R, c, n_null, rng, with_extras=(on == 'P'))
                except Exception as e: rr = dict(key=c['key'], note='failed: %s' % e, n_events=len(c['focal']))
                keep = {k: rr[k] for k in ('key', 'kind', 'spec', 'n_events', 'n_focal', 'n_matched', 'n_ref', 'note', 'stats', 'stats_sim', 'traces', 'tau', 'roi_frac_pos', 'n_dropped_unmatched') if k in rr}
                o = rr.get('obs')
                if o: keep['obs'] = {k: (float(o[k]) if np.ndim(o[k]) == 0 else None) for k in ('naive', 'reg', 'matched', 'adj', 'n_focal', 'n_matched', 'n_ref') if k in o}; keep['smd_before'] = o.get('smd_before'); keep['smd_after'] = o.get('smd_after')
                res['matched'][on][c['key']] = keep
        res['feature_names'] = list(R.names)
    except Exception as e:
        import traceback; traceback.print_exc(); res['error'] = '%s: %s' % (type(e).__name__, e)
    res['seconds'] = time.time() - t0
    pickle.dump(res, open(outf, 'wb'))
    print('%s done in %.0f s%s | counts %s' % (name, res['seconds'], '' if res['error'] is None else ' ERROR ' + res['error'], res.get('counts')), flush=True)
    return res


if __name__ == '__main__':
    import concurrent.futures as cf
    names = [a for a in sys.argv[1:] if not a.startswith('--')] or SESSIONS; force = '--force' in sys.argv
    if len(names) == 1: analyse(names[0], force=force)
    else:
        with cf.ProcessPoolExecutor(max_workers=int(os.environ.get('NW', 4))) as ex:
            for f in [ex.submit(analyse, n, 200, 40, force) for n in names]:
                try: f.result()
                except Exception as e: print('FAILED', e)
    print('LICK_DONE')
