"""Saccade-like eye movements and LC axons in the SC: is there locking that is NOT just the movement that accompanies saccades?
usage: python lc_saccade.py [session ...] [--force]      -> cache/sacc_<session>.pkl      figure: lc_fig_C.py

Saccade onsets = event_triggered.detect_saccades (eye displacement > 4 deg in 100 ms, blinks / bad pupil frames excluded, refractory 0.5 s, 'detection-limited').
Every saccade window is paired (Hungarian, caliper) with control windows of the SAME session that have the same face motion, whisking, locomotion and pupil state and contain no saccade and no stimulus
(matched_behaviour.run_contrast: same machinery, null = all events circularly shifted, behaviour-only surrogate benchmark).  Two windows: post = 0..1.6 s after the onset, pre = -1.6..0 s.
Strata: all saccades | 'quiet' saccades (face motion and whisking in the window at or below the session median of those windows) | by amplitude (small / large half) | by horizontal direction.
"""
import sys, os, time, traceback
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lc_common import *
import matched_behaviour as mb
import task_engagement as te
_orig_load_task = te.load_task
TASK_DIRS_ = [os.path.join(r'C:\Users\rbondarenko\2P_cache', d) for d in ('xs_v2', 'xs_rb24_task', 'xs_lick', 'xs')]


def _load_task_any(name):
    """the task tables live next to the xs files of the lick / v2 exports, not in xs_rb24"""
    for d in TASK_DIRS_ + [xc.XS_DIR]:
        if os.path.exists(os.path.join(d, name + '_task.mat')):
            old = xc.XS_DIR; xc.XS_DIR = d
            try: return _orig_load_task(name)
            finally: xc.XS_DIR = old
    raise FileNotFoundError(name + '_task.mat')


te.load_task = _load_task_any

SPECS = {'post': (0.0, 1.6), 'pre': (-1.6, 0.0)}
VARIANT = os.environ.get('SACC_VARIANT', '')        # '' default | 'pupilin' (pupil inside the window is matched too) | 'fdyn' (within-window dynamics of every behaviour is matched too)
VPAR = {'': {}, 'pupilin': dict(pupil='in'), 'fdyn': dict(fset='mean+dyn', cal=0.75), 'pupilin_dyn': dict(pupil='in', fset='mean+dyn', cal=0.75),
        'shiftm': dict(beh=('face', 'whisk', 'loco', 'shift')), 'shiftm_all': dict(beh=('face', 'whisk', 'loco', 'shift'), pupil='in', fset='mean+dyn', cal=0.75)}[VARIANT]       # 'shift' = rigid brain shift (suite2p offsets) matched like a behaviour


class RecS(mb.Rec):
    BEH_ALL = ('pupil', 'face', 'whisk', 'loco', 'shift')


def saccade_table(X):
    """onset times, amplitude (deg, 100 ms displacement) and horizontal direction (sign of the azimuth change) of every detected saccade"""
    from scipy.ndimage import median_filter
    tc = np.asarray(X['tcam'], float); ae = np.asarray(X['PupilAzElRaw'], float); bad = np.asarray(X['PupilBad'], float) > 0
    ts, thr, t0 = et.detect_saccades(tc, ae[0], ae[1], bad, return_window=True)       # ts = onset, t0 = start of the 100 ms window that crossed the threshold
    fs = 1 / np.median(np.diff(tc)); k = max(1, int(round(0.1 * fs)))
    a = median_filter(np.where(np.isfinite(ae[0]), ae[0], np.nanmedian(ae[0])), 5); e = median_filter(np.where(np.isfinite(ae[1]), ae[1], np.nanmedian(ae[1])), 5)
    i = np.clip(np.searchsorted(tc, t0), 0, len(tc) - k - 1); da = a[i + k] - a[i]; de = e[i + k] - e[i]
    return ts, np.hypot(da, de), np.sign(da), float(thr)


def run(name, force=False, n_null=200, n_sur=100):
    outf = os.path.join(CACHE, 'sacc%s_%s.pkl' % (('_' + VARIANT) if VARIANT else '', name))
    if os.path.exists(outf) and not force: return pickle.load(open(outf, 'rb'))
    t0 = time.time(); out = dict(name=name, error=None, res={})
    try:
        R = (RecS if 'shift' in VPAR.get('beh', ()) else mb.Rec)(name, par=dict(n_sur=n_sur, **VPAR)); X = R.S.X
        if not R.ok or len(R.names) < 2: raise ValueError('fewer than 3 signal-like ROIs or fewer than 2 behaviours')
        mb.get_contrasts(R)                                        # sets R.allon (stimulus / task-square onsets) as the matched analyses do
        ts, amp, dirn, thr = saccade_table(X); bins = mb.to_bin(R, ts)
        # to_bin drops out-of-range onsets: keep amp / dir aligned
        b_all = np.floor((ts - R.e0) / DT).astype(int); keep = (b_all >= 0) & (b_all < R.nb); b_all, amp, dirn = b_all[keep], amp[keep], dirn[keep]
        out.update(n_sacc=int(len(b_all)), thr_deg=thr, rate_per_min=float(len(ts) / ((R.S.dur) / 60)))
        g0, g1 = [int(round(g / DT)) for g in R.par['guard']]; sg0, sg1 = int(round(1.2 / DT)), int(round(1.6 / DT))
        # quiet / movement split by the saccade window's own behaviour (post spec); thresholds = session median of ALL windows
        F, y, ok = R.table(SPECS['post']); nmv = [i for i, nm in enumerate(R.names) if nm in ('face', 'whisk')]
        med = np.nanmedian(F[ok][:, nmv], 0); qmask = np.zeros(len(b_all), bool)
        valid = ok[np.clip(b_all, 0, R.nb - 1)]
        qmask = valid & np.all(F[np.clip(b_all, 0, R.nb - 1)][:, nmv] <= med, axis=1)
        strata = {'all': np.ones(len(b_all), bool), 'quiet': qmask, 'moving': valid & ~qmask,
                  'small': amp <= np.median(amp), 'large': amp > np.median(amp), 'dir_pos': dirn > 0, 'dir_neg': dirn < 0}
        out['strata_n'] = {k: int(v.sum()) for k, v in strata.items()}; out['quiet_frac'] = float(qmask.mean())
        for sname, msk in strata.items():
            if msk.sum() < 15: continue
            for wn, spec in SPECS.items():
                if sname not in ('all', 'quiet') and wn == 'pre': continue
                c = dict(key='sacc_%s_%s' % (sname, wn), kind='vs_pool', spec=spec, focal=b_all[msk], blockers=[(R.allon, g0, g1), (b_all, sg0, sg1)])
                rng = np.random.default_rng(zlib.crc32((name + c['key']).encode()))
                rr = mb.run_contrast(R, c, n_null, rng, with_extras=(sname in ('all', 'quiet') and wn == 'post'))
                out['res']['%s_%s' % (sname, wn)] = rr
                o = rr.get('obs') or {}; s = rr.get('stats', {}).get('matched', {})
                print('  %-12s %-4s n %4d matched %4d | naive %+.3f reg %+.3f matched %+.3f z %5.1f p %.3f' % (sname, wn, msk.sum(), o.get('n_matched', 0), o.get('naive', np.nan), o.get('reg', np.nan), o.get('matched', np.nan),
                                                                                                      s.get('z', np.nan), s.get('p', np.nan)), flush=True)
        out['sd_P'] = float(np.nanstd(R.P))
    except Exception as e:
        out['error'] = '%s: %s' % (type(e).__name__, e); traceback.print_exc()
    out['seconds'] = time.time() - t0; pickle.dump(out, open(outf, 'wb'))
    print('%s done in %.0f s%s' % (name, out['seconds'], '' if out['error'] is None else '  ERROR ' + out['error']), flush=True); return out


if __name__ == '__main__':
    import concurrent.futures as cf
    args = [a for a in sys.argv[1:] if not a.startswith('--')]; names = args or usable(); force = '--force' in sys.argv
    if len(names) == 1: run(names[0], force)
    else:
        with cf.ProcessPoolExecutor(max_workers=int(os.environ.get('NW', 4))) as ex:
            for f in [ex.submit(run, n, force) for n in names]:
                try: f.result()
                except Exception as e: print('FAILED', e)
    print('SACC_DONE')
