"""Each recording reduced to what figures 2-5 need, on a 0.2 s grid.  Built once, read by every figure, so they all see the same numbers.

    miniforge3\\python.exe -B bundle.py            build what is missing
    miniforge3\\python.exe -B bundle.py force      rebuild all

Times are s from the first imaging frame.  Signals are F - 0.5 Fneu in % of local brightness (paper_common):
  roi_raw    ROIs x bins, not detrended (for steps and trial responses, which subtract their own baseline)
  fib_det    fibres x bins, running median over +-150 s removed and smoothed 0.5 s (for traces and correlations)
  np_*, spot_*   the same for the surrounding neuropil and for hand-picked control spots (not axons)
"""
import os, sys, pickle
from multiprocessing import Pool
import numpy as np
from scipy import io as sio
import paper_common as pc
import sbf
import sets as SS
import running as RUN
import brightness_qc as bq
import within as W
sys.path.append(os.path.join(pc.AX, 'paper_figures'))
from event_triggered import detect_saccades

DT = 0.2
DIR = os.path.join(pc.CACHE, 'bundle'); os.makedirs(DIR, exist_ok=True)
TASK_DIRS = [r'C:\Users\rbondarenko\2P_cache' + os.sep + d for d in ('xs_v2', 'xs_lick', 'xs_rb24_task')]
WHISK_UNUSABLE = ('RB23',)           # the whisking index of this mouse does not rest (PIPELINE.md, A1)
RUN_STILL_S, RUN_RUN_S = 4.0, 4.0    # the running switches of Figure 1


def binned(t, x, n):
    """mean of the finite samples of x in each DT bin; x may be rows x samples"""
    x = np.atleast_2d(x); i = np.floor(np.asarray(t) / DT).astype(int); ok = (i >= 0) & (i < n)
    out = np.full((len(x), n), np.nan, np.float32)
    for r, row in enumerate(x):
        m = ok & np.isfinite(row)
        c = np.bincount(i[m], minlength=n); s = np.bincount(i[m], weights=row[m], minlength=n)
        out[r] = np.where(c > 0, s / np.maximum(c, 1), np.nan)
    return out


def path(name): return os.path.join(DIR, name + '.pkl')


def load(name): return pickle.load(open(path(name), 'rb'))


def load_task(name, t0):
    for d in TASK_DIRS:
        p = os.path.join(d, name + '_task.mat')
        if not os.path.isfile(p): continue
        T = sio.loadmat(p, squeeze_me=True)
        a = lambda k: np.atleast_1d(np.asarray(T[k], float))
        return dict(on=a('on_t') - t0, hit=a('hit'), lick=a('lick_t') - t0, spont_bout=a('sp_on') - t0, first_bout=a('cons_on') - t0,
                    rew_t=a('rew_t') - t0, rew_kind=a('rew_kind'), window=a('lw'))
    return None


def build(name):
    t0 = float(np.atleast_1d(sbf.xs_vars(name, ['tca'])['tca'])[0])
    pc.ensure_paw(name)
    B = RUN.behaviour(name, t0); R = W.load(name)
    X = sbf.xs_vars(name, ['tcam', 'FacePadME', 'WhiskIndex', 'PupilArea', 'PupilBad', 'PupilAzElRaw', 'on_t', 'on_key', 'on_blk', 'blk_type', 'blk_span', 'blk_interrupted'])
    tc = np.asarray(X['tcam'], float) - t0
    n = int(R['t'][-1] / DT); mid = (np.arange(n) + 0.5) * DT
    dark = sbf.dark_level(name); t = R['t']
    roi_raw = binned(t, 100.0 * (R['f'] - bq.NEUROPIL * R['fn']) / R['bright'], n)
    fib_det = binned(t, R['X'], n)
    np_raw = binned(t, (100.0 * R['fn'] / R['bright']).mean(0), n)[0]
    np_det = binned(t, np.mean([sbf.trace(x, np.zeros_like(x), R['fs'], dark) for x in R['fn']], 0), n)[0]
    spots = W.spot_load(R)
    out = dict(name=name, mouse=pc.mouse(name), t=mid, roi_raw=roi_raw, fib_det=fib_det, fib=np.asarray(R['fib']), rois=np.asarray(R['rois']), n_fib=R['nf'],
               np_raw=np_raw, np_det=np_det, spot_det=None, spot_raw=None)
    if spots is not None:
        out['spot_det'] = binned(t, spots['X'].mean(0), n)[0]
        out['spot_raw'] = binned(t, (100.0 * (spots['f'] - bq.NEUROPIL * spots['fn']) / spots['bright']).mean(0), n)[0]
    # behaviour
    me = np.asarray(X['FacePadME'], float)
    out['pad'] = binned(tc, np.log(np.maximum(me, 1e-6)), n)[0]
    out['paw'] = binned(B['tc'], np.log(np.maximum(B['paw'], 1e-6)), n)[0]
    wi = np.atleast_1d(np.asarray(X.get('WhiskIndex', []), float))
    out['whisk'] = binned(tc, np.log(np.maximum(wi, 1e-6)), n)[0] if wi.size == tc.size and pc.mouse(name) not in WHISK_UNUSABLE else None
    area = np.asarray(X['PupilArea'], float); bad = np.asarray(X['PupilBad'], float) > 0
    dia = 2 * np.sqrt(np.where(bad, np.nan, area) / np.pi); dia = 100 * dia / np.nanpercentile(dia, 99.5)
    pupil = binned(tc, dia, n)[0]
    good = np.isfinite(pupil)
    if good.any():                                   # short gaps (<= 1 s) filled, longer ones stay empty
        filled = np.interp(mid, mid[good], pupil[good])
        last = np.maximum.accumulate(np.where(good, np.arange(n), 0)); nxt = np.minimum.accumulate(np.where(good, np.arange(n), n - 1)[::-1])[::-1]
        pupil = np.where(good | (nxt - last <= int(1.0 / DT)), filled, np.nan).astype(np.float32)
    out['pupil'] = pupil
    out['run'] = binned(B['tc'], B['run'].astype(float), n)[0]
    out['moving'] = binned(B['tc'], B['moving'].astype(float), n)[0]
    # time that may be used
    bad5 = R['bad5'][np.minimum((mid // 300).astype(int), len(R['bad5']) - 1)]
    out['good'] = ~bad5
    out['spont'] = pc.spontaneous(name, mid, 'free') & ~bad5
    out['run_why_not'] = pc.NO_RUN_MOUSE.get(pc.mouse(name)) or RUN.excluded(name, B)
    ok_cam = pc.spontaneous(name, B['tc'], 'free')
    out['switch'] = {k: pc.running_switches(B, R['bad5'], R['t'][-1], ok_cam, k, RUN_STILL_S, RUN_RUN_S) for k in ('start', 'stop')}
    # stimuli
    on = np.atleast_1d(np.asarray(X.get('on_t', []), float)) - t0
    key = np.array([str(s).strip() for s in np.atleast_1d(X.get('on_key', []))], object)
    blk = np.atleast_1d(np.asarray(X.get('on_blk', []), int))
    typ = [str(s).strip() for s in np.atleast_1d(X.get('blk_type', []))]
    span = np.atleast_2d(np.asarray(X.get('blk_span', []), float)) - t0
    inter = np.atleast_1d(np.asarray(X.get('blk_interrupted', []), float)) > 0
    out.update(stim_t=on, stim_key=key, stim_blk=blk, blk_type=typ, blk_span=span, blk_interrupted=inter)
    # eyes, licks
    ae = np.asarray(X.get('PupilAzElRaw', []), float)
    out['saccade'] = np.array([])
    if ae.ndim == 2 and tc.size in ae.shape:
        ae = ae if ae.shape[1] == tc.size else ae.T
        out['saccade'] = np.asarray(detect_saccades(tc, ae[0], ae[1], bad)[0], float)
    out['task'] = load_task(name, t0)
    # footprints, for the field-of-view panels
    d = bq.s2p_dir(name); ops = np.load(os.path.join(d, 'ops.npy'), allow_pickle=True).item(); stat = np.load(os.path.join(d, 'stat.npy'), allow_pickle=True)
    info = SS.info(name)
    out.update(img=np.asarray(ops['meanImg'], np.float32), py=info['py'], px=info['px'], pix=[(np.asarray(stat[i]['ypix']), np.asarray(stat[i]['xpix'])) for i in R['rois']])
    pickle.dump(out, open(path(name), 'wb'))
    return name


def fibre_mean(rows, fib):
    """ROI rows -> fibre rows (ROIs of one fibre averaged)"""
    return np.stack([np.nanmean(rows[fib == k], 0) for k in range(fib.max() + 1)])


def ensure(force=False):
    todo = [n for n in pc.recordings() if force or not os.path.isfile(path(n))]
    if todo:
        print('building %d recordings' % len(todo), flush=True)
        with Pool(3) as p:
            for n in p.imap_unordered(build, todo): print('  built', pc.label(n), flush=True)
    return pc.recordings()


if __name__ == '__main__':
    ensure(sys.argv[1:] == ['force'])
