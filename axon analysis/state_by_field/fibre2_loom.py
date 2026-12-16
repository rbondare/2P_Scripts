"""Looming disc responses of the max-projection fibre 2 (the part visible on every recording) on the days it is found again.  (axon analysis/state_by_field)

    miniforge3\\python.exe -B fibre2_loom.py                     (needs core_rank2_geom.pkl; Z: only read; cache in 2P_cache/state_by_field/fibre2_loom.pkl)

Recordings with comparable looming discs (stimulus files read: version 4, expanding, speed 1, start radius 2, max 250):
  11-05 15:49  blocks 1-2   10 expanding discs (block 3 = 5 receding, 16 flashes)
  11-06 15:55  block 2       5 expanding discs (block 1 = another version, speed 1.4: its 4 discs are left out, as v4_defaults pool_skip_blocks does)
  11-06 16:04  blocks 1, 5, 6  15 expanding discs (blocks 2-4 receding)
The fibre = suite2p ROIs on the visible part (accepted ones), found on each recording with the local match shift, put into the pipeline's own event tools (within.steps / within.around):
response = F - 1.0 Fneu (the screen leaks light into the detector, so the full surroundings are subtracted) in 0.3-2.5 s after onset minus the 2 s before, % of local brightness.
Trial state as stim_state.py: running (>= 80 % of the 3 s before), still (<= 20 %), HELD = the same for the 3 s after.  Null = the same measure at random moments of the same recording
in the same held state (loom_probe.py).
"""
import os, sys, pickle
import numpy as np
import sbf
import sets as SS
import brightness_qc as bq
import within as W
import running as RUN
import fibres as FB
import same_axon_three_days as SA
import maxproj_fibres as MF
import maxproj_fibre_coupling as CP
import stim_state as ST

OUT, A24, G = MF.OUT, MF.A24, MF.G
CORE = os.path.join(sbf.CACHE, 'core_rank2.pkl')
CACHE = os.path.join(sbf.CACHE, 'fibre2_loom.pkl')
PRE_S, WIN = ST.PRE_S, ST.WIN
# (recording, which of its expanding discs belong to the common design: slice over the recording's loom_expand onsets)
RECS = [(A24 + '261105_1549', slice(None)), (A24 + '261106_1555', slice(4, None)), (A24 + '261106_1604', slice(None))]


def pseudo(name, rois):
    """recording in the form within.steps / within.around want, with ONE fibre = mean of the ROIs `rois`"""
    R = W.load(name); n = len(R['t']); d = bq.s2p_dir(name); dark = sbf.dark_level(name)
    F = np.load(os.path.join(d, 'F.npy'), mmap_mode='r'); Fn = np.load(os.path.join(d, 'Fneu.npy'), mmap_mode='r')
    f = np.array(F[rois, :n], np.float32); fn = np.array(Fn[rois, :n], np.float32)
    bright = np.array([np.maximum(bq.running_pct(x, R['fs'], sbf.BASE_S, 50) - dark, 1.0) for x in f], np.float32)
    return dict(R, f=f, fn=fn, bright=bright, fib=np.zeros(len(rois), int), nf=1, n_roi=len(rois), X=None)


def events(name):
    X = sbf.xs_vars(name, ['tca', 'on_t', 'on_key']); t0 = float(np.atleast_1d(X['tca'])[0])
    on = np.atleast_1d(np.asarray(X['on_t'], float)) - t0; key = np.array([str(k).strip() for k in np.atleast_1d(X['on_key'])])
    return t0, on, key


def klass(pre, post):
    """behaviour class of a moment: 3 s before / 3 s after the share of camera frames with the mouse running"""
    if pre >= 0.8: return 'running held' if post >= 0.8 else 'running then stops'
    if pre <= 0.2: return 'still held' if post <= 0.2 else 'still then runs'
    return 'mixed'


def analyse(name, sl, c, M, geom, n_bank=400):
    t0, on, key = events(name); t_exp = on[key == 'loom_expand'][sl]
    d = CP.shift_for(c, name)[0]; S = SA.C.Sess(name, SA.INV, rois=True); under = CP.rois_on(S, M, d)
    acc = [u for u in under if u[2]]; use = acc if acc else under; rois = [u[0] for u in use]
    R = pseudo(name, rois); B = RUN.behaviour(name, t0); tc, run = B['tc'], B['run']
    ok = (t_exp > 15.0) & (t_exp < R['t'][-1] - 45.0) & ~R['bad5'][np.minimum((t_exp // 300).astype(int), len(R['bad5']) - 1)]
    t_exp = t_exp[ok]; rows = []
    for t in t_exp:
        a, b, e = np.searchsorted(tc, [t - 3.0, t, t + 3.0]); pre, post = run[a:b].mean(), run[b:e].mean()
        rows.append(dict(t=float(t), pre=float(pre), post=float(post), cls=klass(pre, post)))
    resp = np.nanmean(W.steps(R, t_exp, WIN, neuropil=1.0, pre=PRE_S), 1); course = np.nanmean(W.around(R, t_exp, neuropil=1.0, pre=PRE_S), 1)
    for r_, v in zip(rows, resp): r_['resp'] = float(v)
    # bank of random moments per behaviour class (same classification, same measures)
    k = int(3.0 / np.median(np.diff(tc))); cs = np.r_[0, np.cumsum(run)]; i = np.arange(k, len(run) - k); pre_ = (cs[i] - cs[i - k]) / k; post_ = (cs[i + k] - cs[i]) / k
    ti = tc[i]; good = (ti > 15) & (ti < R['t'][-1] - 45) & ~R['bad5'][np.minimum((ti // 300).astype(int), len(R['bad5']) - 1)]
    cls_all = np.array([klass(a, b) for a, b in zip(pre_, post_)]); rng = np.random.default_rng(6); bank = {}
    for kl in sorted({r_['cls'] for r_ in rows}):
        pool = ti[good & (cls_all == kl)]
        if len(pool) < 30: pool = ti[good]; note = 'any'
        else: note = kl
        draws = rng.choice(pool, n_bank); bank[kl] = dict(times=draws, resp=np.nanmean(W.steps(R, draws, WIN, neuropil=1.0, pre=PRE_S), 1), course=np.nanmean(W.around(R, draws, neuropil=1.0, pre=PRE_S), 1), pool=note, n_pool=len(pool))
    return dict(name=name, rois=rois, accepted=[bool(S.accepted[j]) for j in rois], area=float(sum(u[4] for u in use)), d=d, trials=rows, course=course, t_exp=t_exp, bank=bank, fs=R['fs'], tc=tc, run=run)


def combine(parts, n_sim=5000, seed=1):
    """trials of several recordings of one day -> mean response, mean course, chance range from the class-matched random moments (same class mix per recording)"""
    rng = np.random.default_rng(seed); resp = np.concatenate([[t['resp'] for t in p['trials']] for p in parts]); course = np.vstack([p['course'] for p in parts])
    sim_r = np.zeros(n_sim); sim_c = np.zeros((n_sim, course.shape[1])); n = 0
    for p in parts:
        for t in p['trials']:
            b = p['bank'][t['cls']]; j = rng.integers(0, len(b['resp']), n_sim); sim_r += np.nan_to_num(b['resp'][j]); sim_c += np.nan_to_num(b['course'][j]); n += 1
    sim_r /= n; sim_c /= n
    return dict(mean=float(np.nanmean(resp)), resp=resp, course=course, sim_mean=float(sim_r.mean()), sim_lo=float(np.percentile(sim_r, 2.5)), sim_hi=float(np.percentile(sim_r, 97.5)),
                p=float(np.mean(np.abs(sim_r - sim_r.mean()) >= abs(np.nanmean(resp) - sim_r.mean()))), c_lo=np.percentile(sim_c, 2.5, 0), c_hi=np.percentile(sim_c, 97.5, 0), c_mid=sim_c.mean(0), n=n)


def main():
    z = pickle.load(open(MF.CACHE, 'rb')); tab = SS.sessions_table(); rows = MF.summarise(None, z['cands'], z['names'], tab); c = rows[1]['rep']
    geom = pickle.load(open(CORE.replace('.pkl', '_geom.pkl'), 'rb')); M = geom['M']
    res = {}
    for name, sl in RECS:
        print('analysing', SS.label(name), flush=True); o = res[name] = analyse(name, sl, c, M, geom)
        print('  %d ROIs (%d accepted), %d expanding discs: %s' % (len(o['rois']), sum(o['accepted']), len(o['trials']), {k: sum(t['cls'] == k for t in o['trials']) for k in sorted({t['cls'] for t in o['trials']})}))
    days = {'11-05': [res[RECS[0][0]]], '11-06': [res[RECS[1][0]], res[RECS[2][0]]]}
    day = {k: combine(v) for k, v in days.items()}
    for k, v in day.items(): print('%s: %d discs, mean response %+.2f %%   class-matched random moments %+.2f %% (95 %% range %+.2f .. %+.2f), p %.3f' % (k, v['n'], v['mean'], v['sim_mean'], v['sim_lo'], v['sim_hi'], v['p']))
    pickle.dump(dict(res=res, day=day), open(CACHE, 'wb'))


if __name__ == '__main__':
    main()
