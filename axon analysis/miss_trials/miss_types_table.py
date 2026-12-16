import numpy as np, scipy.io as sio
LD = sio.loadmat(r'c:\Users\rbondarenko\projects\2P_Scripts\axon analysis\plots\miss_trials\lick_data.mat', squeeze_me=True, struct_as_record=False)['LD']
for key in LD._fieldnames:
    S = getattr(LD, key); n = int(S.n); hit = np.asarray(S.hit).astype(bool); lw = np.asarray(S.lw, float); lvl = np.asarray(S.lvl, float); sq = np.asarray(S.st_end - S.on, float)
    rel, lt = np.asarray(S.lick_rel, float), np.asarray(S.lick_trial).astype(int)
    per = [rel[lt == t + 1] for t in range(n)]
    L = lambda t, a, b: int(np.sum((per[t] >= a) & (per[t] <= b)))
    miss = np.where(~hit)[0]
    c_none = [t for t in miss if L(t, 0, 3) == 0]
    c_out = [t for t in miss if L(t, 0, 3) > 0]
    pre = [t for t in miss if L(t, -2, 0) > 0]
    l2 = [t for t in miss if lvl[t] == 2]
    pump = [t for t in miss if np.isfinite(S.rew_t[t])]
    c_none_pre = [t for t in c_none if L(t, -2, 0) > 0]
    print('%s | %d trials, %d miss | square %.1f s, lick window %g-%g s, delay %g' % (S.short, n, len(miss), np.median(sq), lw[0], lw[1], S.rdel))
    print('    no lick 0-3 s: %d (of which licking in the 2 s before the onset: %d) | licks in 0-3 s but outside the lick window: %d | level 2 misses: %d | miss trials with a pump (script rule): %d' %
          (len(c_none), len(c_none_pre), len(c_out), len(l2), len(pump)))
    if c_out:
        early = sum(1 for t in c_out if L(t, 0, lw[0] - 1e-9) > 0); late = sum(1 for t in c_out if L(t, lw[1] + 1e-9, 3) > 0)
        print('       of those: lick before the window (0-%.1f s) %d, after it (%.1f-3 s) %d; licks per such trial %.1f' % (lw[0], early, lw[1], late, np.mean([L(t, 0, 3) for t in c_out])))
    kinds = np.asarray(S.rew_kind)[miss]; print('    pump kinds of the misses (0 none, 1 at onset, 2 onset+delay, 3 first lick, 4 first lick+delay):', {int(k): int((kinds == k).sum()) for k in np.unique(kinds)})
    print('    lick count in the 2 s before the onset: misses %.1f, hits %.1f | licks 0-3 s of hits %.1f; time-outs in the wait: misses %.2f, hits %.2f' % (
        np.mean([L(t, -2, 0) for t in miss]), np.mean([L(t, -2, 0) for t in np.where(hit)[0]]), np.mean([L(t, 0, 3) for t in np.where(hit)[0]]), np.mean(np.asarray(S.n_to)[miss]), np.mean(np.asarray(S.n_to)[hit])))
