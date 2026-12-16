import numpy as np, scipy.io as sio
P = r'c:\Users\rbondarenko\projects\2P_Scripts\axon analysis\plots\miss_trials'
LD = sio.loadmat(P + r'\lick_data.mat', squeeze_me=True, struct_as_record=False)['LD']; TA = sio.loadmat(P + r'\trial_amp.mat', squeeze_me=True, struct_as_record=False)['D']
rng = np.random.default_rng(1)
rows = []
for key in LD._fieldnames:
    S, A = getattr(LD, key), getattr(TA, key); n = int(S.n); hit = np.asarray(S.hit).astype(bool)
    rel, lt = np.asarray(S.lick_rel, float), np.asarray(S.lick_trial).astype(int); per = [rel[lt == t + 1] for t in range(n)]
    L = lambda t, a, b: int(np.sum((per[t] >= a) & (per[t] <= b)))
    amp = np.asarray(A.amp, float); assert len(amp) == n
    pre = np.array([L(t, -2, 0) > 0 for t in range(n)]); in03 = np.array([L(t, 0, 3) > 0 for t in range(n)])
    stop = ~hit & ~in03 & pre; notl = ~hit & ~in03 & ~pre; outw = ~hit & in03
    rows.append((S.short, amp, hit, stop, notl, outw))
    f = lambda m: ('%+.3f (n %d)' % (np.nanmean(amp[m]), m.sum())) if m.sum() else 'n/a'
    print('%-16s hit %s | miss, was licking before and stopped: %s | miss, not licking before: %s | miss, licked outside the window: %s' % (S.short, f(hit), f(stop), f(notl), f(outw)))
# pooled: stop vs not licking among clean misses, label permutation inside recordings
def pooled(rows, shuffle):
    a, b = [], []
    for nm, amp, hit, stop, notl, outw in rows:
        clean = np.where((stop | notl) & np.isfinite(amp))[0]; lab = stop[clean].copy()
        if shuffle: lab = rng.permutation(lab)
        if lab.sum() and (~lab).sum(): a.append(np.mean(amp[clean][lab])); b.append(np.mean(amp[clean][~lab]))
    return np.mean(a) - np.mean(b), len(a)
obs, k = pooled(rows, False); nul = np.array([pooled(rows, True)[0] for _ in range(5000)])
print('\nclean misses, stop minus not-licking-before, mean of %d recordings: %+.3f (chance 95%% [%+.3f, %+.3f], p %.4f)' % (k, obs, *np.percentile(nul, [2.5, 97.5]), (1 + np.sum(np.abs(nul) >= abs(obs))) / 5001))
for grp, names in (('drop3', ['RB24 11-04 1540', 'RB24 11-05 1423', 'RB24 11-05 1520']), ('other5', None)):
    sub = [r for r in rows if (r[0] in names if names else r[0] not in ['RB24 11-04 1540', 'RB24 11-05 1423', 'RB24 11-05 1520'])]
    o, kk = pooled(sub, False); nl = np.array([pooled(sub, True)[0] for _ in range(5000)])
    ms = np.mean([np.nanmean(r[1][r[3]]) for r in sub if r[3].sum()]); mn = np.mean([np.nanmean(r[1][r[4]]) for r in sub if r[4].sum()]); mh = np.mean([np.nanmean(r[1][r[2]]) for r in sub])
    print('  %-7s stop %+.3f, not licking before %+.3f, hit %+.3f | stop - not licking %+.3f (chance [%+.3f, %+.3f], p %.4f)' % (grp, ms, mn, mh, o, *np.percentile(nl, [2.5, 97.5]), (1 + np.sum(np.abs(nl) >= abs(o))) / 5001))
