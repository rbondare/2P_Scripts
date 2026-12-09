r"""Does the signal get through on 11-06?  The looming disc as a push from outside that does not depend on the mouse's state  (after stim_state.py)

    miniforge3\python.exe -B loom_probe.py
Response (as stim_state.py) at looming-disc onsets during running that went on, per date group, against the same measure at random moments of the same
recordings at which the mouse was also running on both sides.  A response above those moments on 11-06 means axon activity reaches the detector that day.
Added after the three checks: not part of their rules.  Output appended to plots/state_by_field/three_checks/results.txt
"""
import os, pickle
import numpy as np
import sbf
import running as RUN
import within as W
import fibres as FB
import stim_state as ST

trials, _, _ = pickle.load(open(ST.SAVED, 'rb'))
rng = np.random.default_rng(6)
sel = [t for t in trials if t['kind'] == 'loom_expand' and t['state'] == 'running' and t['held'] and t['mouse'] == 'RB24']
groups = {'11-06': [t for t in sel if t['rec'].split('_')[1] == '261106'], 'other RB24 days': [t for t in sel if t['rec'].split('_')[1] != '261106']}
lines = ['', 'LOOMING DISC as an outside push (running, held trials): response against random running moments of the same recordings']
for label, ts in groups.items():
    real, null = [], []
    for rec in sorted({t['rec'] for t in ts}):
        R = W.load(rec); B = FB.usable(rec); tc, run = B['tc'], B['run']
        k = int(3.0 / np.median(np.diff(tc))); c = np.r_[0, np.cumsum(run)]; i = np.arange(k, len(run) - k)
        i = i[((c[i] - c[i - k]) / k >= 0.8) & ((c[i + k] - c[i]) / k >= 0.8)]
        pool = tc[i]; pool = pool[(pool > 15) & (pool < R['t'][-1] - 45)]
        n = sum(t['rec'] == rec for t in ts)
        real += [t['resp'] for t in ts if t['rec'] == rec]
        draws = rng.choice(pool, 600)
        values = np.nanmean(W.steps(R, draws, ST.WIN, neuropil=1.0, pre=ST.PRE_S), 1)
        null.append((n, values[np.isfinite(values)]))
    mean = float(np.mean(real))
    sim = np.array([np.concatenate([rng.choice(v, n) for n, v in null]).mean() for _ in range(10000)])
    lines.append('  %-16s %2d trials: %+.2f %%   random moments %+.2f %% (95 %% range %+.2f to %+.2f)   p %.4f   fibres of %s' % (
        label, len(real), mean, sim.mean(), *np.percentile(sim, [2.5, 97.5]), float(np.mean(np.abs(sim - sim.mean()) >= abs(mean - sim.mean()))), ', '.join(sorted({sbf.label(t['rec']) for t in ts}))))
print('\n'.join(lines))
p = os.path.join(sbf.OUT, 'three_checks', 'results.txt')
if 'LOOMING DISC as an outside push' not in open(p).read(): open(p, 'a').write('\n'.join(lines) + '\n')
