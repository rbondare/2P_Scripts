"""Known-answer test of compare.py on made-up recordings  (axon analysis/spout_vs_passive)

    miniforge3/python.exe -B selftest.py
1  same activity in every state, but the no-spout recording rests far more:  raw ratio > 1, matched and regression ~ 1
2  no-spout recording truly half as active in every state:  all three ~ 0.5
3  no-spout recording is only ever in a state the spout recording never visits:  support ~ 0 (not testable)
"""
import sys, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import compare as cp

rng = np.random.default_rng(5)
SHARED_VAR = {0: 9.0, 1: 9.0, 2: 12.0, 3: 2.5}          # shared variance per state (SD 3.0, 3.0, 3.5, 1.6 %)


def make(name, cond, states, scale=1.0, nf=12, noise=4.0, cont=False):
    """states: array of state per window (0 rest, 1 face, 2 mixed, 3 running); behaviour made to fit the state"""
    nw = len(states); C = np.zeros((nw, nf, nf)); run = np.zeros(nw); mov = np.zeros(nw)
    run[states == 2] = rng.uniform(0.2, 0.8, (states == 2).sum()); run[states == 3] = rng.uniform(0.92, 1.0, (states == 3).sum()); run[states < 2] = rng.uniform(0, 0.08, (states < 2).sum())
    mov[states == 0] = rng.uniform(0, 0.4, (states == 0).sum()); mov[states >= 1] = rng.uniform(0.6, 1.0, (states >= 1).sum())
    pupil = 40 + 10 * run + rng.normal(0, 1.5, nw); whisk = 0.2 + 0.4 * mov + rng.normal(0, 0.03, nw)
    for w in range(nw):
        v = SHARED_VAR[states[w]] * scale if not cont else (2.0 + 14 * (1 - run[w])) * scale
        z = rng.standard_normal((nf, 50)); s = rng.standard_normal(50) * np.sqrt(v)
        x = z * noise + s[None, :]; x = x - x.mean(1, keepdims=True); C[w] = x @ x.T / 49
    t = dict(name=name, C=C, n_fib=nf, t0=np.arange(nw) * 10.0, run=run, moving=mov, whisk=whisk, pupil=pupil)
    r = cp.Rec(t, cond); return r


def pick(p, n): return rng.choice(4, n, p=p)
fails = 0
def check(label, ok):
    global fails
    print('  %-58s %s' % (label, 'PASS' if ok else 'FAIL')); fails += not ok

print('1 same activity, different behaviour mix')
K = [make('A_K', 'task', pick([0.05, 0.1, 0.35, 0.5], 300))]; N = [make('A_N', 'passive', pick([0.5, 0.2, 0.2, 0.1], 60))]
r = cp.contrast(K, N, n_boot=300)
print('   raw %.2f [%.2f %.2f]  matched %.2f [%.2f %.2f] support %.2f  reg %.2f [%.2f %.2f] support %.2f' % (r['raw'], r['raw_lo'], r['raw_hi'], r['match'], r['match_lo'], r['match_hi'], r['support_match'], r['reg'], r['reg_lo'], r['reg_hi'], r['support_reg']))
check('raw ratio above 1 (more rest = more fluctuation)', r['raw_lo'] > 1)
check('matched ratio includes 1', r['match_lo'] <= 1 <= r['match_hi'])
print('2 half as active everywhere')
K = [make('B_K', 'task', pick([0.1, 0.1, 0.3, 0.5], 300))]; N = [make('B_N', 'passive', pick([0.1, 0.1, 0.3, 0.5], 80), scale=0.25)]
r = cp.contrast(K, N, n_boot=300)
print('   raw %.2f [%.2f %.2f]  matched %.2f [%.2f %.2f]  reg %.2f [%.2f %.2f]' % (r['raw'], r['raw_lo'], r['raw_hi'], r['match'], r['match_lo'], r['match_hi'], r['reg'], r['reg_lo'], r['reg_hi']))
check('raw ~ 0.5', abs(r['raw'] - 0.5) < 0.08); check('matched ~ 0.5', abs(r['match'] - 0.5) < 0.1); check('regression ~ 0.5', abs(r['reg'] - 0.5) < 0.12)
print('3 no overlap in state')
K = [make('C_K', 'task', pick([0, 0, 0.4, 0.6], 300))]; N = [make('C_N', 'passive', pick([1, 0, 0, 0], 60))]
r = cp.contrast(K, N, n_boot=100)
print('   raw %.2f  support matched %.2f  regression %.2f' % (r['raw'], r['support_match'], r['support_reg']))
check('matched support ~ 0', r['support_match'] < 0.05); check('regression support small', r['support_reg'] < 0.3)
print('4 continuous dependence on behaviour, no condition effect')
K = [make('D_K', 'task', pick([0.1, 0.1, 0.4, 0.4], 400), cont=True)]; N = [make('D_N', 'passive', pick([0.4, 0.2, 0.3, 0.1], 80), cont=True)]
r = cp.contrast(K, N, n_boot=300)
print('   raw %.2f [%.2f %.2f]  reg %.2f [%.2f %.2f] support %.2f' % (r['raw'], r['raw_lo'], r['raw_hi'], r['reg'], r['reg_lo'], r['reg_hi'], r['support_reg']))
check('raw ratio away from 1', r['raw_lo'] > 1); check('regression ratio includes 1', r['reg_lo'] <= 1 <= r['reg_hi'])
print('\nALL PASSED' if not fails else '\n%d FAILED' % fails); sys.exit(1 if fails else 0)
