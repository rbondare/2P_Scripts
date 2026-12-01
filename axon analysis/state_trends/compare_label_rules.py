"""State pages with the labels until 12-01 (1 s Gaussian on log values) against the labels from 12-01 (quiet_cut.py: 60 ms, bouts / pauses >= 0.3 s).
    suite2p_venv python:  python compare_label_rules.py
Reads plots/state_trends/before_fine_rule/ (the old pages, kept) and the current files; writes plots/state_trends/state_trends_label_change.csv and prints
the summary numbers of the README under both.  Run state_trends.py first.
"""
import csv
import os
import pickle

import numpy as np
from scipy.stats import spearmanr

import state_trends as st

OLD = os.path.join(st.OUT, 'before_fine_rule')
COLS = ['quiet_frac', 'P_quiet', 'P_active', 'act_min', 'r_face_active', 'r_whisk_active', 'r_pupil_active', 'n_up', 'n_dn']


def load(folder):
    res = pickle.load(open(os.path.join(folder, 'state_trends_results.pkl'), 'rb'))
    return {r['name']: r for r in res}


def groups(res):
    names = sorted(res)
    return [('RB24 until 11-05', [n for n in names if n.startswith('RB24') and not res[n]['late']]),
            ('RB24 from 11-06', [n for n in names if n.startswith('RB24') and res[n]['late']]),
            ('RB23', [n for n in names if n.startswith('RB23')])]


def med(v):
    v = np.array([x for x in v if np.isfinite(x)])
    return ('%+.2f (%+.2f..%+.2f, n=%d)' % (np.median(v), v.min(), v.max(), v.size)) if v.size else 'none'


def summary(res):
    out = []
    for label, names in groups(res):
        q = [100 * res[n]['quiet_frac'] for n in names]
        out.append('%-18s quiet time %% median %.1f (%.1f..%.1f), recordings above 5 %%: %d of %d' % (label, np.median(q), min(q), max(q), sum(x > 5 for x in q), len(q)))
    qf = [res[n]['quiet_frac'] for n in res]
    out.append('Spearman over %d recordings: quiet fraction vs peak r(axon, face) = %.2f' % (len(qf), spearmanr(qf, [res[n]['r_face'] for n in res])[0]))
    use = [n for n in res if res[n]['quiet_frac'] > 0.05 and np.isfinite(res[n]['P_quiet'])]
    ratio = [res[n]['P_quiet'] / res[n]['P_active'] for n in use]
    out.append('axon mean quiet / active (recordings with > 5 %% quiet): median %.2f (%.2f..%.2f), lower when quiet in %d of %d' % (
        np.median(ratio), min(ratio), max(ratio), sum(res[n]['P_quiet'] < res[n]['P_active'] for n in use), len(use)))
    out.append('active - quiet dF/F, same recordings: median ' + med([res[n]['P_active'] - res[n]['P_quiet'] for n in use]))
    up = [res[n] for n in res if res[n]['trans_up'] is not None and res[n]['n_up'] >= 4]
    if up:
        wt = np.arange(-15, 25.01, st.DT)
        mean = np.nanmean([r['trans_up'] for r in up], 0)
        out.append('quiet -> active: %d recordings with >= 4 transitions (%d transitions in all %d recordings); mean peak %+.2f dF/F, %+.2f at 10-20 s' % (
            len(up), sum(r['n_up'] for r in res.values()), len(res), np.nanmax(mean[(wt >= 0) & (wt <= 10)]), np.nanmean(mean[(wt >= 10) & (wt <= 20)])))
    for label, names in groups(res):
        out.append('%-18s within active only (median): face %s | whisking %s | pupil %s | active minutes %.0f of %.0f' % (
            label, med([res[n]['r_face_active'] for n in names]), med([res[n]['r_whisk_active'] for n in names]), med([res[n]['r_pupil_active'] for n in names]),
            sum(res[n]['act_min'] for n in names), sum(res[n]['minutes'] for n in names)))
    return out


def main():
    old, new = load(OLD), load(st.OUT)
    assert sorted(old) == sorted(new)
    # everything that does not use the labels must be identical
    differ = [(n, k) for n in old for k in old[n] if k not in st.STATE_KEYS + ('old', 'eta') and not (old[n][k] == new[n][k] or (old[n][k] != old[n][k] and new[n][k] != new[n][k]))]
    same_stim = all(np.allclose([old[n][k] for k in ('n_stim_q', 'n_stim_a', 'stim_q', 'stim_a', 'ctrl_q', 'stim_minus_ctrl')],
                                [new[n][k] for k in ('n_stim_q', 'n_stim_a', 'stim_q', 'stim_a', 'ctrl_q', 'stim_minus_ctrl')], equal_nan=True) for n in old)
    print('values that do not use the labels and changed anyway: %s | stimulus split values identical: %s' % (differ or 'none', same_stim))
    with open(os.path.join(st.OUT, 'state_trends_label_change.csv'), 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['name'] + [c + s for c in COLS for s in ('_old', '_new')])
        for n in sorted(old):
            w.writerow([n] + [round(d[n][c], 3) if isinstance(d[n][c], float) else d[n][c] for c in COLS for d in (old, new)])
    for tag, res in (('until 12-01', old), ('from 12-01', new)):
        print('\n--- labels %s' % tag)
        print('\n'.join(summary(res)))
    print('\n%-18s %14s %16s %16s %10s %12s' % ('recording', 'quiet %', 'P active-quiet', 'active minutes', 'n up', 'r face act'))
    for n in sorted(old):
        o, w = old[n], new[n]
        print('%-18s %5.1f -> %5.1f %+6.2f -> %+5.2f %6.1f -> %5.1f %3d -> %3d %+5.2f -> %+5.2f' % (
            n, 100 * o['quiet_frac'], 100 * w['quiet_frac'], o['P_active'] - o['P_quiet'], w['P_active'] - w['P_quiet'], o['act_min'], w['act_min'], o['n_up'], w['n_up'],
            o['r_face_active'], w['r_face_active']))


if __name__ == '__main__':
    main()
