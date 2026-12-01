"""Exploratory (2026-12-01): how much does the axon rise at quiet -> active depend on what counts as a 6 s quiet / active PERIOD?
    suite2p_venv python:  python transition_periods.py        (run state_trends.py first; prints a table, writes nothing)
With the fine labels (quiet_cut.py) few stretches stay unbroken for 6 s, so the strict definition of the state pages keeps few transitions.  Here a period
may contain a share of the other label.  Same alignment and baseline (-12..-3 s) as state_trends; a recording needs >= 4 transitions.  Tried after seeing
the strict result and not adopted anywhere: the pages use "all steps".
"""
import os
import pickle

import numpy as np

import state_trends as st

DT = st.DT
K = int(6.0 / DT)
WT = np.arange(-15, 25.01, DT)
J0, J1 = int(15 / DT), int(25 / DT)


def transitions(q, a, share):
    """share = 1: exactly the pages' definition.  Below 1: first active step after a quiet one with at least that share of the 6 s before quiet and of the
    6 s from it active, 6 s refractory."""
    if share == 1.0:
        cq = np.convolve(q.astype(int), np.ones(K, int), 'full')[:len(q)]
        ca = np.convolve(a.astype(int), np.ones(K, int), 'full')[:len(q)]
        return [i for i in range(K, len(q) - K) if q[i - 1] and a[i] and cq[i - 1] == K and ca[i + K - 1] == K]
    out, last = [], -10 ** 9
    for i in range(K, len(q) - K):
        if q[i - 1] and a[i] and q[i - K:i].mean() >= share - 1e-9 and a[i:i + K].mean() >= share - 1e-9 and i - last >= K:
            out.append(i)
            last = i
    return out


def main():
    data = []
    for r in pickle.load(open(os.path.join(st.OUT, 'state_trends_results.pkl'), 'rb')):
        R = pickle.load(open(os.path.join(st.CACHE, 'Animal' + r['name'] + '.pkl'), 'rb'))
        P = np.asarray(R['P'], float)
        fc = np.asarray(R['beh']['face'], float)
        edges = float(R['t_abs0']) - DT / 2 + DT * np.arange(len(P) + 1)
        q, a = st.face_state('Animal' + r['name'], edges, r['quiet_cut_ln'], fc)
        fs = st.nsm(fc, 1.0)                                        # the labels until 12-01
        qo = np.isfinite(fs) & (fs < r['quiet_cut_ln'])
        data.append((st.nsm(P, 0.4), q, a, qo, np.isfinite(fs) & ~qo))
    print('%-52s %12s %11s %10s %12s %10s' % ('what a period is (6 s each side)', 'transitions', 'recs >= 4', 'mean peak', 'at 10-20 s', 'recs up'))
    for label, old, share in (('1 s smoothing, all steps (pages until 12-01)', True, 1.0), ('fine labels, all steps (pages now)', False, 1.0),
                              ('fine labels, at least 90 % of the steps', False, 0.9), ('fine labels, at least 80 % of the steps', False, 0.8),
                              ('fine labels, at least 70 % of the steps', False, 0.7)):
        total, curves = 0, []
        for Ps, q, a, qo, ao in data:
            idx = transitions(qo if old else q, ao if old else a, share)
            idx = [i for i in idx if i - J0 >= 0 and i + J1 < len(Ps)]
            total += len(idx)
            if len(idx) >= 4:
                A = np.stack([Ps[i - J0:i + J1 + 1] for i in idx])
                curves.append(np.nanmean(A - np.nanmean(A[:, (WT >= -12) & (WT < -3)], 1, keepdims=True), 0))
        m = np.nanmean(curves, 0)
        up = sum(np.nanmean(c[(WT >= 0) & (WT < 5)]) > 0 for c in curves)
        print('%-52s %12d %11d %+10.2f %+12.2f %7d/%d' % (label, total, len(curves), np.nanmax(m[(WT >= 0) & (WT <= 10)]), np.nanmean(m[(WT >= 10) & (WT <= 20)]),
                                                          up, len(curves)))


if __name__ == '__main__':
    main()
