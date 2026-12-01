"""The state-trend overview page with the control blebs drawn into it (2026-11-30).

Question (user): are the quiet / active effects of the LC axons just motion?  Control: the bright spots that are not axons, click-picked with v4_bleb_pick.
A recording gets blebs when it has picks (axon analysis/blebs/<session>_blebs.csv) AND cached traces (2P_cache/v4_blebs/<session>.mat, v4_bleb_extract), so
picking more recordings and re-running this script adds them.

"State" is face movement only (state_trends.py): quiet = whisker-pad motion energy below the recording's cut-off, by the rule of quiet_cut.py (60 ms smoothing,
pauses / bouts under 0.3 s joined / dropped; 2026-12-01); active = every other step with video.  Where the cut-off is lowered, everything is also computed with the old one and listed in the table
(drawn into the figure only with state_trends.SHOW_OLD).
Blebs are processed exactly like the axon ROIs (neuropil factor 0.5, running-percentile dF/F, 0.2 s grid); picks with calcium-like transients are left out (as V4).
Compared per single bleb, never as a bleb mean: motion moves different spots in opposite directions, so the mean cancels.

Needs state_trends.py to have been run (state_trends_results.pkl; the axon panels are drawn from it unchanged) and a Python with h5py:
Run:  miniforge3\\python.exe state_blebs.py     -> plots/state_trends/state_trends_overview_blebs.png/pdf, state_blebs_table.csv
"""
import os, sys, csv, pickle, textwrap
import numpy as np
import h5py
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'rb24_recordings'))
from rb24_common import xc, Sess
import state_trends as st
import quiet_cut as qc

PICKS = os.path.join(st.AX, 'blebs')
BLEB_CACHE = r'C:\Users\rbondarenko\2P_cache\v4_blebs'
DT, OLD = st.DT, st.QUIET_THR
MAXLAG, SEP = int(10 / DT), int(120 / DT)                     # as state_signal (peak r within +-10 s)
EXAMPLES = [('RB24_261105_1549', 'clearest case'), ('RB24_261023_1538', 'hardest to separate from motion')]
EX_LEN_S = 180.0
FACE_TICKS = (0.5, 1, 2, 4)                                  # gray levels per frame; the face trace is plotted in ln units and labelled in these
WT = np.arange(-15, 25.01, DT)                                # transition window of state_trends
BASE, RISE = (WT >= -12) & (WT < -3), (WT >= 0) & (WT < 5)
N_COMP = 5                                                    # bleb components of the regression test
BLEB_C = '#8A8F98'


# ---------------------------------------------------------------- data
def load_blebs(name):
    """raw F, Fneu of the picked spots of a recording (spots x frames), None when there are no picks or no traces"""
    pick = os.path.join(PICKS, name + '_blebs.csv'); cache = os.path.join(BLEB_CACHE, name + '.mat')
    if not os.path.exists(pick): return None
    sel = [(int(float(r['row'])), int(float(r['col']))) for r in csv.DictReader(open(pick)) if float(r['selected']) > 0]
    if not sel: return None
    if not os.path.exists(cache): print('  %s: picks but no traces - run v4_bleb_extract_all({''%s''}) in MATLAB' % (name, name)); return None
    with h5py.File(cache, 'r') as f:
        K = f['K']; row = np.array(K['row']).ravel(); col = np.array(K['col']).ravel(); F = np.array(K['F']); Fn = np.array(K['Fneu'])
    if F.shape[0] != len(row): F, Fn = F.T, Fn.T              # MATLAB column order
    at = {(int(r), int(c)): i for i, (r, c) in enumerate(zip(row, col))}
    idx = [at[s] for s in sel if s in at]
    if len(idx) < len(sel): print('  %s: %d picked spots have no traces yet (left out)' % (name, len(sel) - len(idx)))
    return F[idx].astype(np.float32), Fn[idx].astype(np.float32)


def masks(name, edges, face, thr):
    """quiet / active frames and quiet -> active transitions, as state_trends.analyse"""
    n = len(face); q, a = st.face_state(name, edges, thr, face)
    k = int(6.0 / DT); cq = np.convolve(q.astype(int), np.ones(k, int), 'full')[:n]; ca = np.convolve(a.astype(int), np.ones(k, int), 'full')[:n]
    ups = [i for i in range(k, n - k) if q[i - 1] and a[i] and cq[i - 1] == k and ca[i + k - 1] == k]
    ups = [i for i in ups if i - int(15 / DT) >= 0 and i + int(25 / DT) < n]
    return q, a, ups


def spot_metrics(x, q, a, ups, beh):
    """the same quantities as the figure computes for the axon mean, for one trace"""
    xs = st.nsm(x, 0.4); m = {}
    m['quiet'] = float(np.nanmean(xs[q])); m['active'] = float(np.nanmean(xs[a])); m['d_state'] = m['active'] - m['quiet']
    m['trans'] = None; m['d_trans'] = np.nan
    if len(ups) >= 3:
        A = np.stack([xs[i - int(15 / DT):i + int(25 / DT) + 1] for i in ups]); A = A - np.nanmean(A[:, BASE], 1, keepdims=True)
        m['trans'] = np.nanmean(A, 0); m['d_trans'] = float(np.nanmean(m['trans'][RISE]))
    for b, v in beh.items():
        full = xc.xcorr_fft(xc.bandpass(x), xc.bandpass(v), MAXLAG)[2]
        m['r_' + b] = float(xc.peak_stats(full, MAXLAG, SEP)[0][1])
    return m


def regress_out(P, B):
    """axon mean minus what the first N_COMP principal components of the bleb traces predict (weights from the other half of alternating 60 s blocks)"""
    X = np.stack([st.nsm(x, 0.4) for x in B]); X = np.nan_to_num(X - np.nanmean(X, 1, keepdims=True)).T      # empty bins -> the bleb's mean
    U, s, _ = np.linalg.svd(X, full_matrices=False); k = min(N_COMP, len(B))
    D = np.column_stack([np.ones(len(P)), U[:, :k] * s[:k]]); y = st.nsm(P, 0.4); pred = np.zeros(len(P))
    fold = (np.arange(len(P)) // int(60 / DT)) % 2
    for f in (0, 1):
        tr = (fold != f) & np.isfinite(y); beta = np.linalg.lstsq(D[tr], y[tr], rcond=None)[0]; pred[fold == f] = D[fold == f][:, 1:] @ beta[1:]
    return P - pred


def bleb_session(r):
    name = 'Animal' + r['name']
    raw = load_blebs(name)
    if raw is None: return None
    F, Fn = raw
    S = Sess(name, with_rejected=False, verbose=False)
    assert F.shape[1] == len(S.tca), '%s: bleb traces and recording differ in length' % name
    G, _, F0 = xc.best_dff_grid(xc.bin_rows(S.tca, F, S.edges), xc.bin_rows(S.tca, Fn, S.edges))
    F0n = np.stack([np.interp(S.tca, S.t, f) for f in F0])
    calcium = xc.signal_like_v3((F - 0.5 * Fn - F0n) / np.maximum(F0n, xc.FLOOR), F - 0.5 * Fn, S.fs)[0]
    B = G[~calcium]
    P = S.population('sig'); face = np.asarray(S.beh['face'], float); beh = {b: S.beh[b] for b in ('face', 'pupil')}
    cleaned = regress_out(P, B)

    def at_cut(thr, ref):
        q, a, ups = masks(name, S.edges, face, thr)
        Pm = spot_metrics(P, q, a, ups, beh)
        # the recomputed axon numbers must be the ones of the figure
        assert abs(Pm['active'] - ref['P_active']) < 1e-3 and abs(Pm['r_face'] - r['r_face']) < 1e-3, '%s: axon mean differs from state_trends_results' % name
        assert len(ups) == ref['n_up'], '%s: %d transitions here, %d in state_trends' % (name, len(ups), ref['n_up'])
        return dict(P=Pm, blebs=[spot_metrics(x, q, a, ups, beh) for x in B], rois=[spot_metrics(x, q, a, ups, beh) for x in S.dff[S.sig]],
                    left=spot_metrics(cleaned, q, a, ups, beh), thr=thr), (q, ups)

    new, (q, ups) = at_cut(r['quiet_cut_ln'], r)
    old = at_cut(OLD, r['old'])[0] if r['old'] is not None else None
    # the trace that decides, at camera rate, on the same time axis as the grid; the line breaks where the camera paused
    tc, me = st.camera_face(name)
    ft, fv = tc - S.t[0], np.log(np.maximum(qc.moving_frames(tc, me, np.exp(r['quiet_cut_ln']))[1], 1e-6))
    cut_at = np.flatnonzero(np.diff(ft) > qc.GAP_S) + 1
    ft, fv = np.insert(ft, cut_at, ft[cut_at - 1] + 0.01), np.insert(fv, cut_at, np.nan)
    return dict(new, name=r['name'], n_picked=len(F), n_calcium=int(calcium.sum()), n_used=len(B), old=old,
                ex=dict(t=S.t - S.t[0], ft=ft, face=fv, q=q, ups=ups, P=st.nsm(P, 0.4), B=np.stack([st.nsm(x, 0.4) for x in B])))


# ---------------------------------------------------------------- table
def table(res_b):
    with open(os.path.join(st.OUT, 'state_blebs_table.csv'), 'w', newline='') as f:
        w = csv.writer(f)
        head = ['name', 'cut', 'cut_gray_levels', 'blebs_picked', 'calcium_like_left_out', 'blebs_used']
        for k in ('d_state', 'd_trans', 'r_face', 'r_pupil'):
            head += [k + s for s in ('_axon_mean', '_bleb_median', '_bleb_min', '_bleb_max', '_frac_axon_rois_above_every_bleb', '_axon_mean_after_removing_blebs')]
        w.writerow(head)
        for d in res_b:
            for tag, v_ in (('new', d), ('old', d['old'])):
                if v_ is None: continue
                row = [d['name'], tag, round(float(np.exp(v_['thr'])), 2), d['n_picked'], d['n_calcium'], d['n_used']]
                for k in ('d_state', 'd_trans', 'r_face', 'r_pupil'):
                    b = np.array([m[k] for m in v_['blebs']]); ax_ = np.array([m[k] for m in v_['rois']])
                    row += [round(float(v), 3) for v in (v_['P'][k], np.median(b), b.min(), b.max(), (ax_ > b.max()).mean() if np.isfinite(b.max()) else np.nan, v_['left'][k])]
                w.writerow(row)
                n_roi = len(row[:6])
                print('%s (%s cut %.2f): %d blebs | active - quiet %+.3f (blebs %+.3f..%+.3f), axon ROIs above all blebs %.0f %%, left %.0f %% | rise %+.3f (blebs %+.3f..%+.3f), above %.0f %%, left %.0f %%' % (
                    d['name'], tag, row[2], d['n_used'], row[n_roi], row[n_roi + 2], row[n_roi + 3], 100 * row[n_roi + 4], 100 * v_['left']['d_state'] / v_['P']['d_state'],
                    row[n_roi + 6], row[n_roi + 8], row[n_roi + 9], 100 * row[n_roi + 10], 100 * v_['left']['d_trans'] / v_['P']['d_trans']))


# ---------------------------------------------------------------- figure
def figure(res, res_b):
    C24, C23, C24L, INK, MUTED, style = st.C24, st.C23, st.C24L, st.INK, st.MUTED, st.style
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8})
    bb = {d['name']: d for d in res_b}
    res23 = sorted([r for r in res if r['animal'] == 'RB23'], key=lambda r: r['name']); res24 = sorted([r for r in res if r['animal'] == 'RB24'], key=lambda r: r['name'])
    order = res23 + [None] + res24; xs = {}; x = 0
    for r in order:
        if r is None: x += 1; continue
        xs[r['name']] = x; x += 1
    H = 15.85
    fig = plt.figure(figsize=(8.3, H))
    top = lambda inch: 1 - inch / H                            # figure fraction, measured from the top in inches
    fig.text(0.08, top(0.30), 'LC-axon activity when the face is still vs moving, with control blebs', fontsize=12, fontweight='bold', color=INK)
    fig.text(0.08, top(0.52), 'axons = mean dF/F of signal-like ROIs; blebs = bright non-axon spots (grey), processed the same way; %d usable recordings, blebs picked in %d' % (len(res), len(res_b)), fontsize=7.5, color=MUTED)

    # ---- definition strip: two examples
    fig.text(0.08, top(0.90), '"Quiet" = whisker-pad motion below the cut-off (dashed line, grey shading): %.2f, lower where the picture is flat.' % np.exp(OLD), fontsize=8.5, fontweight='bold', color=INK)
    fig.text(0.08, top(1.07), 'Pauses and bouts of movement shorter than 0.3 s are ignored. It says nothing about pupil or running.', fontsize=7.5, color=INK)
    ex = [(n, lab) for n, lab in EXAMPLES if n in bb]
    if ex:
        gx = fig.add_gridspec(2, len(ex), left=0.09, right=0.985, top=top(1.45), bottom=top(3.75), height_ratios=[0.8, 1.5], hspace=0.12, wspace=0.12)
        ymax = max(np.nanpercentile(bb[n]['ex']['P'], 99.5) for n, _ in ex)
        for j, (n, lab) in enumerate(ex):
            e = bb[n]['ex']; t = e['t']; ups = np.array(e['ups']); span = int(EX_LEN_S / DT)
            # the 3 minutes with the most transitions
            starts = [max(0, min(len(t) - span - 1, u - int(15 / DT))) for u in ups]
            s0 = max(starts, key=lambda s: ((ups >= s) & (ups < s + span)).sum()) if len(starts) else 0
            sl = slice(s0, s0 + span); tt = t[sl] - t[s0]
            a1 = fig.add_subplot(gx[0, j]); a2 = fig.add_subplot(gx[1, j], sharex=a1)
            for ax in (a1, a2):
                style(ax); ax.fill_between(tt, 0, 1, where=e['q'][sl], color='#E5E7EB', lw=0, transform=ax.get_xaxis_transform(), zorder=0)
            w = (e['ft'] >= t[s0]) & (e['ft'] <= t[s0] + EX_LEN_S)
            a1.plot(e['ft'][w] - t[s0], e['face'][w], color=INK, lw=0.35); a1.axhline(bb[n]['thr'], color='#B91C1C', lw=0.8, ls=(0, (4, 3))); a1.set_ylim(-1.0, 2.2)
            cut_txt = 'cut-off %.2f' % np.exp(bb[n]['thr'])
            if st.shown_old(bb[n]) is not None:
                a1.axhline(OLD, color=MUTED, lw=0.9, ls=(0, (1, 2))); cut_txt += ' (dotted: old %.2f)' % np.exp(OLD)
            a1.text(0.995, 0.02, cut_txt, transform=a1.transAxes, ha='right', va='bottom', fontsize=6, color=INK)
            a1.set_yticks(np.log(FACE_TICKS)); a1.set_yticklabels(['%g' % v for v in FACE_TICKS] if j == 0 else [])
            u_in = ups[(ups >= s0) & (ups < s0 + span)]
            a1.plot(t[u_in] - t[s0], np.full(len(u_in), 2.05), 'v', color=C24, ms=4)
            for tr in e['B']: a2.plot(tt, tr[sl], color=BLEB_C, lw=0.45, alpha=0.6)
            a2.plot(tt, e['P'][sl], color=C24, lw=1.1)
            a2.set_ylim(-0.4, ymax * 1.05); a2.set_xlim(0, EX_LEN_S); a2.set_xlabel('time (s)', labelpad=1)
            plt.setp(a1.get_xticklabels(), visible=False)
            a1.set_title('%s %s-%s %s: %s (%d blebs)' % (n[:4], n[7:9], n[9:11], n[-4:], lab, bb[n]['n_used']), fontsize=7.5, loc='left', color=INK)
            if j == 0:
                a1.set_ylabel('face motion\n(gray levels,\nlog scale)', fontsize=6.5); a2.set_ylabel('dF/F', fontsize=7)
                a2.legend(handles=[plt.Line2D([], [], color=C24, lw=1.6, label='axon mean'), plt.Line2D([], [], color=BLEB_C, lw=1.0, label='single blebs')],
                          loc='upper left', ncol=2, frameon=False, fontsize=7, handlelength=1.4, borderaxespad=0.1)
            else:
                a2.set_yticklabels([])

    # ---- the panels of the state-trend page
    gs = fig.add_gridspec(4, 6, height_ratios=[0.85, 1.25, 1.3, 1.15], hspace=0.72, wspace=1.4, left=0.09, right=0.985, top=top(4.45), bottom=top(13.65))
    lab = lambda r: r['name'][7:9] + '-' + r['name'][9:11] + '\n' + r['name'][-4:]
    axA = fig.add_subplot(gs[0, :]); style(axA)
    for r in res: axA.bar(xs[r['name']], 100 * r['quiet_frac'], color=C24 if r['animal'] == 'RB24' else C23, width=0.7)
    st.old_bars(axA, res, xs)
    axA.set_ylabel('time with face quiet (%)'); axA.set_xlim(-0.8, x - 0.2); axA.set_xticks([]); axA.set_ylim(0, 100)
    axA.set_title('A  Quiet time: present in RB24 up to 11-05, gone from 11-06 (RB23: only on day 1)', fontsize=8.5, fontweight='bold', loc='left', color=INK)

    axB = fig.add_subplot(gs[1, :]); style(axB)
    rng = np.random.default_rng(3)
    for r in res:
        xx = xs[r['name']]; col = C24 if r['animal'] == 'RB24' else C23
        if r['name'] in bb:
            m = bb[r['name']]['blebs']; nb = len(m)
            axB.plot(xx - 0.22 + rng.uniform(-0.07, 0.07, nb), [v['r_face'] for v in m], 'o', color=BLEB_C, ms=2.6, mew=0, alpha=0.8)
            axB.plot(xx + 0.22 + rng.uniform(-0.07, 0.07, nb), [v['r_pupil'] for v in m], 's', mfc='none', mec=BLEB_C, ms=2.6, mew=0.6, alpha=0.8)
        axB.plot([xx], [r['r_face']], 'o', color=col, ms=5.5, mfc=col, zorder=5)
        axB.plot([xx], [r['r_pupil']], 's', color=col, ms=5, mfc='white', mew=1.3, zorder=5)
    axB.axhline(0, color='#9CA3AF', lw=0.8); axB.set_ylabel('peak r with behaviour'); axB.set_xlim(-0.8, x - 0.2); axB.set_ylim(-0.75, 0.98)
    shown = [r for r in order if r is not None]
    axB.set_xticks([xs[r['name']] for r in shown]); axB.set_xticklabels([lab(r) for r in shown], fontsize=5.6)
    for tick, r in zip(axB.get_xticklabels(), shown):
        if r['name'] in bb: tick.set_fontweight('bold'); tick.set_bbox(dict(facecolor='#E5E7EB', edgecolor='none', pad=1.0))
    axB.set_title('B  Peak r with face (filled), pupil (open): axons high up to 11-05; single blebs (grey) go both ways', fontsize=8.5, fontweight='bold', loc='left', color=INK)
    b0 = min(xs[r['name']] for r in res24 if r['late']) - 0.5
    for ax in (axA, axB): ax.axvline(b0, color='#9CA3AF', lw=0.8, ls=(0, (3, 3)))
    axA.text(b0 + 0.2, 92, 'from 11-06', fontsize=7, color=MUTED); axA.text(-0.5, 92, 'RB23', color=C23, fontsize=8, fontweight='bold'); axA.text(xs[res24[0]['name']] - 0.4, 92, 'RB24', color=C24, fontsize=8, fontweight='bold')
    axB.text(0.995, 0.02, 'shaded dates = blebs drawn', transform=axB.transAxes, ha='right', va='bottom', fontsize=6.5, color=MUTED)

    # C: quiet vs active
    axC = fig.add_subplot(gs[2, 0:2]); style(axC)
    for d in res_b:
        for m in d['blebs']: axC.plot([0, 1], [m['quiet'], m['active']], '-', color=BLEB_C, lw=0.5, alpha=0.55, zorder=1)
    for r in res:
        if np.isfinite(r['P_quiet']) and r['quiet_frac'] > 0.05:
            axC.plot([0, 1], [r['P_quiet'], r['P_active']], '-o', color=C24 if r['animal'] == 'RB24' else C23, lw=0.9, ms=3.5, alpha=0.9, zorder=3)
    for r in res:
        if st.shown_old(r) is not None and r['old']['quiet_frac'] > 0.05: axC.plot([0, 1], [r['old']['P_quiet'], r['old']['P_active']], **st.OLD_LINE)
    axC.set_xticks([0, 1]); axC.set_xticklabels(['quiet', 'active']); axC.set_xlim(-0.3, 1.3); axC.set_ylabel('mean dF/F')
    axC.set_title('C  Lower when quiet: axons,\nnot most blebs (grey)', fontsize=8.5, fontweight='bold', loc='left', color=INK)
    # D: transitions
    axD = fig.add_subplot(gs[2, 2:4]); style(axD)
    allb = np.stack([m['trans'] for d in res_b for m in d['blebs'] if m['trans'] is not None])
    lo, med, hi = np.nanpercentile(allb, [5, 50, 95], axis=0)
    ups = [r['trans_up'] for r in res if r['trans_up'] is not None and r['n_up'] >= 4]
    for u in ups: axD.plot(WT, u, color=C24L, lw=0.7, alpha=0.8, zorder=2)
    axD.fill_between(WT, lo, hi, color=BLEB_C, alpha=0.45, lw=0, zorder=3); axD.plot(WT, med, color='#4B5563', lw=1.4, zorder=4)
    axD.plot(WT, np.nanmean(ups, 0), color=C24, lw=2, zorder=5)
    for r in res:
        if st.shown_old(r) is not None and r['old']['trans_up'] is not None and r['old']['n_up'] >= 4: axD.plot(WT, r['old']['trans_up'], color=INK, lw=0.8, ls=(0, (3, 2)), zorder=6)
    axD.axvline(0, color='#9CA3AF', lw=0.8); axD.axhline(0, color='#9CA3AF', lw=0.8); axD.set_xlabel('time from quiet -> active (s)'); axD.set_ylabel('dF/F change')
    axD.set_title('D  Rise at the transition:\naxons, not the blebs (grey)', fontsize=8.5, fontweight='bold', loc='left', color=INK)
    axD.set_ylim(-0.6, 1.4)
    axD.text(0.98, 0.02, 'blue: %d recordings\ngrey: 90 %% of %d single blebs' % (len(ups), len(allb)), transform=axD.transAxes, ha='right', va='bottom', fontsize=6, color=MUTED)
    # E: unchanged
    axE = fig.add_subplot(gs[2, 4:6]); style(axE)
    st.stim_panel(axE, res)
    axE.set_ylabel('axon dF/F rise in 3 s'); axE.set_title('E  quiet-start: stimulus (filled)\nvs spontaneous control (open)', fontsize=8.5, fontweight='bold', loc='left', color=INK)
    # F, G: unchanged
    groups = [('RB24 until 11-05', [r for r in res24 if not r['late']], C24), ('RB24 from 11-06', [r for r in res24 if r['late']], C24L), ('RB23', res23, C23)]
    W = np.arange(-10, 15.01, DT)
    for j, (b, ttl) in enumerate((('pupil', 'pupil'), ('face', 'face motion'))):
        ax = fig.add_subplot(gs[3, j * 3:(j + 1) * 3]); style(ax)
        for gname, grp, col in groups:
            A = np.stack([r['eta'][b]['avg'] for r in grp if b in r['eta']]); m = np.nanmean(A, 0); se = np.nanstd(A, 0) / np.sqrt(len(A))
            ax.fill_between(W, m - se, m + se, color=col, alpha=0.18, lw=0); ax.plot(W, m, color=col, lw=1.8, label='%s (n=%d)' % (gname, len(A)))
        ax.axvline(0, color='#9CA3AF', lw=0.8); ax.axhline(0, color='#9CA3AF', lw=0.8); ax.set_xlabel('time from axon burst (s)'); ax.set_ylabel(ttl + ' (z, baseline-subtracted)')
        ax.set_title('%s  %s around axon bursts' % ('FG'[j], ttl), fontsize=8.5, fontweight='bold', loc='left', color=INK)
        if j == 0: ax.legend(frameon=False, fontsize=7, loc='upper left')

    # ---- footnote
    names = ' / '.join(d['name'][-4:] for d in res_b)
    kept = lambda k: ' / '.join('%.0f' % (100 * d['left'][k] / d['P'][k]) if np.isfinite(d['P'][k]) else '-' for d in res_b)
    no_rise = [d['name'][-4:] for d in res_b if not np.isfinite(d['P']['d_trans'])]
    foot = ('Face motion = mean absolute pixel change between successive video frames in the whisker-pad box (gray levels, 0-255 scale), smoothed over 60 ms (SD) and drawn on a log axis. '
            'Pauses shorter than 0.3 s are joined, then bouts shorter than 0.3 s dropped; a 0.2 s analysis step is quiet when most of its frames are still.\n'
            'Quiet = below min(1.65, 1.10 x pad contrast) gray levels (contrast = edge strength of the box: the picture only); active = all other video frames. Lowered: %s.\n' % ', '.join(
                '%s-%s %s: %.2f' % (r['name'][7:9], r['name'][9:11], r['name'][-4:], np.exp(r['quiet_cut_ln'])) for r in res if r['old'] is not None) +
            ('Black dashed lines / outlines in A and C-E: the lowered recordings with the old cut-off of 1.65.\n' if st.SHOW_OLD else '') +
            'Triangles = transitions used in D (6 s quiet then 6 s active, without a break). Such unbroken stretches are rare: blue in D = %d recordings (11 with the 1 s smoothing used until 12-01). Bursts = axon mean > 3 robust SD (1-30 s band-pass). Stimulus control = same pre-state, no stimulus within -10..+6 s.\n'
            'Blebs: click-picked bright non-axon spots, spots with calcium-like transients left out. They are brighter than the axon ROIs, so they are not a perfect match. E-G have no blebs.\n'
            'Axon mean after removing what %d bleb components predict (held out), %% of the original left, %s:  active - quiet (C) %s;  rise 0-5 s (D) %s%s.\n'
            'This test can also remove real movement-related signal, because blebs follow movement too. Where little is left, motion is not excluded.'
            % (len(ups), N_COMP, names, kept('d_state'), kept('d_trans'), ' (- = %s: fewer than 3 transitions, so no rise value and no blebs in D)' % ', '.join(no_rise) if no_rise else ''))
    if 'RB24_261023_1538' in bb: foot +='\n1538: dim picture and face motion close to the cut-off, so its quiet / active split depends on the cut-off more than in the other recordings%s.' % (' (compare dashed)' if st.SHOW_OLD else '')
    foot = '\n'.join(textwrap.fill(line, 168) for line in foot.split('\n'))
    fig.text(0.08, top(14.15), foot, fontsize=6.2, color=MUTED, va='top', linespacing=1.5)
    for ext in ('png', 'pdf'): fig.savefig(os.path.join(st.OUT, 'state_trends_overview_blebs.' + ext), dpi=200)
    plt.close(fig); print('figure written')


def main():
    res = pickle.load(open(os.path.join(st.OUT, 'state_trends_results.pkl'), 'rb'))
    res_b = []
    for r in sorted(res, key=lambda r: r['name']):
        d = bleb_session(r)
        if d is not None: res_b.append(d); print('ok', r['name'], flush=True)
    assert res_b, 'no recording has picked blebs with traces'
    table(res_b)
    figure(res, res_b)


if __name__ == '__main__':
    main()
