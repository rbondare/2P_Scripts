"""State-dependent LC-axon activity across RB23 / RB24 recordings (2026-11-19).

Question (user): is there a big trend in how LC-axon activity in SC depends on the animal's state, across recordings, before going into single trials?
Input: the per-recording pickles of axon analysis/rb24_recordings (cache/, population mean dF/F `P` of the signal-like ROIs + behaviour on the 0.2 s grid) - nothing is re-extracted.
Recordings = the usable ones of plots/recording_pages/INDEX.md (no EXCL flag): RB23 x9, RB24 x18.

What is computed (all per recording, then summarised; nothing is pooled before the per-recording numbers):
  quiet state   = face still by quiet_cut.py: pad motion of every camera frame smoothed over 60 ms below the recording's cut-off, pauses / bouts shorter than
                  0.3 s joined / dropped; a 0.2 s step is quiet when most of its frames are still (2026-12-01; before: log values smoothed with SD 1 s, those
                  pages are kept in plots/state_trends/before_fine_rule/).  Cut-off: min(1.65, 1.10 x pad contrast) gray levels (2026-11-30).
                  Where it is lowered (flat picture), the values with the old one (ln 0.5 = 1.65) are kept in r['old'] and state_trends_old_new.csv.
                  The stimulus split is NOT per frame: its state is the mean of the 3 s before onset, as before.
  coupling      = peak axon-behaviour cross-correlation (from state['xc'], circular-shift null)
  burst-locked  = pupil / face / whisking / jaw / 2P shift aligned to population bursts (> 3 robust SD of the 1-30 s band-passed mean, 8 s refractory), baseline -6..-2 s, window 0..4 s,
                  null = the same burst times circularly shifted (200 draws)
  transitions   = population mean aligned to quiet -> active / active -> quiet face transitions (>= 6 s on each side)
  within-active = coupling restricted to active frames >= 8 s away from any quiet frame
  stimulus      = state-split stimulus response (dP 0-3 s vs -3-0 s) with a spontaneous matched control (same pre-state, no stimulus within -10..+6 s)
Run:  miniforge3\\envs\\suite2p_venv\\python.exe state_trends.py     -> plots/state_trends/ (figure, csv, log)
"""
import os, re, glob, pickle, csv, sys
import numpy as np
import scipy.io as sio
from scipy.ndimage import gaussian_filter1d
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import quiet_cut as qc

AX = r'c:\Users\rbondarenko\projects\2P_Scripts\axon analysis'
CACHE = os.path.join(AX, 'plots', 'rb24_recordings', 'cache')
OUT = os.path.join(AX, 'plots', 'state_trends'); os.makedirs(OUT, exist_ok=True)
INDEX = os.path.join(AX, 'plots', 'recording_pages', 'INDEX.md')
DT = 0.2; QUIET_THR = qc.OLD_CUT_LN; LATE_FROM = '2026-11-06'      # QUIET_THR: the cut-off wherever the picture does not lower it
SHOW_OLD = False   # True draws the old-cut-off values of the lowered recordings into the figures (black dashed); the csv files list both either way
# what depends on the cut-off (everything else of a recording does not)
STATE_KEYS = ('quiet_frac', 'P_quiet', 'P_active', 'pupil_quiet_minus_active_sd', 'act_min', 'r_face_active', 'r_whisk_active', 'r_pupil_active', 'trans_up', 'n_up',
              'trans_dn', 'n_dn', 'n_stim_q', 'n_stim_a', 'stim_q', 'stim_a', 'ctrl_q', 'stim_minus_ctrl', 'stim_minus_ctrl_p')
rng = np.random.default_rng(7)


def nsm(x, s):
    m = np.isfinite(x); y = np.where(m, x, 0.0)
    num = gaussian_filter1d(y, s / DT, mode='nearest'); den = gaussian_filter1d(m.astype(float), s / DT, mode='nearest')
    r = num / np.maximum(den, 1e-6); r[den < 0.05] = np.nan; return r
def bp(x, lo=1.0, hi=30.0): return nsm(x, lo) - nsm(x, hi)
def zs(v): return (v - np.nanmean(v)) / np.nanstd(v)
def corr(a, b, msk=None):
    m = np.isfinite(a) & np.isfinite(b)
    if msk is not None: m &= msk
    return np.corrcoef(a[m], b[m])[0, 1] if m.sum() > 300 else np.nan


def usable_sessions():
    txt = open(INDEX, encoding='utf-8').read().split('## No page')[0]
    return ['Animal' + m for m in re.findall(r'\[(RB2[34]_\d{6}_\d{4})\]', txt)]


def camera_face(name):
    """camera times (clock of the 2P frames) and pad motion of every camera frame, from the xs export the cache was made from"""
    for p in (os.path.join(AX, 'rb24_recordings'), os.path.join(AX, 'cross_session')):
        if p not in sys.path: sys.path.append(p)
    import rb24_common as rc
    path = next(os.path.join(d, name + '_xs.mat') for d in rc.XS_DIRS if os.path.exists(os.path.join(d, name + '_xs.mat')))
    X = sio.loadmat(path, variable_names=['tcam', 'FacePadME'], squeeze_me=True)
    return np.asarray(X['tcam'], float), np.asarray(X['FacePadME'], float)


def face_state(name, edges, thr, fc):
    """quiet and active steps of the 0.2 s grid with these `edges`; fc = ln face motion on that grid, thr = cut-off in ln units.
    The steps that carry a label are those that did before 2026-12-01; inside a short camera pause a step takes the label of the nearest step with video."""
    tc, me = camera_face(name)
    share = qc.grid_state(tc, me, np.exp(thr), edges)
    have = np.flatnonzero(np.isfinite(share)); i = np.arange(len(share))
    j = np.clip(np.searchsorted(have, i), 1, len(have) - 1)
    near = np.where(i - have[j - 1] <= have[j] - i, have[j - 1], have[j])
    fin = np.isfinite(nsm(fc, 1.0)); q = fin & (share[near] < 0.5)
    return q, fin & ~q


def analyse(name, thr=QUIET_THR, gen=None):
    gen = rng if gen is None else gen
    R = pickle.load(open(os.path.join(CACHE, name + '.pkl'), 'rb')); st = R['state']
    nm = name.replace('Animal', ''); date = R['meta']['date']
    out = dict(name=nm, animal=nm[:4], date=date, late=date >= LATE_FROM, group=R['meta']['group'], codec=R['meta']['codec'], minutes=float(R['dur_min']), n_sig=R['n_sig'])
    for b in ('face', 'whisk', 'jaw', 'pupil'):
        x = st['xc'].get(b); out['r_' + b] = float(x['peak_r']) if x else np.nan; out['lag_' + b] = float(x['peak_lag_s']) if x else np.nan; out['p_' + b] = float(x['p']) if x else np.nan
    P = np.asarray(R['P'], float); Pb = bp(P); n = len(P)
    beh = {k: np.asarray(v, float) for k, v in R['beh'].items()}
    fc = beh['face']
    edges = float(R['t_abs0']) - DT / 2 + DT * np.arange(n + 1)              # R['t'] counts from the centre of the first step
    q, a = face_state(name, edges, thr, fc); fin = q | a
    out['quiet_frac'] = float(q.sum() / fin.sum()); out['face_p5'], out['face_p50'], out['face_p95'] = [float(v) for v in np.nanpercentile(fc, [5, 50, 95])]
    Ps = nsm(P, 0.4)
    out['P_quiet'] = float(np.nanmean(Ps[q])) if q.sum() > 50 else np.nan; out['P_active'] = float(np.nanmean(Ps[a]))
    pu = beh['pupil']; out['pupil_quiet_minus_active_sd'] = float((np.nanmean(pu[q]) - np.nanmean(pu[a])) / np.nanstd(pu)) if q.sum() > 50 else np.nan
    # within-active coupling
    qd = gaussian_filter1d(q.astype(float), 8 / DT * 0.6) > 0.02; act = fin & ~qd; lag = int(1 / DT)
    fb = bp(fc); pb = bp(beh['pupil']); wb = bp(beh['whisk'])
    out['act_min'] = float(act.sum() * DT / 60)
    out['r_face_active'] = corr(Pb, fb, act); out['r_whisk_active'] = corr(Pb, wb, act)
    out['r_pupil_active'] = corr(Pb[:-lag], pb[lag:], act[:-lag])
    # burst-locked
    sd = 1.4826 * np.nanmedian(np.abs(Pb - np.nanmedian(Pb))); Pe = nsm(P, 0.5) - nsm(P, 30); ok = np.isfinite(Pe)
    up = np.flatnonzero((Pe[1:] > 3 * sd) & (Pe[:-1] <= 3 * sd) & ok[1:] & ok[:-1]); ev = []; last = -1e9
    for u in up:
        if u - last > 8 / DT: ev.append(u); last = u
    i0, i1 = int(10 / DT), int(15 / DT); ev = np.array([e for e in ev if i0 <= e < n - i1]); W = np.arange(-10, 15.01, DT)
    out['n_burst'] = len(ev); out['bursts_per_min'] = len(ev) / (np.isfinite(Pb).sum() * DT / 60); out['eta'] = {}
    if len(ev) >= 5:
        for b in ('pupil', 'face', 'whisk', 'jaw', 'shift'):
            if b not in beh: continue
            v = zs(nsm(beh[b], 0.5) - nsm(beh[b], 30)) if b == 'pupil' else zs(bp(beh[b]))
            def eta(idx):
                A = np.stack([v[i - i0:i + i1 + 1] for i in idx]); return A - np.nanmean(A[:, (W >= -6) & (W < -2)], 1, keepdims=True)
            avg = np.nanmean(eta(ev), 0); win = (W >= 0) & (W <= 4); eff = float(np.nanmean(avg[win])); nu = []
            for _ in range(200):
                sh = gen.integers(int(60 / DT), n - int(60 / DT)); idx = (ev + sh) % n; idx = idx[(idx >= i0) & (idx < n - i1)]
                if len(idx) >= 4: nu.append(np.nanmean(eta(idx)[:, win]))
            nu = np.array(nu); out['eta'][b] = dict(avg=avg, eff=eff, z=float((eff - nu.mean()) / nu.std()))
    # quiet <-> active transitions
    k = int(6.0 / DT); cq = np.convolve(q.astype(int), np.ones(k, int), 'full')[:n]; ca = np.convolve(a.astype(int), np.ones(k, int), 'full')[:n]
    ups, dns = [], []
    for i in range(k, n - k):
        if q[i - 1] and a[i] and cq[i - 1] == k and ca[i + k - 1] == k: ups.append(i)
        if a[i - 1] and q[i] and ca[i - 1] == k and cq[i + k - 1] == k: dns.append(i)
    Wt = np.arange(-15, 25.01, DT); j0, j1 = int(15 / DT), int(25 / DT)
    def tavg(idx):
        idx = [i for i in idx if i - j0 >= 0 and i + j1 < n]
        if len(idx) < 3: return None, len(idx)
        A = np.stack([Ps[i - j0:i + j1 + 1] for i in idx]); A = A - np.nanmean(A[:, (Wt >= -12) & (Wt < -3)], 1, keepdims=True); return np.nanmean(A, 0), len(idx)
    out['trans_up'], out['n_up'] = tavg(ups); out['trans_dn'], out['n_dn'] = tavg(dns)
    # state-split stimulus response with spontaneous control
    t = np.asarray(R['t'], float); on = np.asarray(R['stim']['on_t'], float); key = np.asarray(R['stim']['on_key'])
    sidx = np.round((on[key != 'spont'] - t[0]) / DT).astype(int); k3 = int(3 / DT)
    fs5 = nsm(fc, 0.5)
    def feat(i): return np.nanmean(Ps[i:i + k3]) - np.nanmean(Ps[i - k3:i]), np.nanmean(fs5[i - k3:i])
    si = [i for i in sidx if k3 <= i < n - k3]; S_ = np.array([feat(i) for i in si]) if si else np.zeros((0, 2)); S_ = S_[np.isfinite(S_).all(1)] if len(S_) else S_
    out['stim_q'] = np.nan; out['stim_a'] = np.nan; out['ctrl_q'] = np.nan; out['stim_minus_ctrl'] = np.nan; out['stim_minus_ctrl_p'] = np.nan; out['n_stim_q'] = 0; out['n_stim_a'] = 0
    if len(S_):
        sq, sa = S_[S_[:, 1] < thr, 0], S_[S_[:, 1] >= thr, 0]; out['n_stim_q'] = len(sq); out['n_stim_a'] = len(sa)
        out['stim_q'] = float(sq.mean()) if len(sq) else np.nan; out['stim_a'] = float(sa.mean()) if len(sa) else np.nan
        excl = np.zeros(n, bool)
        for i in sidx: excl[max(0, i - int(10 / DT)):min(n, i + int(6 / DT))] = True
        C_ = np.array([feat(i) for i in range(k3, n - k3, 5) if not excl[i]]); C_ = C_[np.isfinite(C_).all(1)]; cq = C_[C_[:, 1] < thr, 0] if len(C_) else np.array([])
        if len(sq) >= 8 and len(cq) >= 30:
            out['ctrl_q'] = float(cq.mean()); d = sq.mean() - cq.mean()
            bt = np.array([sq[gen.integers(0, len(sq), len(sq))].mean() - cq[gen.integers(0, len(cq), len(cq))].mean() for _ in range(3000)])
            out['stim_minus_ctrl'] = float(d); out['stim_minus_ctrl_p'] = float(2 * min((bt <= 0).mean(), (bt >= 0).mean()))
    return out


def with_cut(name):
    """the recording with its cut-off.  Where that is lowered, the old-cut-off run comes first and draws from the shared generator exactly as before (so no
    other recording changes); the new run has its own generator, and its cut-off-dependent values replace the old ones, which are kept in r['old']."""
    r = analyse(name); thr = qc.cut_ln(name); r['quiet_cut_ln'] = thr; r['old'] = None
    if qc.lowered(name):
        new = analyse(name, thr, np.random.default_rng(7))
        r['old'] = {k: r[k] for k in STATE_KEYS}; r.update({k: new[k] for k in STATE_KEYS})
    return r


def main():
    names = usable_sessions(); res = []
    for nm in names:
        try: res.append(with_cut(nm)); print('ok', nm, flush=True)
        except Exception as e: print('FAIL', nm, type(e).__name__, e)
    pickle.dump(res, open(os.path.join(OUT, 'state_trends_results.pkl'), 'wb'))
    keys = ['name', 'animal', 'date', 'late', 'group', 'codec', 'minutes', 'n_sig', 'quiet_frac', 'face_p5', 'face_p50', 'face_p95', 'r_face', 'lag_face', 'p_face', 'r_whisk', 'lag_whisk', 'r_jaw', 'r_pupil', 'lag_pupil', 'p_pupil',
            'r_face_active', 'r_whisk_active', 'r_pupil_active', 'act_min', 'P_quiet', 'P_active', 'pupil_quiet_minus_active_sd', 'n_burst', 'bursts_per_min', 'n_stim_q', 'n_stim_a', 'stim_q', 'stim_a', 'ctrl_q', 'stim_minus_ctrl', 'stim_minus_ctrl_p']
    with open(os.path.join(OUT, 'state_trends_table.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(keys + ['eta_pupil', 'eta_pupil_z', 'eta_face', 'eta_face_z', 'eta_whisk', 'eta_whisk_z', 'eta_shift', 'eta_shift_z', 'quiet_cut_gray_levels'])
        for r in res:
            row = [r[k] if not isinstance(r[k], float) else round(r[k], 3) for k in keys]
            for b in ('pupil', 'face', 'whisk', 'shift'):
                e = r['eta'].get(b); row += [round(e['eff'], 3), round(e['z'], 2)] if e else ['', '']
            w.writerow(row + [round(float(np.exp(r['quiet_cut_ln'])), 2)])
    scalar = [k for k in STATE_KEYS if k not in ('trans_up', 'trans_dn')]
    with open(os.path.join(OUT, 'state_trends_old_new.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['name', 'cut', 'cut_gray_levels'] + scalar)
        for r in res:
            if r['old'] is None: continue
            for tag, d, thr in (('old', r['old'], QUIET_THR), ('new', r, r['quiet_cut_ln'])):
                w.writerow([r['name'], tag, round(float(np.exp(thr)), 2)] + [round(d[k], 3) if isinstance(d[k], float) else d[k] for k in scalar])
    stim_split(res)
    figure(res)


def stim_split(res):
    """per recording and stimulus type with >= 5 trials in each state: mean axon rise (0..3 s minus -3..0 s) after quiet-start and after active-start trials,
    quiet = the 3 s before onset (face smoothed 0.5 s) below the cut-off.  No spontaneous control here: that is stim_minus_ctrl of the main table."""
    rows = []
    for r in res:
        R = pickle.load(open(os.path.join(CACHE, 'Animal' + r['name'] + '.pkl'), 'rb'))
        P = nsm(np.asarray(R['P'], float), 0.4); fs = nsm(np.asarray(R['beh']['face'], float), 0.5); t = np.asarray(R['t'], float)
        on = np.asarray(R['stim']['on_t'], float); key = np.asarray(R['stim']['on_key']); k3 = int(3 / DT)
        for k in sorted(set(key) - {'spont'}):
            idx = np.round((on[key == k] - t[0]) / DT).astype(int); idx = idx[(idx >= int(10 / DT)) & (idx < len(P) - int(10 / DT))]
            pre = np.array([np.nanmean(fs[i - k3:i]) for i in idx]); dP = np.array([np.nanmean(P[i:i + k3]) - np.nanmean(P[i - k3:i]) for i in idx])
            ok = np.isfinite(pre) & np.isfinite(dP); pre, dP = pre[ok], dP[ok]
            for tag, thr in (('new', r['quiet_cut_ln']),) + ((('old', QUIET_THR),) if r['old'] is not None else ()):
                q = pre < thr
                if q.sum() >= 5 and (~q).sum() >= 5:
                    rows.append([r['name'], str(k), tag, round(float(np.exp(thr)), 2), int(q.sum()), int((~q).sum()), round(float(dP[q].mean()), 3), round(float(dP[~q].mean()), 3)])
    with open(os.path.join(OUT, 'state_trends_stim_split.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['name', 'stimulus', 'cut', 'cut_gray_levels', 'n_quiet_start', 'n_active_start', 'rise_quiet_start', 'rise_active_start']); w.writerows(rows)
    for label, use in (('with the cut-off', [x for x in rows if x[2] == 'new']),
                       ('with the old cut-off for all', [x for x in rows if x[2] == 'old' or all(r['old'] is None for r in res if r['name'] == x[0])])):
        print('stimulus split %s: quiet-start rises more in %d of %d stimulus x recording comparisons' % (label, sum(x[6] > x[7] for x in use), len(use)))


C24, C23 ='#1B4F8A', '#C2742B'; C24L = '#7FA6D6'
INK, MUTED, GRID = '#1F2937', '#6B7280', '#E5E7EB'
BEH = dict(pupil='#C2185B', face='#222222')


def style(ax):
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
    for s in ('left', 'bottom'): ax.spines[s].set_color('#9CA3AF')
    ax.tick_params(colors=INK, labelsize=7.5, length=3); ax.xaxis.label.set_color(INK); ax.yaxis.label.set_color(INK)


OLD_LINE = dict(color=INK, lw=0.8, ls=(0, (3, 2)), marker='o', ms=3.5, mfc='white', mew=0.8, zorder=4)


def shown_old(r):
    """the old-cut-off values of a recording, when the figures are to show them"""
    return r['old'] if SHOW_OLD else None


def old_bars(ax, res, xs):
    """quiet time with the old cut-off, as a dashed outline around the new bar"""
    old = [r for r in res if shown_old(r) is not None]
    for r in old: ax.bar(xs[r['name']], 100 * r['old']['quiet_frac'], width=0.7, fill=False, edgecolor=INK, lw=0.9, ls='--')
    if old: ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, fill=False, edgecolor=INK, ls='--', label='with the old cut-off (1.65)')], frameon=False, fontsize=7, loc='upper right', bbox_to_anchor=(1.0, 0.82))


def stim_panel(ax, res):
    """quiet-start stimulus against its control, one column per recording (with SHOW_OLD, a second, 'old' column where the cut-off is lowered)"""
    cols = []
    for r in sorted(res, key=lambda r: r['name']):
        for tag, d in (('', r), (' old', shown_old(r))):
            if d is not None and np.isfinite(d['stim_minus_ctrl']): cols.append((r, tag, d))
    for i, (r, tag, d) in enumerate(cols):
        col = INK if tag else (C24 if r['animal'] == 'RB24' else C23)
        ax.plot([i, i], [d['ctrl_q'], d['stim_q']], color='#9CA3AF', lw=1, ls=(0, (2, 1)) if tag else '-')
        ax.plot([i], [d['ctrl_q']], 'o', color='white', mec=col, mew=1.2, ms=5); ax.plot([i], [d['stim_q']], 'o', color=col, ms=5)
    ax.set_xticks(range(len(cols))); ax.set_xticklabels([r['name'][:4] + ' ' + r['name'][7:9] + '-' + r['name'][9:11] + tag for r, tag, d in cols], fontsize=5.5, rotation=90)
    ax.axhline(0, color='#9CA3AF', lw=0.8)


def figure(res):
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8})
    res23 = sorted([r for r in res if r['animal'] == 'RB23'], key=lambda r: r['name']); res24 = sorted([r for r in res if r['animal'] == 'RB24'], key=lambda r: r['name'])
    order = res23 + [None] + res24; xs = {}; x = 0
    for r in order:
        if r is None: x += 1; continue
        xs[r['name']] = x; x += 1
    fig = plt.figure(figsize=(8.3, 11.2)); gs = fig.add_gridspec(4, 6, height_ratios=[1.0, 1.15, 1.25, 1.25], hspace=0.78, wspace=1.4, left=0.09, right=0.985, top=0.935, bottom=0.09)
    fig.text(0.08, 0.972, 'State-dependent LC-axon activity: one number per recording (RB23, RB24)', fontsize=12, fontweight='bold', color=INK)
    fig.text(0.08, 0.953, 'population mean dF/F of signal-like ROIs vs face and pupil; 27 usable recordings, one number per recording', fontsize=8, color=MUTED)
    lab = lambda r: r['name'][7:9] + '-' + r['name'][9:11] + '\n' + r['name'][-4:]
    # A quiet fraction
    axA = fig.add_subplot(gs[0, :]); style(axA)
    for r in res: axA.bar(xs[r['name']], 100 * r['quiet_frac'], color=C24 if r['animal'] == 'RB24' else C23, width=0.7)
    old_bars(axA, res, xs)
    axA.set_ylabel('time with face quiet (%)'); axA.set_xlim(-0.8, x - 0.2); axA.set_xticks([])
    axA.text(0.0, 1.03, 'A  Face-quiet state: present in RB24 up to 11-05, gone from 11-06 (RB23: only on day 1)', transform=axA.transAxes, fontsize=8.5, fontweight='bold', color=INK)
    # B coupling
    axB = fig.add_subplot(gs[1, :]); style(axB)
    for r in res:
        xx = xs[r['name']]; col = C24 if r['animal'] == 'RB24' else C23
        axB.plot([xx], [r['r_face']], 'o', color=col, ms=5.5, mfc=col)
        axB.plot([xx], [r['r_pupil']], 's', color=col, ms=5, mfc='white', mew=1.3)
    axB.axhline(0, color='#9CA3AF', lw=0.8); axB.set_ylabel('peak r, axon mean vs behaviour'); axB.set_xlim(-0.8, x - 0.2); axB.set_ylim(-0.5, 0.95)
    axB.set_xticks([xs[r['name']] for r in order if r is not None]); axB.set_xticklabels([lab(r) for r in order if r is not None], fontsize=5.6)
    axB.text(0.0, 1.05, 'B  Peak r with face (filled) and pupil (open): strong in RB24 to 11-05, weak in RB23, ~0 after', transform=axB.transAxes, fontsize=8.5, fontweight='bold', color=INK)
    b0 = min(xs[r['name']] for r in res24 if r['late']) - 0.5
    for ax in (axA, axB): ax.axvline(b0, color='#9CA3AF', lw=0.8, ls=(0, (3, 3)))
    axA.text(b0 + 0.2, 92, 'from 11-06', fontsize=7, color=MUTED); axA.text(min(xs.values()) - 0.5, 92, 'RB23', color=C23, fontsize=8, fontweight='bold'); axA.text(xs[res24[0]['name']] - 0.4, 92, 'RB24', color=C24, fontsize=8, fontweight='bold')
    axA.set_ylim(0, 100)
    # C: P quiet vs active
    axC = fig.add_subplot(gs[2, 0:2]); style(axC)
    for r in res:
        if np.isfinite(r['P_quiet']) and r['quiet_frac'] > 0.05:
            axC.plot([0, 1], [r['P_quiet'], r['P_active']], '-o', color=C24 if r['animal'] == 'RB24' else C23, lw=0.9, ms=3.5, alpha=0.85)
    for r in res:
        if shown_old(r) is not None and r['old']['quiet_frac'] > 0.05: axC.plot([0, 1], [r['old']['P_quiet'], r['old']['P_active']], **OLD_LINE)
    axC.set_xticks([0, 1]); axC.set_xticklabels(['quiet', 'active']); axC.set_xlim(-0.3, 1.3); axC.set_ylabel('axon mean dF/F'); axC.set_title('C  lower when quiet\n(recordings with > 5% quiet)', fontsize=8.5, fontweight='bold', loc='left', color=INK)
    # D transitions
    axD = fig.add_subplot(gs[2, 2:4]); style(axD); Wt = np.arange(-15, 25.01, DT)
    ups = [r['trans_up'] for r in res if r['trans_up'] is not None and r['n_up'] >= 4]
    for u in ups: axD.plot(Wt, u, color=C24L, lw=0.7, alpha=0.8)
    if ups: axD.plot(Wt, np.nanmean(ups, 0), color=C24, lw=2)
    for r in res:
        if shown_old(r) is not None and r['old']['trans_up'] is not None and r['old']['n_up'] >= 4: axD.plot(Wt, r['old']['trans_up'], color=INK, lw=0.8, ls=(0, (3, 2)))
    axD.axvline(0, color='#9CA3AF', lw=0.8); axD.axhline(0, color='#9CA3AF', lw=0.8); axD.set_xlabel('time from quiet -> active (s)'); axD.set_ylabel('axon mean dF/F change')
    axD.set_title('D  rises at the transition\n(%d recordings, thin = one)' % len(ups), fontsize=8.5, fontweight='bold', loc='left', color=INK)
    # E stimulus split
    axE = fig.add_subplot(gs[2, 4:6]); style(axE)
    stim_panel(axE, res)
    axE.set_ylabel('axon dF/F rise in 3 s'); axE.set_title('E  quiet-start: stimulus (filled)\nvs spontaneous control (open)', fontsize=8.5, fontweight='bold', loc='left', color=INK)
    # F burst-locked pupil / face by group
    groups = [('RB24 until 11-05', [r for r in res24 if not r['late']], C24, '-'), ('RB24 from 11-06', [r for r in res24 if r['late']], C24L, '-'), ('RB23', res23, C23, '-')]
    W = np.arange(-10, 15.01, DT)
    for j, (b, ttl) in enumerate((('pupil', 'pupil'), ('face', 'face motion'))):
        ax = fig.add_subplot(gs[3, j * 3:(j + 1) * 3]); style(ax)
        for gname, grp, col, ls in groups:
            A = np.stack([r['eta'][b]['avg'] for r in grp if b in r['eta']]); m = np.nanmean(A, 0); se = np.nanstd(A, 0) / np.sqrt(len(A))
            ax.fill_between(W, m - se, m + se, color=col, alpha=0.18, lw=0); ax.plot(W, m, color=col, lw=1.8, ls=ls, label='%s (n=%d)' % (gname, len(A)))
        ax.axvline(0, color='#9CA3AF', lw=0.8); ax.axhline(0, color='#9CA3AF', lw=0.8); ax.set_xlabel('time from axon burst (s)'); ax.set_ylabel(ttl + ' (z, baseline-subtracted)')
        ax.set_title('F  %s around axon bursts' % ttl if j == 0 else 'G  %s around axon bursts' % ttl, fontsize=8.5, fontweight='bold', loc='left', color=INK)
        if j == 0: ax.legend(frameon=False, fontsize=7, loc='upper left')
    fig.text(0.09, 0.002, 'quiet: face motion (smoothed over 60 ms; pauses / bouts under 0.3 s ignored) below min(1.65, 1.10 x pad contrast) gray levels, contrast = edge strength\nof the whisker-pad box%s; D: few stretches stay unbroken for 6 s, so it has few recordings (11 with the 1 s smoothing used until 12-01);\nbursts = population mean > 3 robust SD (1-30 s band-pass), 8 s refractory; transitions need 6 s each side;\n' % ('; black dashed = lowered recordings with the old 1.65' if SHOW_OLD else '') +
             'stimulus control = same pre-state, no stimulus within -10..+6 s. RB23 whisking index points the opposite way (not shown).', fontsize=6.2, color=MUTED)
    for ext in ('png', 'pdf'): fig.savefig(os.path.join(OUT, 'state_trends_overview.' + ext), dpi=200)
    plt.close(fig); print('figure written')


if __name__ == '__main__':
    main()
