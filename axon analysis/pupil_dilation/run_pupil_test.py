"""Test of the pupil-dilation events (pupil_events.py) against the axon population mean, per recording.   usage: python run_pupil_test.py [session ...]
Outputs axon analysis/plots/pupil_dilation/:  <recording>/1_detection.png, 2_events_axons.png, 3_stimulus_trials.png; summary.png; events.csv; recordings.csv

Fixed before looking at axon results:  axon = mean best dF/F of the signal-like ROIs (5 Hz grid); event windows relative to the dilation start:
plot -3..+5 s, baseline -2.5..-1.5 s, response -1..+1.5 s (starts before the pupil because the axons lead it).  Stimulus trials: baseline -1..0 s, response 0..+2.5 s.
Null = the same event times circularly shifted by a common random offset (>= 60 s), 500 draws.  Nothing is pooled across recordings.
"""
import sys, os, csv, warnings, zlib, traceback, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import rankdata
HERE = os.path.dirname(os.path.abspath(__file__)); AX = os.path.dirname(HERE)
for d in ('recording_figures', 'rb24_recordings', 'paper_figures', 'cross_session'): sys.path.insert(0, os.path.join(AX, d))
sys.path.insert(0, HERE)
import rec_data as rd
from rb24_common import Sess, xc, DT
import pupil_events as pe

warnings.filterwarnings('ignore', category=RuntimeWarning)
OUT = os.path.join(AX, 'plots', 'pupil_dilation'); os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({'font.family': 'Arial', 'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False})

OFF = np.arange(-15, 26); REL = OFF * DT                                 # -3 .. +5 s
BASE = (REL >= -2.5 - 1e-6) & (REL < -1.5 - 1e-6); RESP = (REL >= -1.0 - 1e-6) & (REL < 1.5 - 1e-6)
RELP = np.round(np.arange(-3, 5.001, 0.1), 2)
N_SHIFT = 500
CCOL = {'spontaneous': '#15803D', 'time-locked': '#D55E00', 'screen luminance': '#0072B2', 'during stimulation': '#6B7280'}
TCOL = ['#5B2A86', '#1F9E89', '#E69F00']          # small, middle, large start (follows the viridis size colours)
GROUPS = [('spont_still', 'spontaneous, still'), ('spont_moving', 'spontaneous, moving'), ('locked', 'time-locked to stimulus'), ('screen', 'screen luminance')]
ALLG = ['all', 'spont', 'spont_still', 'spont_moving', 'locked', 'screen', 'during']


def short(nm): return nm.replace('Animal', '')


def group_mask(ev, g):
    c = np.array([e['cls'] for e in ev]); st = np.array([e['still'] is True for e in ev]); mv = np.array([e['still'] is False for e in ev])
    return {'all': np.ones(len(ev), bool), 'spont': c == 'spontaneous', 'spont_still': (c == 'spontaneous') & st, 'spont_moving': (c == 'spontaneous') & mv,
            'locked': c == 'time-locked', 'screen': c == 'screen luminance', 'during': c == 'during stimulation'}[g]


def windows(P):
    """P on the grid -> W (bins x REL), baseline per bin, response minus baseline per bin (NaN if < 80 % of a window is finite)"""
    n = len(P); I = np.arange(n)[:, None] + OFF[None, :]
    W = np.where((I >= 0) & (I < n), P[np.clip(I, 0, n - 1)], np.nan)

    def wmean(m):
        v = np.nanmean(W[:, m], 1); v[np.isfinite(W[:, m]).mean(1) < 0.8] = np.nan; return v
    base = wmean(BASE); return W, base, wmean(RESP) - base


def pval(obs, null):
    null = null[np.isfinite(null)]
    if not np.isfinite(obs) or len(null) < 50: return np.nan
    c = null.mean(); return float((1 + (np.abs(null - c) >= abs(obs - c)).sum()) / (1 + len(null)))


def corr(a, b):
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 10: return np.nan
    return float(np.corrcoef(rankdata(a[m]), rankdata(b[m]))[0, 1])


def stats_group(idx, rise, terc, R_all, W_all, base_all, rng):
    n = len(R_all); sh = rng.integers(300, n - 300, N_SHIFT); J = (idx[None, :] + sh[:, None]) % n
    R = R_all[idx]; RN = R_all[J]
    out = dict(n=int(np.isfinite(R).sum()), R=float(np.nanmean(R)))
    out['R_null'] = float(np.nanmean(RN)); out['p'] = pval(out['R'], np.nanmean(RN, 1))
    out['rho'] = corr(rise, R); out['rho_p'] = pval(out['rho'], np.array([corr(rise, r) for r in RN]))
    hi, lo = terc == 2, terc == 0
    if hi.sum() >= 5 and lo.sum() >= 5:
        out['large_minus_small'] = float(np.nanmean(R[hi]) - np.nanmean(R[lo]))
        out['large_minus_small_p'] = pval(out['large_minus_small'], np.nanmean(RN[:, hi], 1) - np.nanmean(RN[:, lo], 1))
    else: out['large_minus_small'] = out['large_minus_small_p'] = np.nan
    return out


def xcorr(P, x, lags, rng, n_null=200):
    """r(lag) = corr(P(t), x(t + lag)); null = max |r| over the lags for circularly shifted x"""
    def curve(y):
        out = []
        for k in lags:
            a, b = (P[:len(P) - k], y[k:]) if k >= 0 else (P[-k:], y[:len(y) + k])
            m = np.isfinite(a) & np.isfinite(b); out.append(np.corrcoef(a[m], b[m])[0, 1] if m.sum() > 300 else np.nan)
        return np.array(out)
    r = curve(x); nul = [np.nanmax(np.abs(curve(np.roll(x, rng.integers(300, len(x) - 300))))) for _ in range(n_null)]
    return r, float(np.nanpercentile(nul, 95))


def strip(ax, v, cmap, label, vmin=None, vmax=None):
    ax.imshow(np.asarray(v, float)[:, None], aspect='auto', cmap=cmap, interpolation='nearest', vmin=vmin, vmax=vmax)
    ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel(label, rotation=90, fontsize=6)
    for s in ax.spines.values(): s.set_visible(False)


def page_detection(nm, tr, ev, S, note):
    t = tr['t'] - S.X['tca'][0]; s = tr['s']; on, key, span, bkey = pe.stimuli(S.X)
    nrow = 6; edges = np.linspace(np.nanmin(t), np.nanmax(t), nrow + 1)
    fig = plt.figure(figsize=(16, 15)); gs = fig.add_gridspec(nrow + 1, 3, height_ratios=[1] * nrow + [0.9], hspace=0.45, left=0.04, right=0.99, top=0.945, bottom=0.04)
    for r in range(nrow):
        ax = fig.add_subplot(gs[r, :]); a, b = edges[r], edges[r + 1]; m = (t >= a) & (t <= b)
        ax.plot(t, np.where(m & ~np.r_[False, np.diff(t) > pe.MAX_GAP_S], s, np.nan), color='0.65', lw=0.6)
        for e in ev:
            if a <= t[e['i']] <= b:
                ax.plot(t[e['i']:e['peak'] + 1], s[e['i']:e['peak'] + 1], color=CCOL[e['cls']], lw=1.2)
                ax.plot(t[e['i']], s[e['i']], 'o', ms=3, mew=0.8, mec=CCOL[e['cls']], mfc=CCOL[e['cls']] if e['still'] is True else 'white')
        for o in on - S.X['tca'][0]:
            if a < o < b: ax.axvline(o, color='k', lw=0.35, ls=':')
        for k, (x0, x1) in zip(bkey, span - S.X['tca'][0]):
            if x1 > a and x0 < b: ax.text(max(x0, a), 1.0, k, transform=ax.get_xaxis_transform(), fontsize=6, va='bottom', color='0.35')
        ax.set_xlim(a, b); ax.set_ylabel('diameter (% max)')
    ax.set_xlabel('time from the first imaging frame (s)')
    for j, (k, lab, bins) in enumerate((('pre', 'diameter at start (% max)', np.arange(0, 105, 4)), ('rise', 'rise size (% max)', np.arange(0, 51, 2)), ('dur', 'duration start -> peak (s)', np.arange(0, 15.5, 0.5)))):
        ax = fig.add_subplot(gs[nrow, j])
        data = [[e[k] for e in ev if e['cls'] == c] for c in pe.CLASSES]
        ax.hist(data, bins=bins, stacked=True, color=[CCOL[c] for c in pe.CLASSES], label=pe.CLASSES); ax.set_xlabel(lab); ax.set_ylabel('events')
        if j == 2: ax.legend(frameon=False, fontsize=7)
    cnt = ', '.join('%s %d' % (c, sum(e['cls'] == c for e in ev)) for c in pe.CLASSES)
    fig.suptitle('%s | %d dilations (%s) | still %d, moving %d | dot = start, filled = still | dotted = stimulus onsets%s' % (
        short(nm), len(ev), cnt, sum(e['still'] is True for e in ev), sum(e['still'] is False for e in ev), note), fontsize=9)
    return fig


BLOCK_ORDER = ['spont', 'flash', 'fff', 'bar', 'loom_expand', 'loom_recede', 'square']
RCOL = ['#3B0F70', '#B73779', '#FC8961']          # small, middle, large rise (follows the magma rise strip)


def heat(fig, spec, M, vmin, vmax, cmap, xlim, title, unit, strips=(), seps=()):
    """one heatmap with narrow side strips on the left and its own colour bar on the right.  strips = [(values, cmap, vmin, vmax, label)]"""
    sub = spec.subgridspec(1, 4, width_ratios=[1, 1, 22, 0.9], wspace=0.07)
    for j in range(2):
        ax = fig.add_subplot(sub[j])
        if j < len(strips): v, cm, lo, hi, lab = strips[j]; strip(ax, v, cm, lab, lo, hi)
        else: ax.axis('off')
    ax = fig.add_subplot(sub[2])
    im = ax.imshow(M, aspect='auto', cmap=cmap, vmin=vmin, vmax=vmax, extent=[xlim[0], xlim[1], len(M), 0], interpolation='antialiased')
    ax.axvline(0, color='k', lw=0.7, ls='--'); ax.set_yticks([]); ax.set_title(title, fontsize=8.5)
    for y in seps: ax.axhline(y, color='k', lw=0.9)
    cb = fig.colorbar(im, cax=fig.add_subplot(sub[3])); cb.ax.tick_params(labelsize=6.5, length=2); cb.set_label(unit, fontsize=7, labelpad=1)
    return ax


def overlay(ax, t, M, terc, cols, names, title, xlim, windows=False):
    """one plot with the three thirds on top of each other: line = mean, band = +-SEM across events / trials"""
    for k in range(3):
        A = M[terc == k]; n = len(A)
        if n < 3: continue
        m = np.nanmean(A, 0); sem = np.nanstd(A, 0, ddof=1) / np.sqrt(np.maximum(np.isfinite(A).sum(0), 1))
        ax.fill_between(t, m - sem, m + sem, color=cols[k], alpha=0.25, lw=0); ax.plot(t, m, color=cols[k], lw=1.6, label='%s, n %d' % (names[k], n))
    if windows:                                                          # thin bars along the bottom: response window (brown) and baseline (grey)
        ax.axvspan(-1.0, 1.5, ymin=0, ymax=0.035, color='#92400E', lw=0); ax.axvspan(-2.5, -1.5, ymin=0, ymax=0.035, color='#9CA3AF', lw=0)
    ax.axvline(0, color='k', lw=0.7, ls='--'); ax.axhline(0, color='0.6', lw=0.5); ax.set_xlim(*xlim); ax.tick_params(labelsize=7)
    ax.set_title(title, fontsize=8.5, fontweight='bold', loc='left', pad=17)
    ax.legend(loc='lower left', bbox_to_anchor=(0, 1.0), ncol=3, frameon=False, fontsize=7, handlelength=1.3, columnspacing=1.0, borderaxespad=0.1)


def pooled(ax, t, M, title, base_win, resp_win):
    """all events / trials together (the three size groups combined): one axon trace, mean +- SEM"""
    m = np.nanmean(M, 0); sem = np.nanstd(M, 0, ddof=1) / np.sqrt(np.maximum(np.isfinite(M).sum(0), 1))
    ax.fill_between(t, m - sem, m + sem, color='0.35', alpha=0.28, lw=0); ax.plot(t, m, color='k', lw=1.7)
    for (a, b), col in ((base_win, '#9CA3AF'), (resp_win, '#92400E')): ax.axvspan(a, b, ymin=0, ymax=0.035, color=col, lw=0)
    ax.axvline(0, color='k', lw=0.7, ls='--'); ax.axhline(0, color='0.6', lw=0.5); ax.set_xlim(t[0], t[-1]); ax.tick_params(labelsize=7)
    ax.set_title(title, fontsize=8.5, fontweight='bold', loc='left')


def nice(v, floor): return float(max(floor, np.ceil(np.nanpercentile(np.abs(v), 98))))


def page_events(nm, ev, res, Wp, W_all, base_all, R_all, Fz, note):
    shown = [(g, lab) for g, lab in GROUPS if group_mask(ev, g).sum() >= 10]
    if not shown: return None
    nc = max(len(shown), 2)
    fig = plt.figure(figsize=(5.6 * nc + 0.6, 31.5))
    outer = fig.add_gridspec(9, nc, height_ratios=[2.7, 2.7, 2.7, 1.8, 1.8, 1.4, 1.8, 1.5, 1.8], hspace=0.45, wspace=0.28, left=0.05, right=0.96, top=0.95, bottom=0.025)
    pre = np.array([e['pre'] for e in ev]); rise = np.array([e['rise'] for e in ev])
    terc = np.array([e['pre_terc'] for e in ev]); idx = np.array([e['gi'] for e in ev]); cond = np.array([e['cond'] for e in ev])
    code = np.array([BLOCK_ORDER.index(c) if c in BLOCK_ORDER else len(BLOCK_ORDER) for c in cond])
    for c, (g, lab) in enumerate(shown):
        m = np.where(group_mask(ev, g) & (idx >= 0))[0]; order = m[np.lexsort((pre[m], code[m]))]; st = res[g]; n = len(order)
        seps = np.where(np.diff(code[order]) != 0)[0] + 1
        A = Wp[order]; dA = A - pre[order][:, None]; vlo, vhi = np.nanpercentile(A, [1, 99]); lim = nice(dA, 5)
        ax = heat(fig, outer[0, c], A, vlo, vhi, 'viridis', (RELP[0], RELP[-1]), '%s  (n = %d)\npupil diameter' % (lab, n), '% max',
                  strips=[(pre[order], 'viridis', vlo, vhi, 'size at start'), (rise[order], 'magma', 5, 30, 'rise 5-30 %')], seps=seps)
        for a_, b_ in zip(np.r_[0, seps], np.r_[seps, n]):
            if b_ - a_ >= max(3, n / 30):                                       # blocks with only a few rows are too thin to label
                ax.text(RELP[0] + 0.08, (a_ + b_) / 2, cond[order[a_]], fontsize=6, va='center', bbox=dict(fc='white', alpha=0.75, lw=0, pad=0.8))
        heat(fig, outer[1, c], dA, -lim, lim, 'PuOr_r', (RELP[0], RELP[-1]), 'pupil: change from size at start (same rows)', '% max', seps=seps)
        base = base_all[idx[order]]
        heat(fig, outer[2, c], W_all[idx[order]] - base[:, None], -0.5, 0.5, 'RdBu_r', (REL[0] - DT / 2, REL[-1] + DT / 2), 'axons: change from baseline (same rows)', 'dF/F',
             strips=[(base, 'Greys', 0, 1.0, 'axon base 0-1')], seps=seps)
        T = terc[m]; names = ['small (%.0f %%)', 'middle (%.0f %%)', 'large (%.0f %%)']
        names = [s % np.median(pre[m][T == k]) if (T == k).any() else s.split(' (')[0] for k, s in enumerate(names)]
        aligned_axon = W_all[idx[m]] - base_all[idx[m]][:, None]
        overlay(fig.add_subplot(outer[3, c]), RELP, Wp[m] - pre[m][:, None], T, TCOL, names, 'pupil change by size at start (% max)', (-3, 5))
        overlay(fig.add_subplot(outer[4, c]), REL, aligned_axon, T, TCOL, names, 'axons by size at start (dF/F)', (-3, 5), windows=True)
        if Fz is not None: overlay(fig.add_subplot(outer[5, c]), REL, Fz[0][idx[m]] - Fz[1][idx[m]][:, None], T, TCOL, names, 'face motion by size at start (z)', (-3, 5))
        RT = np.minimum((3 * (rankdata(rise[m]) - 0.5) / len(m)).astype(int), 2)                    # rise-size thirds among the events of this column
        rnames = [('%s (%.0f %%)' % (w, np.median(rise[m][RT == k]))) if (RT == k).any() else w for k, w in enumerate(('small', 'middle', 'large'))]
        overlay(fig.add_subplot(outer[6, c]), REL, aligned_axon, RT, RCOL, rnames, 'axons by RISE size (dF/F)', (-3, 5), windows=True)
        ax = fig.add_subplot(outer[7, c]); R = R_all[idx[m]]; rank = np.array([ev[i]['pre_rank'] for i in m])
        ax.scatter(rise[m], R, s=7, c=rank, cmap='Blues', vmin=-0.4, vmax=1, lw=0); ax.axhline(0, color='0.6', lw=0.5); ax.set_xscale('log')
        ax.set_xticks([4, 8, 16, 32]); ax.set_xticklabels(['4', '8', '16', '32']); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_xlabel('rise size (% max)'); ax.set_ylabel('axon response (dF/F)')
        ax.set_title('response %+.3f (chance %+.3f, p %.3f)\nrise size vs response rho %+.2f (p %.3f)\nlarge - small start %+.3f (p %.3f)' % (
            st['R'], st['R_null'], st['p'], st['rho'], st['rho_p'], st['large_minus_small'], st['large_minus_small_p']), fontsize=7.5, loc='left')
        pooled(fig.add_subplot(outer[8, c]), REL, aligned_axon, 'ALL %d dilations of this column: axons (dF/F), mean +- SEM\nresponse %+.3f, p %.3f vs shifted times' % (len(m), st['R'], st['p']), (-2.5, -1.5), (-1.0, 1.5))
        fig.axes[-1].set_xlabel('time from dilation start (s)')
    fig.suptitle('%s | rows grouped by block type (black lines), then sorted by diameter at start, smallest on top\n'
                 'pupil colour scales differ between columns (see each colour bar) | white = no video | very thin blocks are unlabelled\n'
                 'line plots: mean +- SEM of each third of the events\n'
                 'thirds by size at start are ranked within block type | bars under axon plots: brown = response window, grey = baseline%s' % (short(nm), note), fontsize=9.5, y=0.997, va='top')
    return fig


def page_stimuli(nm, tr, S, P, rng):
    on, key, span, bkey = pe.stimuli(S.X)
    bint = np.atleast_1d(np.asarray(S.X.get('blk_interrupted', []), float)).astype(bool); oblk = np.atleast_1d(np.asarray(S.X.get('on_blk', []), int))
    if on.size == 0: return None, {}
    keep = np.isfinite(on)
    if bint.size and oblk.size == on.size: keep &= ~bint[oblk - 1]
    kk = [k for k in ('flash', 'fff', 'bar', 'loom_expand', 'loom_recede', 'square') if (keep & (key == k)).sum() >= 5]
    if not kk: return None, {}
    relp = np.round(np.arange(-2, 6.001, 0.1), 2); rela = np.arange(-10, 31) * DT; out = {}
    nc = max(len(kk), 2)
    fig = plt.figure(figsize=(5.0 * nc + 0.6, 22.5))
    gs = fig.add_gridspec(6, nc, height_ratios=[2.7, 2.7, 2.7, 2.0, 2.0, 2.0], hspace=0.42, wspace=0.28, left=0.05, right=0.96, top=0.945, bottom=0.035)

    def align(times):
        A = np.stack([np.interp(o + rela, S.t, P, left=np.nan, right=np.nan) for o in times])
        A = A - np.nanmean(A[:, (rela >= -1) & (rela < 0)], 1, keepdims=True)
        return A, np.nanmean(A[:, (rela >= 0) & (rela < 2.5)], 1)
    for c, k in enumerate(kk):
        o = on[keep & (key == k)]
        V = pe.aligned(tr, o, relp); pre = np.nanmean(V[:, (relp >= -0.5) & (relp <= 0)], 1); dV = V - pre[:, None]
        chg = np.nanmean(dV[:, (relp >= 0.5) & (relp <= 1.5)], 1)
        A, R = align(o)
        ok = np.isfinite(pre) & np.isfinite(R) & (np.isfinite(dV).mean(1) > 0.7)
        if ok.sum() < 5: continue
        o, pre, V, dV, chg, A, R = o[ok], pre[ok], V[ok], dV[ok], chg[ok], A[ok], R[ok]
        order = np.argsort(pre); terc = np.minimum((3 * (rankdata(pre) - 0.5) / len(pre)).astype(int), 2)
        tmin, tmax = S.t[0], S.t[-1]
        nul = np.array([np.nanmean(align((o - tmin + rng.uniform(60, tmax - tmin - 60)) % (tmax - tmin) + tmin)[1]) for _ in range(N_SHIFT)])
        out[k] = dict(n=len(o), pupil_change=float(np.nanmean(chg)), R=float(np.nanmean(R)), p=pval(float(np.nanmean(R)), nul))
        vlo, vhi = np.nanpercentile(V, [1, 99]); lim = nice(dV, 3)
        heat(fig, gs[0, c], V[order], vlo, vhi, 'viridis', (-2, 6), '%s  (n = %d)\npupil diameter' % (k, len(o)), '% max', strips=[(pre[order], 'viridis', vlo, vhi, 'size at onset %.0f-%.0f %%' % (pre.min(), pre.max()))])
        heat(fig, gs[1, c], dV[order], -lim, lim, 'PuOr_r', (-2, 6), 'pupil: change from size at onset (same rows)', '% max')
        heat(fig, gs[2, c], A[order], -0.5, 0.5, 'RdBu_r', (rela[0], rela[-1]), 'axons: change from baseline (same rows)\nresponse %+.3f, p %.3f' % (out[k]['R'], out[k]['p']), 'dF/F')
        names = ['%s (%.0f %%)' % (w, np.median(pre[terc == q])) if (terc == q).any() else w for q, w in enumerate(('small', 'middle', 'large'))]
        overlay(fig.add_subplot(gs[3, c]), relp, dV, terc, TCOL, names, 'pupil change by size at onset (% max)', (-2, 6))
        overlay(fig.add_subplot(gs[4, c]), rela, A, terc, TCOL, names, 'axons by size at onset (dF/F)', (-2, 6))
        pooled(fig.add_subplot(gs[5, c]), rela, A, 'ALL %d trials: axons (dF/F), mean +- SEM\nresponse %+.3f, p %.3f vs shifted times' % (len(o), out[k]['R'], out[k]['p']), (-1.0, 0.0), (0.0, 2.5))
        fig.axes[-1].set_xlabel('time from stimulus onset (s)')
    fig.suptitle('%s | every stimulus trial (whether or not the pupil dilated), rows sorted by pupil diameter at onset (mean of -0.5..0 s), smallest on top | pupil colour scales differ between columns (see each colour bar)\n'
                 'line plots: mean +- SEM of each third of the trials | x = time from stimulus onset (s)' % short(nm), fontsize=9.5)
    return fig, out


def run(name):
    rng = np.random.default_rng(zlib.crc32(name.encode()))
    S = Sess(name, with_rejected=False, verbose=False); X = S.X; P = np.asarray(S.population('sig'), float)
    d = os.path.join(OUT, short(name)); os.makedirs(d, exist_ok=True)
    tr = pe.trace(X)
    loco = (S.t, np.expm1(S.beh['loco'])) if S.loco_ok and 'loco' in S.beh else None
    ev = pe.label(pe.detect(tr), X, tr, loco)
    sens = {'delta%g' % q: len(pe.detect(tr, delta=q)) for q in (3, 4, 5)}
    sens['delta5_extra_gauss0.2s'] = len(pe.detect(pe.trace(X, gauss_s=0.2)))
    note = '\nRB23: the whisking measure is not interpretable in this animal, so still / moving is unreliable' if short(name).startswith('RB23') else ''

    pre = np.array([e['pre'] for e in ev]); rise = np.array([e['rise'] for e in ev]); cond = np.array([e['cond'] for e in ev])
    rank = np.zeros(len(ev))
    for c in set(cond):
        m = cond == c; rank[m] = (rankdata(pre[m]) - 0.5) / m.sum()
    rrank = (rankdata(rise) - 0.5) / len(rise)
    W_all, base_all, R_all = windows(P); n = len(P)
    for e, a, b in zip(ev, rank, rrank):
        gi = int(round((e['t'] - S.t[0]) / DT))
        e['gi'] = gi if 0 <= gi < n and np.isfinite(R_all[gi]) else -1
        e['pre_rank'] = float(a); e['pre_terc'] = int(min(3 * a, 2)); e['rise_terc'] = int(min(3 * b, 2))
        e['axon_base'] = float(base_all[gi]) if e['gi'] >= 0 else np.nan; e['axon_resp'] = float(R_all[gi]) if e['gi'] >= 0 else np.nan
    idx = np.array([e['gi'] for e in ev]); terc = np.array([e['pre_terc'] for e in ev])
    res = {}
    for g in ALLG:
        m = group_mask(ev, g) & (idx >= 0)
        if m.sum() >= 10: res[g] = stats_group(idx[m], rise[m], terc[m], R_all, W_all, base_all, rng)
    Wp = pe.aligned(tr, [e['t'] for e in ev], RELP)
    Fz = None
    if 'face' in S.beh:
        f = S.beh['face']; f = (f - np.nanmean(f)) / np.nanstd(f); Fw, Fb, _ = windows(f); Fz = (Fw, Fb)

    # continuous: axons vs pupil diameter and its rate of change, outside screen-luminance stretches
    pg = xc.bin_rows(tr['t'], tr['s'], S.edges)[0].astype(float); dp = np.gradient(pg) / DT
    on, key, span, bkey = pe.stimuli(X); lum = np.zeros(n, bool)
    for k, L in (('flash', 11), ('fff', 32)):
        for o in on[key == k]: lum |= (S.t >= o) & (S.t <= o + L)
    for x_ in span[np.isfinite(span).all(1)].ravel() if len(span) else []: lum |= (S.t >= x_ - 0.5) & (S.t <= x_ + 11)
    lags = np.arange(-25, 26)
    xc_d = xcorr(P, np.where(lum, np.nan, dp), lags, rng)
    xc_p = xcorr(P, np.where(lum, np.nan, pg - xc.nsmooth(pg, 30 / DT)), lags, rng)

    fig = page_detection(name, tr, ev, S, note); fig.savefig(os.path.join(d, '1_detection.png'), dpi=110); plt.close(fig)
    fig = page_events(name, ev, res, Wp, W_all, base_all, R_all, Fz, note)
    if fig is not None: fig.savefig(os.path.join(d, '2_events_axons.png'), dpi=110); plt.close(fig)
    fig, stim = page_stimuli(name, tr, S, P, rng)
    if fig is not None: fig.savefig(os.path.join(d, '3_stimulus_trials.png'), dpi=110); plt.close(fig)

    t0 = float(X['tca'][0])
    rows = [dict(recording=short(name), start_s=round(e['t'] - t0, 3), peak_s=round(e['t_peak'] - t0, 3), duration_s=round(e['dur'], 3), start_diam_pct=round(e['pre'], 2), rise_pct=round(e['rise'], 2),
                 slow=int(e['slow']), frac_interpolated=round(e['interp'], 3), cls=e['cls'], stimulus=e['stim'], block=e['cond'], still='' if e['still'] is None else int(e['still']),
                 start_rank_in_block=round(e['pre_rank'], 3), start_tercile=e['pre_terc'], rise_tercile=e['rise_terc'], axon_baseline=round(e['axon_base'], 4), axon_response=round(e['axon_resp'], 4)) for e in ev]
    return dict(name=name, n=len(ev), res=res, rows=rows, sens=sens, stim=stim, xc_d=xc_d, xc_p=xc_p, lags=lags * DT,
                cls={c: sum(e['cls'] == c for e in ev) for c in pe.CLASSES}, still=sum(e['still'] is True for e in ev), moving=sum(e['still'] is False for e in ev),
                dur=np.array([e['dur'] for e in ev]), ref_px=tr['ref_px'], n_sig=int(S.sig.sum()))


def summary(R):
    R = sorted(R, key=lambda r: r['name']); names = [short(r['name']) for r in R]; x = np.arange(len(R))
    acol = np.array([{'RB22': '#7C3AED', 'RB23': '#B45309', 'RB24': '#1F5FBF'}[n[:4]] for n in names])
    fig = plt.figure(figsize=(16, 17)); gs = fig.add_gridspec(5, 3, height_ratios=[1.4, 1.4, 1, 1, 1.5], hspace=0.75, left=0.06, right=0.98, top=0.95, bottom=0.05)

    def panel(ax, groups, key, pkey, title, ylab, cols, labs):
        for j, g in enumerate(groups):
            v = np.array([r['res'].get(g, {}).get(key, np.nan) for r in R]); p = np.array([r['res'].get(g, {}).get(pkey, np.nan) for r in R])
            xx = x + (j - (len(groups) - 1) / 2) * 0.18; sig = p < 0.05
            ax.scatter(xx[sig], v[sig], s=26, color=cols[j], label=labs[j]); ax.scatter(xx[~sig], v[~sig], s=22, facecolor='white', edgecolor=cols[j])
        ax.axhline(0, color='k', lw=0.6); ax.set_xticks(x); ax.set_xticklabels(names, rotation=90, fontsize=6); ax.set_title(title, loc='left', fontsize=9, fontweight='bold'); ax.set_ylabel(ylab)
        for t_, c in zip(ax.get_xticklabels(), acol): t_.set_color(c)
        ax.legend(frameon=False, fontsize=7, ncol=len(groups), loc='upper right')
    panel(fig.add_subplot(gs[0, :]), ['spont', 'locked', 'screen'], 'R', 'p', 'Axon response around dilation start (filled = p < 0.05 vs shifted times)', 'dF/F', [CCOL['spontaneous'], CCOL['time-locked'], CCOL['screen luminance']], ['spontaneous', 'time-locked', 'screen luminance'])
    panel(fig.add_subplot(gs[1, :]), ['spont_still', 'spont_moving'], 'R', 'p', 'Spontaneous dilations: still vs moving (whisking state; unreliable in RB23)', 'dF/F', ['#111827', '#F59E0B'], ['still', 'moving'])
    panel(fig.add_subplot(gs[2, :]), ['spont'], 'rho', 'rho_p', 'Spontaneous: does a bigger dilation come with a bigger axon response? (rank correlation over events)', 'rho', [CCOL['spontaneous']], ['spontaneous'])
    panel(fig.add_subplot(gs[3, :]), ['spont'], 'large_minus_small', 'large_minus_small_p', 'Spontaneous: response after a large start diameter minus after a small one (terciles within block type)', 'dF/F', [CCOL['spontaneous']], ['spontaneous'])
    for j, (key, title) in enumerate((('xc_d', 'axons vs pupil RATE OF CHANGE'), ('xc_p', 'axons vs pupil diameter (30 s high-pass)'))):
        ax = fig.add_subplot(gs[4, j]); M = np.array([r[key][0] for r in R]); L = R[0]['lags']
        for r, c in zip(R, acol): ax.plot(L, r[key][0], color=c, lw=0.5, alpha=0.6)
        ax.plot(L, np.nanmean(M, 0), color='k', lw=2); ax.axvline(0, color='0.5', lw=0.6); ax.axhline(0, color='0.5', lw=0.6)
        ax.set_title(title, loc='left', fontsize=9, fontweight='bold'); ax.set_xlabel('lag (s), positive = pupil after axons'); ax.set_ylabel('r')
    ax = fig.add_subplot(gs[4, 2])
    for key, c, lab in (('xc_d', '#15803D', 'rate of change'), ('xc_p', '#C2185B', 'diameter')):
        pk = [r['lags'][np.nanargmax(r[key][0])] for r in R if np.nanmax(r[key][0]) > r[key][1]]
        ax.hist(pk, bins=np.arange(-5, 5.3, 0.4), alpha=0.6, color=c, label='%s: %d/%d beyond chance, median %+.1f s' % (lab, len(pk), len(R), np.median(pk) if pk else np.nan))
    ax.legend(frameon=False, fontsize=7); ax.set_xlabel('lag of the peak r (s)'); ax.set_ylabel('recordings'); ax.set_title('peak lag', loc='left', fontsize=9, fontweight='bold')
    fig.suptitle('Pupil dilations vs axon population mean, one value per recording (label colour = animal) | dilation = diameter rise >= 5 % of max, 0.2 s median filter', fontsize=10)
    fig.savefig(os.path.join(OUT, 'summary.png'), dpi=110); plt.close(fig)


if __name__ == '__main__':
    import concurrent.futures as cf, pickle
    names = sys.argv[1:] or rd.usable_sessions(); R = []
    if len(names) == 1:
        R = [run(names[0])]
    else:
        with cf.ProcessPoolExecutor(max_workers=int(os.environ.get('NW', 4))) as ex:
            fut = {ex.submit(run, n): n for n in names}
            for f in cf.as_completed(fut):
                try: R.append(f.result()); print('done', short(fut[f]), flush=True)
                except Exception as e: print('FAILED', short(fut[f]), type(e).__name__, e, flush=True); traceback.print_exc()
    for r in sorted(R, key=lambda r: r['name']):
        st = r['res'].get('spont', {})
        print('%-18s %4d dil | %s | still %d moving %d | spont resp %+.3f p %.3f rho %+.2f' % (short(r['name']), r['n'], ' '.join('%s %d' % (c.split()[0], v) for c, v in r['cls'].items()), r['still'], r['moving'],
              st.get('R', np.nan), st.get('p', np.nan), st.get('rho', np.nan)))
    if len(names) > 1:
        summary(R); pickle.dump(R, open(os.path.join(OUT, 'results.pkl'), 'wb'))
        with open(os.path.join(OUT, 'events.csv'), 'w', newline='') as f:
            rows = [row for r in sorted(R, key=lambda r: r['name']) for row in r['rows']]
            w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
        with open(os.path.join(OUT, 'recordings.csv'), 'w', newline='') as f:
            w = csv.writer(f)
            w.writerow(['recording', 'n_dilations', 'n_sig_rois', 'still', 'moving'] + list(pe.CLASSES) + ['%s_%s' % (g, k) for g in ALLG for k in ('n', 'R', 'p', 'rho', 'rho_p', 'large_minus_small', 'large_minus_small_p')])
            for r in sorted(R, key=lambda r: r['name']):
                w.writerow([short(r['name']), r['n'], r['n_sig'], r['still'], r['moving']] + [r['cls'][c] for c in pe.CLASSES] +
                           [r['res'].get(g, {}).get(k, '') for g in ALLG for k in ('n', 'R', 'p', 'rho', 'rho_p', 'large_minus_small', 'large_minus_small_p')])
        tot = {k: sum(r['sens'][k] for r in R) for k in R[0]['sens']}
        D = np.concatenate([r['dur'] for r in R])
        print('totals', {c: sum(r['cls'][c] for r in R) for c in pe.CLASSES}, 'all', sum(r['n'] for r in R), 'still', sum(r['still'] for r in R), 'moving', sum(r['moving'] for r in R))
        print('count by setting', tot)
        print('duration median %.2f s, > 10 s %.1f %%' % (np.median(D), 100 * (D > 10).mean()))
    print('PUPIL_TEST_DONE')
