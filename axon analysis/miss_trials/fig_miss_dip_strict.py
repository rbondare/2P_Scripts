"""Figure (draft, strict miss = no lick at all 0-3 s): after a miss the LC-axon population falls, the control blebs do not.

    miniforge3\\python.exe -B fig_miss_dip_strict.py      (needs paper_miss_data_strict.mat from export_paper_data.m, miss_bleb_strict.mat from miss_bleb_traces.m and miss_pupil.mat from miss_pupil.m)

a  hit and strict miss aligned to the square: axons, control blebs (same scale), whisking, licking; unbinned frames, mean +- SEM over three recordings
b  response 0-3 s of miss and hit in ALL eight level 2.5-3 recordings
c  is it an artefact?  per recording: axons, axons with the blebs regressed out, blebs; share of single ROIs / blebs that fall
d  miss windows and windows of the same recording with the same whisking and licking (matched controls)
e  miss minus matched controls for the ladder of matching sets, two outcome definitions
f  trial by trial: axon response against the whisking change
g  trial by trial: axon response against the pupil change, hit and miss dots with a fitted line each; the three recordings with the drop
h  the same for the five recordings without it
The first version with the task's own miss definition is fig_miss_dip.py / FigureMissDip.png (unchanged).
"""
import os, sys, csv
import numpy as np
import scipy.io as sio
sys.path.insert(0, r'c:\Users\rbondarenko\projects\2P_Scripts\axon analysis\paper')
import paper_common as pc
from paper_common import plt, INK, INK2, BAND_C

ADIR = r'c:\Users\rbondarenko\projects\2P_Scripts\axon analysis\plots\miss_trials'
MISS, MISS_LIGHT, HIT, CTRL, WHISKER = '#B5341B', '#DDA79D', INK, '#9a9a9a', '#8a8a8a'
BLEB = '#3C7A89'
d = sio.loadmat(os.path.join(ADIR, 'paper_miss_data_strict.mat'), squeeze_me=True)
e = sio.loadmat(os.path.join(ADIR, 'miss_bleb_strict.mat'), squeeze_me=True)
H0, EXTRA = 9.8, 4.65                      # height of panels a-f, and of the pupil panels under them (inches)
H = H0 + EXTRA
Y = lambda v: (v * H0 + EXTRA) / H          # a height given as a fraction of panels a-f -> fraction of the page
REC = ['11-04\n15:40', '11-05\n14:23', '11-05\n15:20']
q = lambda v: ('%+.3f' % v).replace('-', '\u2212')


def ms(M):
    m = np.nanmean(M, 1); se = np.nanstd(M, 1, ddof=1) / np.sqrt(M.shape[1]); return m, se


def ttl(ax, text, sub=None):
    """the panel's answer as its title (bold, may have 2 lines), the numbers underneath in small grey"""
    ax.set_title(text, loc='left', fontweight='bold', pad=11 if sub else 4)
    if sub: ax.annotate(sub, xy=(0, 1), xycoords='axes fraction', xytext=(0, 2.5), textcoords='offset points', fontsize=5.6, color=INK2, va='bottom')


def trace_axes(fig, spec, rows, xlim, ylabels):
    """stacked time courses sharing x; rows = axons, blebs (same scale and height as axons), whisking, licking; each curve = (t, M, colour, label)"""
    sub = spec.subgridspec(4, 1, height_ratios=[1.7, 1.7, 1, 1], hspace=0.14)
    axs = []
    for i, curves in enumerate(rows):
        a = fig.add_subplot(sub[i], sharex=axs[0] if axs else None); axs.append(a)
        a.axvspan(0, 3, color=BAND_C, lw=0, zorder=0)
        a.axvline(0, color=INK2, lw=0.6, ls=(0, (3, 2)), zorder=1); a.axhline(0, color=INK2, lw=0.4, zorder=1)
        for t, M, col, lab in curves:
            m, se = ms(M); a.fill_between(t, m - se, m + se, color=col, alpha=0.18, lw=0, zorder=2); a.plot(t, m, color=col, lw=0.7, label=lab, zorder=3)
        a.set_xlim(*xlim); a.set_xticks([-4, 0, 4, 8]); a.set_ylabel(ylabels[i], labelpad=1)
        if i < 3: a.tick_params(labelbottom=False, bottom=False); a.spines['bottom'].set_visible(False)
    lo = min(axs[0].get_ylim()[0], axs[1].get_ylim()[0]); hi = max(axs[0].get_ylim()[1], axs[1].get_ylim()[1])
    axs[0].set_ylim(lo, hi); axs[1].set_ylim(lo, hi)                       # blebs on the axons' scale
    axs[-1].set_xlabel('s from square onset', labelpad=1)
    return axs


def bar_chance(ax, x, val, lo, hi, colour, w=0.36):
    ax.bar(x, val, w, color=colour, lw=0, zorder=2)
    if np.isfinite(lo):
        ax.plot([x, x], [lo, hi], color=WHISKER, lw=0.9, zorder=4, solid_capstyle='butt')
        ax.plot([x - w / 4, x + w / 4], [lo, lo], color=WHISKER, lw=0.9, zorder=4); ax.plot([x - w / 4, x + w / 4], [hi, hi], color=WHISKER, lw=0.9, zorder=4)


def pupil_regression(ax, P, i, xlim, ylim):
    """one dot per trial: axon response against pupil change, one least-squares line for hits and one for misses (drawn over each group's own range)"""
    x, y = np.asarray(P['trial_ev'][i], float), np.asarray(P['trial_amp'][i], float)
    miss = np.asarray(P['trial_miss'][i]).astype(bool); ok = np.isfinite(x) & np.isfinite(y)
    ax.axhline(0, color=INK2, lw=0.4, zorder=1); ax.axvline(0, color=INK2, lw=0.4, zorder=1)
    for isel, dot, line, z in ((ok & ~miss, '#9d9d9d', HIT, 2), (ok & miss, '#cf5a45', MISS, 3)):
        ax.plot(x[isel], y[isel], 'o', ms=2.4, mew=0, color=dot, alpha=0.85, zorder=z)
        k, c = np.polyfit(x[isel], y[isel], 1); xx = np.array([x[isel].min(), x[isel].max()])
        ax.plot(xx, k * xx + c, color='white', lw=2.8, zorder=4, solid_capstyle='butt')
        ax.plot(xx, k * xx + c, color=line, lw=1.4, zorder=5, solid_capstyle='butt')
    ax.set_xlim(*xlim); ax.set_ylim(*ylim); ax.set_xticks([-1, 0, 1])
    ax.annotate('r = %.2f' % P['r_change'][i], xy=(0, 1), xycoords='axes fraction', xytext=(3, -3), textcoords='offset points', va='top', fontsize=8.5, fontweight='bold', color=INK)


def main(titles):
    pc.style()
    fig = plt.figure(figsize=(7.2, H))
    t, lt = e['tau'], e['ltau']; ws = (-4, 10)
    nm, nh = int(d['a_n_miss'].sum()), int(d['a_n_hit'].sum())
    NUM = []

    # ------------------------------------------------------------------ a
    ga = fig.add_gridspec(1, 1, left=0.085, right=0.475, top=Y(0.945), bottom=Y(0.55))[0]
    axa = trace_axes(fig, ga, [[(t, e['a_axon_hit'], HIT, 'hit (n = %d)' % nh), (t, e['a_axon_miss'], MISS, 'miss (n = %d)' % nm)],
                               [(t, e['a_bleb_hit'], HIT, ''), (t, e['a_bleb_miss'], MISS, '')],
                               [(t, e['a_whisk_hit'], HIT, ''), (t, e['a_whisk_miss'], MISS, '')],
                               [(lt, e['a_lick_hit'], HIT, ''), (lt, e['a_lick_miss'], MISS, '')]], ws, ['axons (dF/F)', 'control blebs (dF/F)', 'whisking (SD)', 'licking (SD)'])
    axa[0].legend(loc='lower right', fontsize=5.8, handlelength=1.0, borderaxespad=0.0)
    rm, rh, bm_ = d['a_resp_miss'].mean(), d['a_resp_hit'].mean(), e['f_bleb'].mean()
    ttl(axa[0], titles['a'], '3 recordings; miss 0-3 s: axons %s, blebs %s dF/F' % (q(rm), q(bm_)))
    pc.letter(fig, axa[0], 'a', dx=0.5, dy=0.22)
    NUM += [('a', 'trials, strict miss / hit', '%d / %d' % (nm, nh)), ('a', 'axon response 0-3 s, miss, per recording (1540, 1423, 1520)', ' / '.join(q(v) for v in d['a_resp_miss'])),
            ('a', 'axon response 0-3 s, hit, per recording', ' / '.join(q(v) for v in d['a_resp_hit'])), ('a', 'mean miss / hit', '%s / %s' % (q(rm), q(rh))),
            ('a', 'movement removed, miss / hit (mean)', '%s / %s' % (q(d['a_respmv_miss'].mean()), q(d['a_respmv_hit'].mean())))]

    # ------------------------------------------------------------------ b
    gb = fig.add_gridspec(1, 1, left=0.585, right=0.985, top=Y(0.945), bottom=Y(0.79))[0]
    axb = fig.add_subplot(gb)
    n = len(d['b_obs_miss']); xs = list(range(7)) + [7.6]
    axb.axvspan(-0.55, 2.55, color=BAND_C, lw=0, zorder=0)
    for i in range(n):
        bar_chance(axb, xs[i] - 0.2, d['b_obs_miss'][i], d['b_lo_miss'][i], d['b_hi_miss'][i], MISS)
        bar_chance(axb, xs[i] + 0.2, d['b_obs_hit'][i], d['b_lo_hit'][i], d['b_hi_hit'][i], HIT)
    axb.axhline(0, color=INK2, lw=0.6, zorder=3)
    labs = []
    for s in d['b_short']:
        s = str(s)
        labs.append(s.replace('RB23 ', 'RB23\n') if s.startswith('RB23') else s.replace('RB24 ', '').replace(' ', '\n', 1))
    axb.set_xticks(xs); axb.set_xticklabels(labs, fontsize=5.6); axb.set_xlim(-0.6, 8.1)
    axb.set_ylabel('response 0-3 s (dF/F)', labelpad=1)
    axb.plot([], [], 's', color=MISS, ms=4, label='miss'); axb.plot([], [], 's', color=HIT, ms=4, label='hit'); axb.plot([], [], '|', color=WHISKER, ms=7, mew=1.2, label='95 % of onsets shifted in time')
    axb.legend(loc='lower right', fontsize=5.6, handlelength=0.8, borderaxespad=0.0)
    ttl(axb, titles['b'], 'miss, shaded: p %.3f / %.3f / %.3f; seven RB24, then one RB23' % tuple(d['b_p_miss'][:3]))
    pc.letter(fig, axb, 'b', dx=0.5, dy=0.34)
    for i in range(n):
        NUM.append(('b', '%s miss / hit response, n, shifted-onset p (miss)' % str(d['b_short'][i]), '%s / %s, n %d / %d, p %.3f (hit p %.3f)' % (q(d['b_obs_miss'][i]), q(d['b_obs_hit'][i]), d['b_n_miss'][i], d['b_n_hit'][i], d['b_p_miss'][i], d['b_p_hit'][i])))

    # ------------------------------------------------------------------ c  (blebs)
    gc = fig.add_gridspec(1, 2, left=0.585, right=0.985, top=Y(0.70), bottom=Y(0.575), width_ratios=[1.75, 1], wspace=0.45)
    axc1, axc2 = fig.add_subplot(gc[0]), fig.add_subplot(gc[1])
    x = np.arange(3)
    for i in range(3):
        bar_chance(axc1, i - 0.27, e['f_axon'][i], e['f_axon_lo'][i], e['f_axon_hi'][i], MISS, w=0.26)
        axc1.bar(i, e['f_axon_res'][i], 0.26, color=MISS_LIGHT, lw=0, zorder=2)
        bar_chance(axc1, i + 0.27, e['f_bleb'][i], e['f_bleb_lo'][i], e['f_bleb_hi'][i], BLEB, w=0.26)
    axc1.axhline(0, color=INK2, lw=0.6, zorder=3); axc1.set_xticks(x); axc1.set_xticklabels(REC, fontsize=5.6)
    axc1.set_ylabel('miss response 0-3 s (dF/F)', labelpad=1)
    lo_ = axc1.get_ylim()[0]; axc1.set_ylim(lo_ * 1.75, axc1.get_ylim()[1] * 1.2)
    axc1.plot([], [], 's', color=MISS, ms=4, label='axons'); axc1.plot([], [], 's', color=MISS_LIGHT, ms=4, label='axons, blebs regressed out'); axc1.plot([], [], 's', color=BLEB, ms=4, label='blebs')
    axc1.legend(loc='lower left', fontsize=5.2, handlelength=0.8, borderaxespad=0.0, labelspacing=0.2)
    share = lambda v: 100.0 * np.mean(np.asarray(v, float) < 0)
    sa = [share(v) for v in e['f_units_axon']]; sb = [share(v) for v in e['f_units_bleb']]
    axc2.bar(x - 0.2, sa, 0.38, color=MISS, lw=0); axc2.bar(x + 0.2, sb, 0.38, color=BLEB, lw=0)
    axc2.axhline(50, color=INK2, lw=0.6, ls=(0, (3, 2))); axc2.set_ylim(0, 105); axc2.set_yticks([0, 50, 100]); axc2.set_xticks(x); axc2.set_xticklabels(REC, fontsize=5.6)
    axc2.set_ylabel('% of single ROIs / blebs\nthat fall on misses', labelpad=1, fontsize=5.8)
    ttl(axc1, titles['c'], 'grey line: 95 % of shifted onsets; 11-04 blebs not hand-checked')
    pc.letter(fig, axc1, 'c', dx=0.5, dy=0.22)
    for i, rec in enumerate(['1540', '1423', '1520']):
        NUM.append(('c', '%s: axons / axons with blebs regressed out / blebs, miss response (p)' % rec, '%s (%.3f) / %s (%.3f) / %s (%.3f)' % (q(e['f_axon'][i]), e['f_axon_p'][i], q(e['f_axon_res'][i]), e['f_axon_res_p'][i], q(e['f_bleb'][i]), e['f_bleb_p'][i])))
        NUM.append(('c', '%s: blebs (%s), single units below 0' % (rec, str(e['f_source'][i])), '%d of %d blebs, %d of %d axon ROIs; R2 of the bleb regression %.2f; median single-unit SD bleb %.3f, axon %.3f' % (
            np.sum(np.asarray(e['f_units_bleb'][i]) < 0), e['f_n_bleb'][i], np.sum(np.asarray(e['f_units_axon'][i]) < 0), e['f_n_axon'][i], e['f_r2'][i], e['f_sd_bleb'][i], e['f_sd_axon'][i])))

    # ------------------------------------------------------------------ d
    gd = fig.add_gridspec(1, 1, left=0.085, right=0.355, top=Y(0.45), bottom=Y(0.06))[0]
    axd = trace_axes(fig, gd, [[(t, e['c_axon_ctrl'], CTRL, 'same whisking\n+ licking'), (t, e['c_axon_event'], MISS, 'miss')],
                               [(t, e['c_bleb_ctrl'], CTRL, ''), (t, e['c_bleb_event'], MISS, '')],
                               [(t, e['c_whisk_ctrl'], CTRL, ''), (t, e['c_whisk_event'], MISS, '')],
                               [(lt, e['c_lick_ctrl'], CTRL, ''), (lt, e['c_lick_event'], MISS, '')]], ws, ['axons (dF/F)', 'control blebs (dF/F)', 'whisking (SD)', 'licking (SD)'])
    axd[0].legend(loc='lower right', fontsize=5.4, handlelength=1.0, borderaxespad=0.0, labelspacing=0.3)
    ye, yc = d['c_y_event'].mean(), d['c_y_ctrl'].mean()
    ttl(axd[0], titles['d'], '0-3 s level: miss %s, matched %s dF/F' % (q(ye), q(yc)))
    pc.letter(fig, axd[0], 'd', dx=0.5, dy=0.34)
    NUM += [('d', 'axon level 0-3 s, miss events / matched controls (mean of 3 recordings)', '%s / %s' % (q(ye), q(yc))), ('d', 'matched events per recording (1540, 1423, 1520)', ' / '.join('%d of %d' % (a, b) for a, b in zip(d['c_n_matched'], d['c_n_focal']))),
            ('d', 'blebs, miss minus matched controls, per recording', ' / '.join(q(v) for v in e['f_bleb_matched']))]

    # ------------------------------------------------------------------ e
    ge = fig.add_gridspec(1, 1, left=0.455, right=0.715, top=Y(0.45), bottom=Y(0.18))[0]
    axe = fig.add_subplot(ge)
    names = ['none', 'licking', 'whisking', 'whisking + licking', '+ pupil state', 'all behaviours']
    xt, xl = [], []
    for pre, x0 in (('level', 0.0), ('change', 7.0)):
        vals = [d['d_%s_naive_obs' % pre]] + list(d['d_%s_obs' % pre]); los = [d['d_%s_naive_lo' % pre]] + list(d['d_%s_lo' % pre]); his = [d['d_%s_naive_hi' % pre]] + list(d['d_%s_hi' % pre])
        ps = [d['d_%s_naive_p' % pre]] + list(d['d_%s_p' % pre])
        for i in range(6):
            xx = x0 + i; xt.append(xx); xl.append(names[i])
            if np.isfinite(vals[i]): bar_chance(axe, xx, vals[i], los[i], his[i], MISS_LIGHT if i == 0 else MISS, w=0.72)
            else: axe.text(xx, 0.003, 'n/a', ha='center', va='bottom', fontsize=5, color=INK2)
            NUM.append(('e', '%s outcome, matched on %s: miss minus controls, chance range, p' % (pre, names[i] if i else 'nothing (unmatched)'),
                        '%s [%s, %s], p %.3f' % (q(vals[i]), q(los[i]), q(his[i]), ps[i]) if np.isfinite(vals[i]) else 'not estimable'))
    axe.axhline(0, color=INK2, lw=0.6, zorder=3)
    axe.set_xticks(xt); axe.set_xticklabels(xl, fontsize=5.3, rotation=90, va='top'); axe.set_xlim(-0.7, 12.7)
    axe.set_ylabel('miss minus controls (dF/F)', labelpad=1)
    lo_, hi_ = axe.get_ylim(); axe.set_ylim(lo_, hi_ + 0.12 * (hi_ - lo_))
    for x0, lab in ((2.5, 'axon level 0-3 s'), (9.5, 'change from baseline')):
        axe.annotate(lab, xy=(x0, 1), xycoords=('data', 'axes fraction'), xytext=(0, -1), textcoords='offset points', ha='center', va='top', fontsize=5.6, color=INK2)
    lv, ch = d['d_level_obs'], d['d_change_obs']; nlv, nch = d['d_level_naive_obs'], d['d_change_naive_obs']
    ttl(axe, titles['e'], 'after whisking + licking: %s (level), %s (change)' % (q(lv[2]), q(ch[2])))
    pc.letter(fig, axe, 'e', dx=0.5, dy=0.34)
    NUM.append(('e', 'share of the unmatched drop removed by whisking + licking (level / change)', '%.0f %% / %.0f %%' % (100 * (1 - lv[2] / nlv), 100 * (1 - ch[2] / nch))))
    NUM.append(('e', 'share removed by whisking only (level / change)', '%.0f %% / %.0f %%' % (100 * (1 - lv[1] / nlv), 100 * (1 - ch[1] / nch))))
    NUM.append(('e', 'five recordings without a drop: unmatched / whisking + licking (level)', '%s / %s (chance [%s, %s], p %.3f)' % (q(d['d_other_naive']), q(d['d_other_obs'][2]), q(d['d_other_lo'][2]), q(d['d_other_hi'][2]), d['d_other_p'][2])))
    NUM.append(('e', 'hits matched on whisking + licking, per recording (1540, 1423, 1520)', ' / '.join(q(v) for v in d['d_hit_whisk_lick'])))

    # ------------------------------------------------------------------ f
    gf = fig.add_gridspec(2, 1, left=0.80, right=0.985, top=Y(0.45), bottom=Y(0.095), height_ratios=[1, 2.6], hspace=0.1)
    axf1, axf2 = fig.add_subplot(gf[0]), fig.add_subplot(gf[1])
    rows = [(np.asarray(d['e_whisk_%d' % k], float), np.asarray(d['e_amp_%d' % k], float), np.asarray(d['e_hit_%d' % k]).astype(bool)) for k in (1, 2, 3)]
    W = np.concatenate([r[0] for r in rows]); A = np.concatenate([r[1] for r in rows]); Hh = np.concatenate([r[2] for r in rows])
    ok = np.isfinite(W) & np.isfinite(A); W, A, Hh = W[ok], A[ok], Hh[ok]
    nb = 6; edges = np.quantile(W, np.linspace(0, 1, nb + 1)); edges[-1] += 1e-9
    b = np.clip(np.digitize(W, edges) - 1, 0, nb - 1)
    mA = np.array([A[b == i].mean() for i in range(nb)]); sA = np.array([A[b == i].std(ddof=1) / np.sqrt((b == i).sum()) for i in range(nb)])
    med = np.array([np.median(W[b == i]) for i in range(nb)])
    shh = np.array([(b[Hh] == i).mean() * 100 for i in range(nb)]); shm = np.array([(b[~Hh] == i).mean() * 100 for i in range(nb)])
    xb = np.arange(nb)
    axf1.bar(xb - 0.2, shh, 0.38, color=HIT, lw=0); axf1.bar(xb + 0.2, shm, 0.38, color=MISS, lw=0)
    axf1.set_ylabel('% of\ntrials', labelpad=1, fontsize=6); axf1.tick_params(labelbottom=False); axf1.set_xlim(-0.6, nb - 0.4); axf1.set_ylim(0, max(48, 1.15 * max(shh.max(), shm.max())))
    axf1.plot([], [], 's', color=HIT, ms=3.5, label='hit'); axf1.plot([], [], 's', color=MISS, ms=3.5, label='miss'); axf1.legend(loc='upper right', fontsize=5.4, handlelength=0.8, borderaxespad=0.0, labelspacing=0.2)
    axf2.axhline(0, color=INK2, lw=0.4)
    axf2.errorbar(xb, mA, sA, color=INK, lw=1.1, marker='o', ms=3.2, capsize=1.5, elinewidth=0.8, mew=0)
    axf2.set_xticks(xb); axf2.set_xticklabels(['%.1f' % (round(v, 1) + 0.0) for v in med]); axf2.set_xlim(-0.6, nb - 0.4)
    axf2.set_xlabel('whisking change 0-3 s (SD)', labelpad=1); axf2.set_ylabel('axon response (dF/F)', labelpad=1)
    rr = [np.corrcoef(w[np.isfinite(w) & np.isfinite(a)], a[np.isfinite(w) & np.isfinite(a)])[0, 1] for w, a, _ in rows]
    low1 = (b[~Hh] == 0).mean() * 100; low1h = (b[Hh] == 0).mean() * 100
    ttl(axf1, titles['f'], 'r = %.2f (mean of 3 recordings)' % np.mean(rr))
    pc.letter(fig, axf1, 'f', dx=0.5, dy=0.46)
    NUM += [('f', 'trials, hit / strict miss', '%d / %d' % (Hh.sum(), (~Hh).sum())), ('f', 'correlation whisking change vs axon response, per recording (1540, 1423, 1520)', ' / '.join('%.2f' % v for v in rr)),
            ('f', 'share of misses / hits in the lowest whisking bin', '%.0f %% / %.0f %%' % (low1, low1h)), ('f', 'axon response per bin (lowest to highest whisking)', ' / '.join(q(v) for v in mA))]
    # ------------------------------------------------------------------ g, h  (axon response against pupil change)
    P = sio.loadmat(os.path.join(ADIR, 'miss_pupil.mat'), squeeze_me=True)
    X = np.concatenate([np.asarray(v, float) for v in P['trial_ev']]); A_ = np.concatenate([np.asarray(v, float) for v in P['trial_amp']])
    xlim = (np.nanmin(X) - 0.1, np.nanmax(X) + 0.1); ylim = (np.nanmin(A_) - 0.05, np.nanmax(A_) + 0.2)
    names = ['11-04 15:40', '11-05 14:23', '11-05 15:20', '11-06 13:17', '11-09 15:06', '11-11 14:52', '11-11 16:26', 'RB23 11-12']
    for letter, which, top, bot, wsp in (('g', (0, 1, 2), 4.10, 2.62, 0.08), ('h', (3, 4, 5, 6, 7), 1.70, 0.42, 0.10)):
        grid = fig.add_gridspec(1, len(which), left=0.085, right=0.985, top=top / H, bottom=bot / H, wspace=wsp)
        for k, i in enumerate(which):
            axg = fig.add_subplot(grid[k])
            pupil_regression(axg, P, i, xlim, ylim)
            narrow = len(which) > 3
            same = q(P['rec_adj'][i]); raw = q(P['rec_raw'][i])
            sub = ('miss \u2212 hit %s\nsame pupil %s (p %.2f)' if narrow else 'miss \u2212 hit %s; at the same pupil change %s (p %.3f)') % (raw, same, P['rec_adj_p'][i])
            axg.annotate(sub, xy=(0, 1), xycoords='axes fraction', xytext=(0, 2.5), textcoords='offset points', fontsize=5.4 if narrow else 5.8, color=INK2, va='bottom')
            axg.annotate('%s   %d hit / %d miss' % (names[i], P['n_hit'][i], P['n_miss'][i]) if not narrow else names[i],
                         xy=(0, 1), xycoords='axes fraction', xytext=(0, 18 if narrow else 11), textcoords='offset points', fontsize=6.3, fontweight='bold', va='bottom')
            if k == 0:
                axg.set_ylabel('axon response 0-3 s (dF/F)', labelpad=1)
                first = axg
            else:
                axg.tick_params(labelleft=False)
            if k == len(which) // 2: axg.set_xlabel('pupil change 0-3 s (session SD)', labelpad=1)
            if letter == 'g' and k == 0:
                axg.plot([], [], 'o-', color=HIT, ms=2.6, mew=0, lw=1.4, markerfacecolor='#9d9d9d', label='hit trials, fit'); axg.plot([], [], 'o-', color=MISS, ms=2.6, mew=0, lw=1.4, markerfacecolor='#cf5a45', label='miss trials, fit')
                axg.legend(loc='lower right', fontsize=5.4, handlelength=1.4, borderaxespad=0.1)
            NUM.append((letter, '%s: pupil change vs axon response r; miss - hit as it is (p) / at the same pupil change (p)' % names[i],
                        'r %.2f; %s (%.3f) / %s (%.3f), n %d / %d' % (P['r_change'][i], raw, P['rec_raw_p'][i], same, P['rec_adj_p'][i], P['n_hit'][i], P['n_miss'][i])))
        y_title = (top + (0.40 if letter == 'g' else 0.47)) / H
        fig.text(first.get_position().x0, y_title, titles[letter], fontsize=7.5, fontweight='bold', va='bottom')
        fig.text(first.get_position().x0 - 0.5 / 7.2, y_title, letter, fontsize=10, fontweight='bold', va='bottom')
    pc.save(fig, 'FigureMissDip_strict')
    fmt = lambda a: ', '.join(q(v) for v in a)
    open(os.path.join(ADIR, 'FigureMissDip_strict_legend.md'), 'w', encoding='utf-8').write(f"""# Figure (draft). After a miss the LC-axon population falls; the control blebs do not

A **miss** here is a square trial with **no lick at all 0-3 s** after onset. A hit is the task's own (first lick inside the session's lick window).

**a**, Axon population (30 s high-passed dF/F, signal-like ROIs), control blebs (same processing, same scale), whisking and licking (session z-score), baseline -3 to -0.5 s subtracted; {nm} miss and {nh} hit trials of RB24 11-04 15:40, 11-05 14:23
and 11-05 15:20; mean +- SEM over the three recordings. Every imaging frame (30 Hz), no binning and no smoothing filter; licking in 0.1 s bins; the whisking index carries a 60 ms Gaussian from the video processing.
**b**, Response 0-3 s of miss and hit in all eight level 2.5-3 recordings; grey whisker = 95 % of the same onsets shifted in time. RB23 11-12 is a partial recording (ROIs classified on the valid 51 min).
**c**, Per recording: axons, axons after regressing out the first 5 principal components of the blebs (fitted away from all squares), and blebs; right: share of single axon ROIs and single blebs whose miss response is below zero.
Blebs of 11-05 14:23 and 15:20 are hand-picked; **those of 11-04 15:40 are automatic proposals that nobody has checked**.
**d**, Miss windows and windows of the same recording with the same whisking and licking (within 0.5 SD), never within -3 to +12 s of a square.
**e**, Miss minus matched controls for increasing matching sets, mean of three recordings; grey line = 95 % of the whole design shifted in time. Left: axon level 0-3 s; right: change from the -3 to -0.5 s baseline.
**f**, Hit and miss trials pooled, six bins of the whisking change 0-3 s.
**g, h**, One dot per trial: axon response 0-3 s against the change of the pupil area (session z-score) from the -3 to -0.5 s baseline to 0-3 s; a least-squares line for hits and one for misses, each over its own range;
r over all trials of the recording. 'Same pupil' = miss minus hit in a model with one common slope for the pupil change; p from hit / miss labels shuffled within sub-sessions.
LC activity is thought to drive the pupil, so the relation does not show that the pupil causes the axon drop. The '+ pupil state' matching set of e uses the pupil before the square only.

- Miss response per recording: {fmt(d['a_resp_miss'])} dF/F (p {', '.join('%.3f' % v for v in d['b_p_miss'][:3])}); hit {fmt(d['a_resp_hit'])}.
- Bleb response per recording: {fmt(e['f_bleb'])}; axons with blebs regressed out: {fmt(e['f_axon_res'])}.
- Matching, level outcome: unmatched {q(nlv)}, whisking {q(lv[1])} (p {d['d_level_p'][1]:.3f}), whisking + licking {q(lv[2])} (p {d['d_level_p'][2]:.3f}); change outcome: unmatched {q(nch)}, whisking {q(ch[1])} (p {d['d_change_p'][1]:.3f}), whisking + licking {q(ch[2])} (p {d['d_change_p'][2]:.3f}).
- Adding trunk motion (back, chest) to whisking + licking (not drawn): {q(-0.026)} (p 0.46), level outcome.

**Caveats.** (1) The three recordings of a and c-f were chosen because they show the drop; one mouse; the p values are optimistic. (2) Only {nm} misses; the matching steps move by several hundredths within a recording.
Whether whisking "fully explains" the drop depends on the outcome and the matching set. (3) The bleb mean can cancel opposite-signed blebs, hence the regression and the single-bleb shares. (4) Definitions and units differ from Figure 5 of the paper set.
""")
    with open(os.path.join(ADIR, 'FigureMissDip_strict_numbers.csv'), 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f); w.writerow(['panel', 'item', 'value']); w.writerows(NUM)
    return NUM


TITLES = {'a': 'After a miss the axons fall, the blebs do not',
          'b': 'A drop after misses in the three recordings of\n11-04 / 11-05, in none of the five later ones',
          'c': 'The dip is not in the blebs',
          'd': 'Windows with the same whisking\nand licking dip less',
          'e': 'How much is left after matching\ndepends on what is matched',
          'f': 'Misses are among the\nquietest trials, where\naxons are lowest',
          'g': 'Axons follow the pupil: at the same pupil change the 11-05 miss dip about halves, the 11-04 one stays',
          'h': 'Recordings without a drop: at the same pupil change, misses do not differ from hits'}

if __name__ == '__main__':
    pc.OUT = ADIR                                              # this draft goes to plots/miss_trials, not into the paper folder
    for r in main(TITLES): print(r)
