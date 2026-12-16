"""Figure (draft): after a miss the LC-axon population falls; how much of that is whisking and licking?

    miniforge3\\python.exe -B fig_miss_dip.py          (needs plots/miss_trials/paper_miss_data.mat from export_paper_data.m)

a  miss and hit aligned to the square (axon, whisking, licking), mean +- SEM over the three recordings with a drop (RB24 11-04 1540, 11-05 1423, 11-05 1520)
b  the population response 0-3 s of miss and hit in ALL eight level 2.5-3 recordings (grey whisker = 95 % of the same onsets shifted in time)
c  miss windows and windows of the same recording with the same whisking and licking (matched controls), same time axis
d  miss minus matched controls for the ladder of matching sets, pooled over the three recordings; two outcome definitions
e  trial by trial: the axon response against the whisking change in the same 3 s, hits and misses pooled

Style and conventions of the paper set (paper_common.py).  Units are dF/F of the 30 s high-passed population mean of signal-like ROIs (axon analysis V4), NOT the % of brightness
of Figure 5; a miss is the task's own (no lick in the session's lick window), Figure 5 uses no lick AND no reward.  See FigureMissDip_legend.md.
"""
import os, sys, csv
import numpy as np
import scipy.io as sio
sys.path.insert(0, r'c:\Users\rbondarenko\projects\2P_Scripts\axon analysis\paper')
import paper_common as pc
from paper_common import plt, INK, INK2, BAND_C

ADIR = r'c:\Users\rbondarenko\projects\2P_Scripts\axon analysis\plots\miss_trials'
MISS, MISS_LIGHT, HIT, CTRL, WHISKER = '#B5341B', '#DDA79D', INK, '#9a9a9a', '#8a8a8a'
d = sio.loadmat(os.path.join(ADIR, 'paper_miss_data.mat'), squeeze_me=True)
H = 7.3


def ms(M):
    m = np.nanmean(M, 1); se = np.nanstd(M, 1, ddof=1) / np.sqrt(M.shape[1]); return m, se


def ttl(ax, text, sub=None):
    """the panel's answer as its title (bold, may have 2 lines), the numbers underneath in small grey"""
    ax.set_title(text, loc='left', fontweight='bold', pad=11 if sub else 4)
    if sub: ax.annotate(sub, xy=(0, 1), xycoords='axes fraction', xytext=(0, 2.5), textcoords='offset points', fontsize=5.6, color=INK2, va='bottom')


def trace_axes(fig, spec, T, rows, xlim, ylabels):
    """stacked time courses sharing x; rows = [[(M, colour, label), ...] per row]; mean +- SEM over the recordings (columns of M)"""
    sub = spec.subgridspec(len(rows), 1, height_ratios=[2.3] + [1] * (len(rows) - 1), hspace=0.14)
    axs = []
    for i, curves in enumerate(rows):
        a = fig.add_subplot(sub[i], sharex=axs[0] if axs else None); axs.append(a)
        a.axvspan(0, 3, color=BAND_C, lw=0, zorder=0)
        a.axvline(0, color=INK2, lw=0.6, ls=(0, (3, 2)), zorder=1); a.axhline(0, color=INK2, lw=0.4, zorder=1)
        for M, col, lab in curves:
            m, se = ms(M); a.fill_between(T, m - se, m + se, color=col, alpha=0.18, lw=0, zorder=2); a.plot(T, m, color=col, lw=1.3, label=lab, zorder=3)
        a.set_xlim(*xlim); a.set_xticks([-4, 0, 4, 8]); a.set_ylabel(ylabels[i], labelpad=1)
        if i < len(rows) - 1: a.tick_params(labelbottom=False, bottom=False); a.spines['bottom'].set_visible(False)
    axs[-1].set_xlabel('s from square onset', labelpad=1)
    return axs


def bar_chance(ax, x, val, lo, hi, colour, w=0.36):
    ax.bar(x, val, w, color=colour, lw=0, zorder=2)
    if np.isfinite(lo):
        ax.plot([x, x], [lo, hi], color=WHISKER, lw=0.9, zorder=4, solid_capstyle='butt')
        ax.plot([x - w / 4, x + w / 4], [lo, lo], color=WHISKER, lw=0.9, zorder=4); ax.plot([x - w / 4, x + w / 4], [hi, hi], color=WHISKER, lw=0.9, zorder=4)


def main():
    pc.style()
    fig = plt.figure(figsize=(7.2, H))
    T = d['a_t']; ws = (-4, 10)
    nm, nh = int(d['a_n_miss'].sum()), int(d['a_n_hit'].sum())
    NUM = []

    # ------------------------------------------------------------------ a
    ga = fig.add_gridspec(1, 1, left=0.085, right=0.475, top=0.905, bottom=0.585)[0]
    axa = trace_axes(fig, ga, T, [[(d['a_axon_hit'], HIT, 'hit (n = %d)' % nh), (d['a_axon_miss'], MISS, 'miss (n = %d)' % nm)],
                                  [(d['a_whisk_hit'], HIT, ''), (d['a_whisk_miss'], MISS, '')],
                                  [(d['a_lick_hit'], HIT, ''), (d['a_lick_miss'], MISS, '')]], ws, ['axons (dF/F)', 'whisking (SD)', 'licking (SD)'])
    axa[0].legend(loc='lower right', fontsize=5.8, handlelength=1.0, borderaxespad=0.0)
    rm, rh = d['a_resp_miss'].mean(), d['a_resp_hit'].mean()
    ttl(axa[0], 'After a miss the axons fall, after a hit they do not', 'mean of 3 recordings; response 0-3 s: miss %+.3f, hit %+.3f dF/F' % (rm, rh))
    pc.letter(fig, axa[0], 'a', dx=0.5, dy=0.55)
    NUM += [('a', 'trials miss / hit', '%d / %d' % (nm, nh)), ('a', 'response 0-3 s, miss, per recording (1540, 1423, 1520)', ' / '.join('%+.3f' % v for v in d['a_resp_miss'])),
            ('a', 'response 0-3 s, hit, per recording', ' / '.join('%+.3f' % v for v in d['a_resp_hit'])), ('a', 'mean miss / hit', '%+.3f / %+.3f' % (rm, rh)),
            ('a', 'movement removed, miss / hit (mean)', '%+.3f / %+.3f' % (d['a_respmv_miss'].mean(), d['a_respmv_hit'].mean()))]

    # ------------------------------------------------------------------ b
    gb = fig.add_gridspec(1, 1, left=0.585, right=0.985, top=0.905, bottom=0.665)[0]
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
    ttl(axb, 'A drop after misses in the three recordings of\n11-04 / 11-05, in none of the five later ones', 'shaded: shifted-onset p %.3f / %.3f / %.3f; the first seven are RB24, the last RB23' % tuple(d['b_p_miss'][:3]))
    pc.letter(fig, axb, 'b', dx=0.5, dy=0.55)
    for i in range(n):
        NUM.append(('b', '%s miss / hit response, n, shifted-onset p (miss)' % str(d['b_short'][i]), '%+.3f / %+.3f, n %d / %d, p %.3f (hit p %.3f)' % (d['b_obs_miss'][i], d['b_obs_hit'][i], d['b_n_miss'][i], d['b_n_hit'][i], d['b_p_miss'][i], d['b_p_hit'][i])))

    # ------------------------------------------------------------------ c
    gc = fig.add_gridspec(1, 1, left=0.085, right=0.355, top=0.425, bottom=0.085)[0]
    tau = d['c_tau']
    axc = trace_axes(fig, gc, tau, [[(d['c_axon_ctrl'], CTRL, 'same whisking\n+ licking'), (d['c_axon_event'], MISS, 'miss')],
                                    [(d['c_whisk_ctrl'], CTRL, ''), (d['c_whisk_event'], MISS, '')],
                                    [(d['c_lick_ctrl'], CTRL, ''), (d['c_lick_event'], MISS, '')]], ws, ['axons (dF/F)', 'whisking (SD)', 'licking (SD)'])
    axc[0].legend(loc='lower right', fontsize=5.4, handlelength=1.0, borderaxespad=0.0, labelspacing=0.3)
    ye, yc = d['c_y_event'].mean(), d['c_y_ctrl'].mean()
    ttl(axc[0], 'Windows with the same whisking\nand licking dip less', '0-3 s level: miss %+.3f, matched %+.3f dF/F' % (ye, yc))
    pc.letter(fig, axc[0], 'c', dx=0.5, dy=0.62)
    NUM += [('c', 'axon level 0-3 s, miss events / matched controls (mean of 3 recordings)', '%+.3f / %+.3f' % (ye, yc)), ('c', 'events / matched events per recording (1540, 1423, 1520)', ' / '.join('%d of %d' % (a, b) for a, b in zip(d['c_n_matched'], d['c_n_focal'])))]

    # ------------------------------------------------------------------ d
    gd = fig.add_gridspec(1, 1, left=0.455, right=0.715, top=0.425, bottom=0.205)[0]
    axd = fig.add_subplot(gd)
    names = ['none', 'licking', 'whisking', 'whisking + licking', '+ pupil state', 'all behaviours']
    xt, xl = [], []
    for pre, x0 in (('level', 0.0), ('change', 7.0)):
        vals = [d['d_%s_naive_obs' % pre]] + list(d['d_%s_obs' % pre]); los = [d['d_%s_naive_lo' % pre]] + list(d['d_%s_lo' % pre]); his = [d['d_%s_naive_hi' % pre]] + list(d['d_%s_hi' % pre])
        ps = [d['d_%s_naive_p' % pre]] + list(d['d_%s_p' % pre])
        for i in range(6):
            x = x0 + i; xt.append(x); xl.append(names[i])
            if np.isfinite(vals[i]): bar_chance(axd, x, vals[i], los[i], his[i], MISS_LIGHT if i == 0 else MISS, w=0.72)
            else: axd.text(x, 0.003, 'n/a', ha='center', va='bottom', fontsize=5, color=INK2)
            NUM.append(('d', '%s outcome, matched on %s: miss minus controls, chance range, p' % (pre, names[i] if i else 'nothing (unmatched)'),
                        '%+.3f [%+.3f, %+.3f], p %.3f' % (vals[i], los[i], his[i], ps[i]) if np.isfinite(vals[i]) else 'not estimable'))
    axd.axhline(0, color=INK2, lw=0.6, zorder=3)
    axd.set_xticks(xt); axd.set_xticklabels(xl, fontsize=5.3, rotation=90, va='top'); axd.set_xlim(-0.7, 12.7)
    axd.set_ylabel('miss minus controls (dF/F)', labelpad=1)
    lo_, hi_ = axd.get_ylim(); axd.set_ylim(lo_, hi_ + 0.12 * (hi_ - lo_))
    for x0, lab in ((2.5, 'axon level 0-3 s'), (9.5, 'change from baseline')):
        axd.annotate(lab, xy=(x0, 1), xycoords=('data', 'axes fraction'), xytext=(0, -1), textcoords='offset points', ha='center', va='top', fontsize=5.6, color=INK2)
    lv, ch = d['d_level_obs'], d['d_change_obs']; nlv, nch = d['d_level_naive_obs'], d['d_change_naive_obs']
    ttl(axd, 'Whisking and licking account for a\nthird to a half of the drop', 'left over: %+.3f (level), %+.3f (change)' % (lv[2], ch[2]))
    pc.letter(fig, axd, 'd', dx=0.5, dy=0.62)
    NUM.append(('d', 'share of the unmatched drop removed by whisking + licking (level / change)', '%.0f %% / %.0f %%' % (100 * (1 - lv[2] / nlv), 100 * (1 - ch[2] / nch))))
    NUM.append(('d', 'share removed by whisking only (level / change)', '%.0f %% / %.0f %%' % (100 * (1 - lv[1] / nlv), 100 * (1 - ch[1] / nch))))
    NUM.append(('d', 'five recordings without a drop: unmatched / whisking + licking (level)', '%+.3f / %+.3f (chance [%+.3f, %+.3f], p %.3f)' % (d['d_other_naive'], d['d_other_obs'][2], d['d_other_lo'][2], d['d_other_hi'][2], d['d_other_p'][2])))
    NUM.append(('d', 'hits matched on whisking + licking, per recording (1540, 1423, 1520)', ' / '.join('%+.3f' % v for v in d['d_hit_whisk_lick'])))

    # ------------------------------------------------------------------ e
    ge = fig.add_gridspec(2, 1, left=0.80, right=0.985, top=0.425, bottom=0.12, height_ratios=[1, 2.6], hspace=0.1)
    axe1, axe2 = fig.add_subplot(ge[0]), fig.add_subplot(ge[1])
    rows = [(np.asarray(d['e_whisk_%d' % k], float), np.asarray(d['e_amp_%d' % k], float), np.asarray(d['e_hit_%d' % k]).astype(bool)) for k in (1, 2, 3)]
    W = np.concatenate([r[0] for r in rows]); A = np.concatenate([r[1] for r in rows]); Hh = np.concatenate([r[2] for r in rows])
    ok = np.isfinite(W) & np.isfinite(A); W, A, Hh = W[ok], A[ok], Hh[ok]
    nb = 6; edges = np.quantile(W, np.linspace(0, 1, nb + 1)); edges[-1] += 1e-9
    b = np.clip(np.digitize(W, edges) - 1, 0, nb - 1)
    mA = np.array([A[b == i].mean() for i in range(nb)]); sA = np.array([A[b == i].std(ddof=1) / np.sqrt((b == i).sum()) for i in range(nb)])
    med = np.array([np.median(W[b == i]) for i in range(nb)])
    shh = np.array([(b[Hh] == i).mean() * 100 for i in range(nb)]); shm = np.array([(b[~Hh] == i).mean() * 100 for i in range(nb)])
    x = np.arange(nb)
    axe1.bar(x - 0.2, shh, 0.38, color=HIT, lw=0); axe1.bar(x + 0.2, shm, 0.38, color=MISS, lw=0)
    axe1.set_ylabel('% of\ntrials', labelpad=1, fontsize=6); axe1.tick_params(labelbottom=False); axe1.set_xlim(-0.6, nb - 0.4); axe1.set_ylim(0, 48)
    axe1.plot([], [], 's', color=HIT, ms=3.5, label='hit'); axe1.plot([], [], 's', color=MISS, ms=3.5, label='miss'); axe1.legend(loc='upper right', fontsize=5.4, handlelength=0.8, ncol=1, borderaxespad=0.0, labelspacing=0.2)
    axe2.axhline(0, color=INK2, lw=0.4)
    axe2.errorbar(x, mA, sA, color=INK, lw=1.1, marker='o', ms=3.2, capsize=1.5, elinewidth=0.8, mew=0)
    axe2.set_xticks(x); axe2.set_xticklabels(['%.1f' % (round(v, 1) + 0.0) for v in med]); axe2.set_xlim(-0.6, nb - 0.4)
    axe2.set_xlabel('whisking change 0-3 s (SD)', labelpad=1); axe2.set_ylabel('axon response (dF/F)', labelpad=1)
    rr = [np.corrcoef(w[np.isfinite(w) & np.isfinite(a)], a[np.isfinite(w) & np.isfinite(a)])[0, 1] for w, a, _ in rows]
    low1 = (b[~Hh] == 0).mean() * 100; low1h = (b[Hh] == 0).mean() * 100
    ttl(axe1, 'Misses are the quietest\ntrials, where the axons\nare lowest', 'r = %.2f (mean of 3 recordings)' % np.mean(rr))
    pc.letter(fig, axe1, 'e', dx=0.5, dy=0.62)
    NUM += [('e', 'trials, hit / miss', '%d / %d' % (Hh.sum(), (~Hh).sum())), ('e', 'correlation whisking change vs axon response, per recording (1540, 1423, 1520)', ' / '.join('%.2f' % v for v in rr)),
            ('e', 'share of misses / hits in the lowest whisking bin', '%.0f %% / %.0f %%' % (low1, low1h)),
            ('e', 'axon response per bin (lowest to highest whisking)', ' / '.join('%+.3f' % v for v in mA))]
    pc.save(fig, 'FigureMissDip')
    q = lambda v: ('%+.3f' % v).replace('-', '\u2212')
    pm5 = d['d_other_p'][2]
    text = f"""# Figure (draft). After a miss the LC-axon population falls; whisking and licking account for a third to a half of the fall

**a**, Axon population (30 s high-passed dF/F, mean of the signal-like ROIs), whisking and licking (session z-score), baseline -3 to -0.5 s subtracted, aligned to the square onset for hit and miss trials of the
three recordings with a drop (RB24 11-04 15:40, 11-05 14:23, 11-05 15:20); mean +- SEM over the three recordings; {nh} hit and {nm} miss trials. Grey band = response window 0-3 s.
**b**, Population response 0-3 s of miss and hit trials in all eight aggregated level 2.5-3 recordings (seven RB24, one RB23); grey whisker = 95 % of the same onsets shifted within their blocks (1000 shifts).
A miss is the task's own definition: no lick in the session's lick window (0.1-3 s; 11-04 15:40 1.1-2 s; RB23 11-12 0.1-2 s).
**c**, Every miss window (0-3 s) paired with two control windows of the same recording with the same whisking and licking in 0-3 s (each within 0.5 SD, whisking shifted by its lag to the axon) that never touch
-3 to +12 s around any square. Levels (z-scored / 30 s high-passed), not baseline-subtracted; mean +- SEM over the three recordings.
**d**, Miss windows minus matched controls, mean of the three recordings, for increasing matching sets; thin grey line = 95 % of the whole design shifted in time (300 shifts per recording, averaged over the recordings).
Left: axon level in 0-3 s; right: change from the -3 to -0.5 s baseline, with the baseline behaviour matched too. "All behaviours" = face, whisking, jaw, licking, ball and pupil state: only 40 of 58 misses find partners
(level outcome); not estimable for the change outcome (1 of 15 matched in 11-05 14:23).
**e**, Trials of the three recordings pooled (hit and miss), six bins of equal size of the whisking change in 0-3 s (bin medians on the axis): mean +- SEM of the axon response; top = share of hit and of miss trials per bin.

- Miss response 0-3 s per recording (11-04 15:40, 11-05 14:23, 11-05 15:20): {', '.join(q(v) for v in d['a_resp_miss'])} dF/F (shifted-onset p {', '.join('%.3f' % v for v in d['b_p_miss'][:3])}); hit {', '.join(q(v) for v in d['a_resp_hit'])}.
- Unmatched drop {q(nlv)} (level) / {q(nch)} (change); left over after whisking + licking {q(lv[2])} (p {d['d_level_p'][2]:.3f}) / {q(ch[2])} (p {d['d_change_p'][2]:.3f}); after whisking only {q(lv[1])} (p {d['d_level_p'][1]:.3f}) / {q(ch[1])} (p {d['d_change_p'][1]:.3f}); licking alone removes nothing ({q(d['d_level_obs'][0])} / {q(d['d_change_obs'][0])}).
- Five recordings without a drop (11-06 to 11-12): unmatched {q(d['d_other_naive'])}, matched on whisking + licking {q(d['d_other_obs'][2])} (chance {q(d['d_other_lo'][2])} to {q(d['d_other_hi'][2])}, p {pm5:.3f}).
- Whisking change vs axon response across trials: r = {', '.join('%.2f' % v for v in rr)} per recording; {low1:.0f} % of misses and {low1h:.0f} % of hits fall in the lowest whisking bin.

**Caveats (read before use).** (1) The three recordings in a, c, d, e were chosen because they show the drop; b shows all eight, and the drop is absent from the five later ones, so the p values of c-e are optimistic.
(2) With 58 misses the matching cannot tell "a third to a half explained" from "fully explained": the left-over is {q(lv[2])} (p {d['d_level_p'][2]:.3f}) with the level outcome but {q(ch[2])} (p {d['d_change_p'][2]:.3f}) with the change outcome,
and the estimates move by +-0.05 between matching sets within a recording. Matching removes measured behaviour only; brain motion and unmeasured arousal stay. A per-trial linear regression on whisking, face, pupil and ball
leaves -0.021 (p 0.22), i.e. explains most of the drop; the ridge movement-removal leaves -0.054 (p 0.007). The three methods disagree in size. (3) One mouse (RB24) in a-e, plus RB23 11-12 in b.
(4) Units and definitions differ from Figure 5: dF/F of the V4 pipeline (30 s high-passed population mean) instead of % of brightness per fibre, and a miss here is "no lick in the lick window" (adaptive sessions include level-2
trials that got a free pump; 13 of the 15 misses of 11-05 14:23 are level 3), whereas Figure 5 uses "no lick and no reward" (3 events in 11-05 14:23 and in 15:20) and reports the square without a lick as +0.1 % [-1.7, +1.6]
beyond movement (6 recordings). The two analyses need to be reconciled before this figure goes into the paper.
"""
    open(os.path.join(ADIR, 'FigureMissDip_legend.md'), 'w', encoding='utf-8').write(text)
    with open(os.path.join(ADIR, 'FigureMissDip_numbers.csv'), 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f); w.writerow(['panel', 'item', 'value']); w.writerows(NUM)
    return NUM


if __name__ == '__main__':
    pc.OUT = ADIR                                              # this draft goes to plots/miss_trials, not into the paper folder
    for r in main(): print(r)
