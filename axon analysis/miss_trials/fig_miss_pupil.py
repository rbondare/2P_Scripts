"""Figure (draft): the pupil on hits and strict misses (no lick 0-3 s), and how much of the axon dip it accounts for.
    miniforge3\\python.exe -B fig_miss_pupil.py      (needs miss_pupil.mat from miss_pupil.m and paper_miss_data_strict.mat)
"""
import os, sys
import numpy as np
import scipy.io as sio
sys.path.insert(0, r'c:\Users\rbondarenko\projects\2P_Scripts\axon analysis\paper')
import paper_common as pc
from paper_common import plt, INK, INK2, BAND_C

ADIR = r'c:\Users\rbondarenko\projects\2P_Scripts\axon analysis\plots\miss_trials'
MISS, MISS_LIGHT, HIT, WHISKER, PUP = '#B5341B', '#DDA79D', INK, '#8a8a8a', '#6B4C9A'
d = sio.loadmat(os.path.join(ADIR, 'miss_pupil.mat'), squeeze_me=True)
a = sio.loadmat(os.path.join(ADIR, 'paper_miss_data_strict.mat'), squeeze_me=True)
H = 5.7


def ttl(ax, text, sub=None):
    ax.set_title(text, loc='left', fontweight='bold', pad=11 if sub else 4)
    if sub: ax.annotate(sub, xy=(0, 1), xycoords='axes fraction', xytext=(0, 2.5), textcoords='offset points', fontsize=5.6, color=INK2, va='bottom')


def whisker(ax, x, lo, hi, w):
    ax.plot([x, x], [lo, hi], color=WHISKER, lw=0.9, zorder=4, solid_capstyle='butt')
    for v in (lo, hi): ax.plot([x - w / 4, x + w / 4], [v, v], color=WHISKER, lw=0.9, zorder=4)


def main():
    pc.style()
    fig = plt.figure(figsize=(7.2, H))
    t = d['t']

    # a: pupil size, not baseline-subtracted
    ga = fig.add_gridspec(1, 3, left=0.085, right=0.985, top=0.845, bottom=0.60, wspace=0.1)
    names = ['11-04 15:40', '11-05 14:23', '11-05 15:20']
    axs = []
    for i in range(3):
        ax = fig.add_subplot(ga[i], sharey=axs[0] if axs else None); axs.append(ax)
        ax.axvspan(0, 3, color=BAND_C, lw=0, zorder=0); ax.axvline(0, color=INK2, lw=0.6, ls=(0, (3, 2))); ax.axhline(0, color=INK2, lw=0.4)
        for g, col, lab, n in ((1, HIT, 'hit', d['n_hit'][i]), (2, MISS, 'miss', d['n_miss'][i])):
            m, se = d['trace_level_%d' % g][:, i], d['sem_level_%d' % g][:, i]
            ax.fill_between(t, m - se, m + se, color=col, alpha=0.18, lw=0); ax.plot(t, m, color=col, lw=1.3, label='%s (n = %d)' % (lab, n))
        ax.set_xlim(-4, 10); ax.set_xticks([-4, 0, 4, 8]); ax.set_xlabel('s from square onset', labelpad=1)
        ax.legend(loc='upper right', fontsize=5.4, handlelength=1.0, borderaxespad=0.0)
        ax.annotate('before: miss %+.2f, hit %+.2f (p %.3f)\nchange in 0-3 s: miss %+.2f, hit %+.2f (p %.3f)' % (
            d['pre_miss'][i], d['pre_hit'][i], d['pre_p'][i], d['change_miss'][i], d['change_hit'][i], d['change_p'][i]),
            xy=(0, 1), xycoords='axes fraction', xytext=(0, 2), textcoords='offset points', fontsize=5.4, color=INK2, va='bottom')
        ax.annotate(names[i], xy=(0, 1), xycoords='axes fraction', xytext=(0, 17), textcoords='offset points', fontsize=6.5, fontweight='bold', va='bottom')
        if i: ax.tick_params(labelleft=False)
    axs[0].set_ylabel('pupil area (session SD)', labelpad=1)
    lo, hi = axs[0].get_ylim(); axs[0].set_ylim(lo, hi + 0.3 * (hi - lo))
    fig.text(axs[0].get_position().x0, 0.955, 'The pupil is smaller on misses: on 11-04 already before the square, on 11-05 it shrinks during it', fontsize=7.5, fontweight='bold', va='bottom')
    fig.text(0.015, 0.955, 'a', fontsize=10, fontweight='bold', va='bottom')

    # b: all eight recordings, axon response on misses and pupil miss - hit
    gb = fig.add_gridspec(2, 1, left=0.085, right=0.56, top=0.43, bottom=0.085, hspace=0.12)
    b1, b2 = fig.add_subplot(gb[0]), fig.add_subplot(gb[1])
    xs = list(range(7)) + [7.6]
    diff = d['during_miss'] - d['during_hit']
    for ax in (b1, b2): ax.axvspan(-0.55, 2.55, color=BAND_C, lw=0, zorder=0); ax.axhline(0, color=INK2, lw=0.6, zorder=3); ax.set_xlim(-0.6, 8.1)
    for i in range(8):
        b1.bar(xs[i], a['b_obs_miss'][i], 0.6, color=MISS, lw=0, zorder=2); whisker(b1, xs[i], a['b_lo_miss'][i], a['b_hi_miss'][i], 0.6)
        b2.bar(xs[i], diff[i], 0.6, color=PUP, lw=0, zorder=2)
        if d['during_p'][i] < 0.05: b2.annotate('*', (xs[i], diff[i]), xytext=(0, 1 if diff[i] > 0 else -8), textcoords='offset points', ha='center', fontsize=7, color=INK)
    b1.set_ylabel('axons, miss\n(dF/F)', labelpad=1); b1.tick_params(labelbottom=False, bottom=False); b1.spines['bottom'].set_visible(False)
    b2.set_ylabel('pupil, miss minus\nhit (SD)', labelpad=1); b2.set_ylim(-0.65, 0.65)
    b2.set_xticks(xs); b2.set_xticklabels(['11-04\n1540', '11-05\n1423', '11-05\n1520', '11-06\n1317', '11-09\n1506', '11-11\n1452', '11-11\n1626', 'RB23\n11-12'], fontsize=5.6)
    ttl(b1, 'Where the axons fall, the pupil is smaller on misses\nthan on hits; in the later recordings it is not', 'pupil 0-3 s; * p < 0.05 (hit / miss labels shuffled); 14:23 differs little')
    pc.letter(fig, b1, 'b', dx=0.5, dy=0.34)

    # c: what is left of the axon miss - hit difference
    gc = fig.add_gridspec(1, 1, left=0.70, right=0.985, top=0.43, bottom=0.19)[0]
    c = fig.add_subplot(gc)
    labs = ['nothing', 'pupil before', 'pupil change', 'pupil before\n+ change', 'whisking change', 'whisking\n+ pupil']
    for i in range(6):
        c.bar(i, d['adj_val'][i], 0.7, color=MISS_LIGHT if i == 0 else MISS, lw=0, zorder=2); whisker(c, i, d['adj_lo'][i], d['adj_hi'][i], 0.7)
    c.axhline(0, color=INK2, lw=0.6, zorder=3); c.set_xticks(range(6)); c.set_xticklabels(labs, rotation=90, fontsize=5.4)
    c.set_ylabel('axons, miss minus hit (dF/F)', labelpad=1)
    share = 1 - d['adj_val'][2] / d['adj_val'][0]
    ttl(c, 'The pupil accounts for part of\nthe dip, whisking for more', 'after adjusting for; 3 recordings, grey = shuffled')
    pc.letter(fig, c, 'c', dx=0.5, dy=0.34)
    pc.save(fig, 'FigureMissPupil')
    print('pupil change removes %.0f %%, whisking %.0f %%, both %.0f %%' % (100 * share, 100 * (1 - d['adj_val'][4] / d['adj_val'][0]), 100 * (1 - d['adj_val'][5] / d['adj_val'][0])))


if __name__ == '__main__':
    pc.OUT = ADIR
    main()
