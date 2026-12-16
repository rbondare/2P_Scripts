"""Figure (draft): what exactly is a 'miss' in the recordings with an axon drop?  Lick rasters of hits and misses, lick rate, and the types of miss in all eight recordings.

    miniforge3\\python.exe -B fig_miss_types.py       (needs plots/miss_trials/lick_data.mat from export_lick_data.m)

a-c  lick raster of RB24 11-04 15:40, 11-05 14:23, 11-05 15:20, aligned to the square onset: hits (sorted by first lick in the lick window), then the misses by type
     under it the lick rate of hits and misses
d    the types of miss in all eight level 2.5-3 recordings
e    the definition in every recording (square length, lick window, what the script does with a lick)

Miss = no lick in the session's lick window (task definition used in the axon analyses).  Types of miss:
  stopped    no lick 0-3 s after the onset, but licking in the 2 s before (the mouse was licking and stopped)
  quiet      no lick 0-3 s and none in the 2 s before
  mistimed   a lick between 0 and 3 s that falls outside the lick window (early or late)
"""
import os, sys, csv
import numpy as np
import scipy.io as sio
sys.path.insert(0, r'c:\Users\rbondarenko\projects\2P_Scripts\axon analysis\paper')
import paper_common as pc
from paper_common import plt, INK, INK2, BAND_C

ADIR = r'c:\Users\rbondarenko\projects\2P_Scripts\axon analysis\plots\miss_trials'
C_HIT, C_STOP, C_QUIET, C_MIS = INK, '#B5341B', '#DE8A74', '#F0C9BE'
PUMP = '#2a7fb8'
LD = sio.loadmat(os.path.join(ADIR, 'lick_data.mat'), squeeze_me=True, struct_as_record=False)['LD']
ORDER = ['AnimalRB24_261104_1540', 'AnimalRB24_261105_1423', 'AnimalRB24_261105_1520', 'AnimalRB24_261106_1317', 'AnimalRB24_261109_1506', 'AnimalRB24_261111_1452', 'AnimalRB24_261111_1626', 'AnimalRB23_261112_1746']
XL = (-4, 8)


def classify(key):
    S = getattr(LD, key); n = int(S.n); hit = np.asarray(S.hit).astype(bool)
    rel, lt = np.asarray(S.lick_rel, float), np.asarray(S.lick_trial).astype(int)
    per = [rel[lt == t + 1] for t in range(n)]
    cnt = lambda t, a, b: int(np.sum((per[t] >= a) & (per[t] <= b)))
    cls = np.empty(n, object)
    for t in range(n):
        if hit[t]: cls[t] = 'hit'
        elif cnt(t, 0, 3) > 0: cls[t] = 'mistimed'
        elif cnt(t, -2, 0) > 0: cls[t] = 'stopped'
        else: cls[t] = 'quiet'
    return S, per, cls


def raster(ax, S, per, cls):
    n = int(S.n); lw = np.asarray(S.lw, float); sq = float(np.median(np.asarray(S.st_end - S.on, float)))
    fl = np.asarray(S.first_lick, float); lvl = np.asarray(S.lvl, float); rew = np.asarray(S.rew_t, float)
    order = []
    hits = [t for t in range(n) if cls[t] == 'hit']; hits.sort(key=lambda t: fl[t] if np.isfinite(fl[t]) else 99)
    groups = [('hit', hits)] + [(g, [t for t in range(n) if cls[t] == g]) for g in ('stopped', 'quiet', 'mistimed')]
    ax.axvspan(0, sq, color='#f0f0f0', lw=0, zorder=0); ax.axvspan(lw[0], lw[1], color='#f6dcd6', lw=0, zorder=0, alpha=0.9)
    ax.axvline(0, color=INK2, lw=0.6, ls=(0, (3, 2)), zorder=1)
    y = 0; bounds = []
    colours = {'hit': C_HIT, 'stopped': C_STOP, 'quiet': C_QUIET, 'mistimed': C_MIS}
    for g, ts in groups:
        y0 = y
        for t in ts:
            r = per[t]; r = r[(r >= XL[0]) & (r <= XL[1])]
            ax.vlines(r, y + 0.1, y + 0.9, color=INK, lw=0.45, zorder=3)
            if np.isfinite(rew[t]) and XL[0] <= rew[t] <= XL[1]: ax.plot(rew[t], y + 0.5, marker='^', ms=2.3, color=PUMP, mew=0, zorder=4)
            if lvl[t] == 2: ax.plot(XL[1] - 0.15, y + 0.5, 'o', ms=1.8, mfc='none', mec=INK2, mew=0.5, zorder=4)
            y += 1
        ax.add_patch(plt.Rectangle((XL[0], y0), 0.22, y - y0, color=colours[g], lw=0, zorder=5))
        bounds.append((g, y0, y, len(ts))); y += 0.9
    ax.set_xlim(*XL); ax.set_ylim(y, -0.5); ax.set_yticks([]); ax.spines['left'].set_visible(False)
    return bounds, sq, lw


def psth(ax, S, per, cls, sq, lw):
    n = int(S.n); bins = np.arange(XL[0], XL[1] + 0.25, 0.25); c = 0.5 * (bins[1:] + bins[:-1])
    ax.axvspan(0, sq, color='#f0f0f0', lw=0, zorder=0); ax.axvspan(lw[0], lw[1], color='#f6dcd6', lw=0, zorder=0, alpha=0.9); ax.axvline(0, color=INK2, lw=0.6, ls=(0, (3, 2)))
    for g, col, lab in (('hit', C_HIT, 'hit'), ('miss', C_STOP, 'miss')):
        ts = [t for t in range(n) if (cls[t] == 'hit') == (g == 'hit')]
        r = np.concatenate([per[t] for t in ts]) if ts else np.array([])
        h, _ = np.histogram(r, bins); ax.plot(c, h / (len(ts) * 0.25), color=col, lw=1.2, drawstyle='steps-mid')
        ax.text(0.0 if g == 'hit' else 0.3, 1.04, '%s (n = %d)' % (lab, len(ts)), color=col, transform=ax.transAxes, fontsize=5.8, va='bottom')
    ax.set_xlim(*XL); ax.set_ylabel('licks / s', labelpad=1); ax.set_xlabel('s from square onset', labelpad=1)


def ttl(ax, text, sub=None):
    ax.set_title(text, loc='left', fontweight='bold', pad=11 if sub else 4)
    if sub: ax.annotate(sub, xy=(0, 1), xycoords='axes fraction', xytext=(0, 2.5), textcoords='offset points', fontsize=5.6, color=INK2, va='bottom')


def main():
    pc.style()
    fig = plt.figure(figsize=(7.2, 9.0))
    keys = ORDER[:3]
    gs_r = fig.add_gridspec(1, 3, left=0.06, right=0.985, top=0.90, bottom=0.625, wspace=0.12)
    gs_p = fig.add_gridspec(1, 3, left=0.06, right=0.985, top=0.57, bottom=0.485, wspace=0.12)
    titles = ['Most misses of 11-04 15:40 contain mistimed licks', 'In 11-05 14:23 the mouse stops licking at a miss', 'In 11-05 15:20 the mouse also stops licking, or was not licking']
    ROWS = []; legend_done = False
    for i, key in enumerate(keys):
        S, per, cls = classify(key)
        ax = fig.add_subplot(gs_r[i]); bounds, sq, lw = raster(ax, S, per, cls)
        ax.set_xticks([]); ax.spines['bottom'].set_visible(False)
        nmiss = int((cls != 'hit').sum())
        ttl(ax, ['11-04 15:40: 20 of 32 misses\ncontain mistimed licks', '11-05 14:23: 11 of 15 misses\nare a stop in licking', '11-05 15:20: 5 of 11 misses stop,\n4 were not licking'][i],
            '%d trials, %d miss; square %.0f s, lick window %g-%g s' % (S.n, nmiss, sq, lw[0], lw[1]))
        for g, y0, y1, k in bounds:
            if i == 0 or True:
                ax.text(XL[0] - 0.12, 0.5 * (y0 + y1), '%s %d' % (g, k), ha='right', va='center', fontsize=5.0, color=INK2) if i == 0 else None
        ap = fig.add_subplot(gs_p[i], sharex=None); psth(ap, S, per, cls, sq, lw)
        if i > 0: ap.set_ylabel('')
        pc.letter(fig, ax, 'abc'[i], dx=0.0 if i else 0.0, dy=0.62)
        for g in ('hit', 'stopped', 'quiet', 'mistimed'): ROWS.append((S.short, g, int((cls == g).sum())))
    # legend line under the rasters
    h = [plt.Rectangle((0, 0), 1, 1, color=c, lw=0) for c in (C_HIT, C_STOP, C_QUIET, C_MIS)]
    fig.legend(h + [plt.Line2D([], [], marker='^', ms=3, color=PUMP, lw=0), plt.Line2D([], [], marker='o', ms=2.5, mfc='none', mec=INK2, lw=0), plt.Rectangle((0, 0), 1, 1, color='#f6dcd6', lw=0)],
               ['hit', 'miss: stopped licking (lick in the 2 s before, none 0-3 s)', 'miss: quiet (no lick -2 to +3 s)', 'miss: mistimed licks (0-3 s, outside the window)', 'pump (script rule)', 'level-2 trial', 'lick window'],
               loc='center', bbox_to_anchor=(0.5, 0.425), ncol=4, fontsize=5.6, handlelength=1.0, columnspacing=1.2, frameon=False)

    # ------------------------------------------------------------------ d: composition of the misses
    axd = fig.add_axes([0.075, 0.075, 0.47, 0.235])
    labs, comp = [], []
    for key in ORDER:
        S, per, cls = classify(key); labs.append(str(S.short).replace('RB24 ', '').replace('RB23 ', 'RB23\n') if str(S.short).startswith('RB23') else str(S.short).replace('RB24 ', '').replace(' ', '\n', 1))
        comp.append([int((cls == g).sum()) for g in ('stopped', 'quiet', 'mistimed')])
    comp = np.array(comp); x = np.arange(len(ORDER)); bot = np.zeros(len(ORDER))
    axd.axvspan(-0.5, 2.5, color=BAND_C, lw=0, zorder=0)
    for j, (col, lab) in enumerate(((C_STOP, 'stopped licking'), (C_QUIET, 'quiet'), (C_MIS, 'mistimed licks'))):
        axd.bar(x, comp[:, j], 0.62, bottom=bot, color=col, lw=0, label=lab, zorder=2); bot += comp[:, j]
    for xi, tot in zip(x, bot): axd.text(xi, tot + 0.8, '%d' % tot, ha='center', va='bottom', fontsize=5.6, color=INK2)
    axd.set_xticks(x); axd.set_xticklabels(labs, fontsize=5.6); axd.set_ylabel('miss trials', labelpad=1); axd.set_xlim(-0.6, len(ORDER) - 0.4)
    axd.legend(loc='upper right', fontsize=5.6, handlelength=0.9, borderaxespad=0.0, labelspacing=0.25)
    ttl(axd, 'Before 11-06 most misses were a stop in licking or mistimed licks;\nlater most were a mouse that was not licking', 'shaded = the three recordings with an axon drop')
    pc.letter(fig, axd, 'd', dx=0.5, dy=0.62)

    # ------------------------------------------------------------------ e: definitions
    axe = fig.add_axes([0.60, 0.075, 0.385, 0.235]); axe.axis('off')
    lines = [('What the script calls a miss', True),
             ('hit = a lick inside the lick window (from the square onset); miss = none', False),
             ('11-04 15:40: square 2.0 s, window 1.1-2 s (last 0.9 s). Of the 32', False),
             ('  misses only 12 have no lick in 0-3 s; 20 licked (4.2 licks each),', False),
             ('  18 of them in the first 1.1 s. Pump delay 0; 29 misses level 3, 3 level 2.', False),
             ('11-05 14:23 / 15:20: square 3 s, window 0.1-3 s = the whole square.', False),
             ('  14 of 15 and 9 of 11 misses have no lick in 0-3 s (the others one lick', False),
             ('  in 0-0.1 s). 13 and 9 are level 3 (no pump), 2 each level 2. Delay 1.5 s.', False),
             ('Licking in the 2 s before the square is as high in misses as in hits', False),
             ('  (14:23: 2.3 vs 2.2 licks, 15:20: 1.5 vs 1.0, 11-04: 2.2 vs 2.2).', False),
             ('Whether a lick outside the window is paid is not confirmed in the rig', False),
             ('  code; the analysis script pays the first lick in the square, which gives', False),
             ('  19 of the 32 misses of 11-04 a pump (16 at the first lick, 3 level 2).', False)]
    y = 1.0
    for t, bold in lines:
        axe.text(0, y, t, fontsize=6.1 if bold else 5.1, fontweight='bold' if bold else 'normal', va='top', color=INK); y -= 0.078 if not bold else 0.1
    pc.letter(fig, axe, 'e', dx=0.5, dy=0.62)
    pc.save(fig, 'FigureMissTypes')
    with open(os.path.join(ADIR, 'FigureMissTypes_numbers.csv'), 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f); w.writerow(['recording', 'trial type', 'n trials']); w.writerows(ROWS)
        for key in ORDER:
            S, per, cls = classify(key)
            for g in ('hit', 'stopped', 'quiet', 'mistimed'): w.writerow([S.short, g, int((cls == g).sum())])
    return comp


if __name__ == '__main__':
    pc.OUT = ADIR
    print(main())
