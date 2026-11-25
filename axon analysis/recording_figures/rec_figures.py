"""PER-RECORDING FIGURE SET with single events / single trials as heatmaps and every ROI outline (axon analysis/recording_figures).
usage: python rec_figures.py [session ...]      (default: every usable recording; needs rec_data.py caches)
Output: plots/recording_figures/<animal>_<date>_<time>/<n>_<page>.png + the same pages in <session>.pdf; plots/recording_figures/INDEX.md; all_recordings.pdf (contact copy, 1500 px wide pages)

Pages per recording (same recipes and colours as the summary figures; nothing is pooled across recordings):
  1 overview       raster + behaviour + ROI x ROI correlation + axon-behaviour cross-correlation (grey = time-shifted behaviour) + per-ROI sign (Fig 1 / 2 / 9)
  2 outlines       FOV with EVERY suite2p ROI outline (accepted by class, rejected grey), accepted ROIs numbered, per-ROI coupling map, ROI table, PCA / distance, tuning (Fig 4 / 3)
  3 events         bouts of face motion / whisking, pupil dilations, locomotion onsets, saccade-like eye movements: SINGLE EVENTS as heatmaps, average + shift null, behaviour, ROI x time, response per event (Fig 3)
  4 stimuli        every stimulus type: SINGLE TRIALS as heatmaps (axon mean, face motion), ROI x time, mean raw / movement removed, behaviour, ROI x trial response (Fig 5 / 10)
  5 lick task      (lick-task recordings) spontaneous lick / grey-break lick / hit / miss: SINGLE EVENTS as heatmaps, average, behaviour, lick rate, movement-matched difference (Fig 6 / 11)
Colour scales are common to all recordings (dF/F +-0.5 for single events / trials), so pale = small, not 'rescaled'.
"""
import sys, os, pickle, glob, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import xs_common_path  # noqa
import rb24_common as _rc
from fig_common import *
from rb24_common import *
import flags as fl
import fig_recording as fr
import rec_data as rd
from matplotlib.colors import TwoSlopeNorm, Normalize
from matplotlib.patches import Rectangle
from matplotlib.backends.backend_pdf import PdfPages

OUTDIR = rd.OUT_
C_PUR = '#7E57C2'; C_TEAL = '#0F766E'
CMAP_AX = 'RdBu_r'; CMAP_BEH = 'PuOr_r'
NORM_AX = TwoSlopeNorm(vmin=-0.5, vcenter=0, vmax=0.5)
NORM_EV = TwoSlopeNorm(vmin=-1.0, vcenter=0, vmax=1.0)          # behavioural events are larger than stimulus responses
NORM_ROI = TwoSlopeNorm(vmin=-0.4, vcenter=0, vmax=0.4)
NORM_ROI_EV = TwoSlopeNorm(vmin=-0.6, vcenter=0, vmax=0.6)
NORM_BEH = TwoSlopeNorm(vmin=-2.5, vcenter=0, vmax=2.5)
EV_TITLE = {'face_bout': 'face-motion\nbout onset', 'whisk_bout': 'whisking\nbout onset', 'pupil_dilation': 'pupil dilation\nonset', 'loco_onset': 'locomotion\nonset (ball)', 'saccade': 'saccade-like\neye movement'}
EV_TRIG = {'face_bout': 'face', 'whisk_bout': 'whisk', 'pupil_dilation': 'pupil', 'loco_onset': 'loco', 'saccade': 'pupil'}
BEH_COL = {'face': C_BEH['face'], 'whisk': C_BEH['whisk'], 'pupil': C_BEH['pupil'], 'loco': C_BEH['ball'], 'jaw': fr.C_JAW}
BEH_NAME = {'face': 'face motion', 'whisk': 'whisking', 'pupil': 'pupil', 'loco': 'ball', 'jaw': 'jaw'}
STIM_ORDER = ['flash', 'fff', 'bar', 'loom_expand', 'loom_recede', 'square']
STIM_TITLE = {'flash': 'flash', 'fff': 'full-field\nflash', 'bar': 'moving bar', 'loom_expand': 'expanding\nloom', 'loom_recede': 'receding\nloom', 'square': 'square onset'}
STIM_AW = {k: sr_ for k, sr_ in __import__('stim_response').AWIN.items()}
CLS_COL = {True: C_SIG, False: C_NOISE}


def sem(X): return np.nanstd(X, 0) / np.sqrt(np.maximum(np.isfinite(X).sum(0), 1))
def f32(a): return np.asarray(a, np.float32)


# ------------------------------------------------------------------ shared drawing helpers
def heat(ax, M, rel, norm, cmap=CMAP_AX, blk=None):
    n = M.shape[0]
    im = ax.imshow(M, aspect='auto', cmap=cmap, norm=norm, extent=(rel[0], rel[-1], n + 0.5, 0.5), interpolation='nearest', rasterized=True)
    if blk is not None:
        for b in np.where(np.diff(blk) != 0)[0]: ax.axhline(b + 1.5, color='white', lw=0.7)
    ax.axvline(0, color=INK, lw=0.5, ls='--'); ax.spines['left'].set_visible(False); ax.set_yticks([1, n] if n > 1 else [1]); ax.tick_params(axis='y', length=1.5, labelsize=4.8, pad=1)
    return im


def class_strip(ax, is_sig):
    """thin class strip left of a ROI heatmap (blue signal-like, amber other)"""
    s = ax.inset_axes([-0.045, 0, 0.032, 1.0]); img = np.array([[to_rgb(C_SIG if v else C_NOISE)] for v in is_sig]); s.imshow(img, aspect='auto', interpolation='nearest'); s.axis('off')


def to_rgb(c):
    import matplotlib.colors as mc; return mc.to_rgb(c)


def cbar(fig, ax, im, label, ticks, where=(1.0, 0.0, 0.05, 0.9)):
    cax = ax.inset_axes(list(where)); cb = fig.colorbar(im, cax=cax, ticks=ticks); cb.ax.tick_params(labelsize=4.4, length=1.0, pad=1); cb.set_label(label, fontsize=4.6, labelpad=1)
    return cb


def empty(ax, msg):
    ax.axis('off'); ax.text(0.5, 0.5, msg, transform=ax.transAxes, ha='center', va='center', fontsize=6, color=MUTED)


def page_title(ax, txt): ax.text(0.86, 1.0, txt, transform=ax.transAxes, fontsize=8.5, fontweight='bold', va='top', ha='right', color=INK)


def make_extra(Rc, L, sel):
    extra = []
    if Rc['meta']['group'].startswith('lick') and L is not None:
        pm = L['pump_miss']
        extra.append(('lick categories: %d trials (%d hit, %d miss), misses with a pump %.0f%%, rig lick-count check %.0f%%%s' % (L['n_trials'], L['n_hit'], L['n_trials'] - L['n_hit'], 100 * pm if np.isfinite(pm) else np.nan, 100 * L['seg_check']['count_within1'],
                                                                                                                                   ('  |  selection: ' + sel['verdict_text']) if sel else ''), fr.sel_col(sel)))
    elif Rc['meta']['group'].startswith('lick'): extra.append(('lick categories not available: %s' % fr.LICK_NA.get(Rc['name'], 'no lick-class analysis'), fr.C_ALERT))
    return extra


def hdr_mm(F, extra):
    nfl = min(len(F), fr.N_FLAG_SHOWN) + (1 if len(F) > fr.N_FLAG_SHOWN else 0) + len(extra); return 17 + 3.1 * nfl


def frame(Rc, F, extra, ttl, body_mm, foot_mm=36, top_mm=2.5, pad_mm=9):
    """figure with the header on top, a body of `body_mm` below it and `foot_mm` for x labels, colour bars and the legend text underneath; returns fig, body gridspec cell, total height (mm)"""
    hdr = hdr_mm(F, extra) + pad_mm; H = top_mm + hdr + body_mm + foot_mm
    fig = plt.figure(figsize=(W2, H * MM)); fig.set_facecolor('white')
    gs = fig.add_gridspec(2, 1, height_ratios=[hdr, body_mm], hspace=0.0, left=0.085, right=0.955, top=1 - top_mm / H, bottom=foot_mm / H)
    ax = fig.add_subplot(gs[0]); fr.header(ax, Rc, F, extra); page_title(ax, ttl)
    return fig, gs[1], H


def footer(fig, txt, H=None, wrap=178):
    import textwrap
    lines = []
    NL = chr(10)
    for para in txt.split(NL): lines += textwrap.wrap(para, wrap) or ['']
    fig.text(0.085, 1.5 / (H if H else fig.get_figheight() / MM), NL.join(lines), fontsize=4.6, color=MUTED, va='bottom', linespacing=1.35)


def cbars(fig, H, items, y_mm=18.0):
    """items: (mappable, label, ticks) laid out left to right at y_mm from the bottom"""
    x = 0.087
    for im, lab, tks in items:
        cax = fig.add_axes([x, y_mm / H, 0.09, 1.4 / H]); cb = fig.colorbar(im, cax=cax, orientation='horizontal', ticks=tks); cb.ax.tick_params(labelsize=4.4, length=1.0, pad=1)
        fig.text(x + 0.097, (y_mm + 0.7) / H, lab, fontsize=4.6, color=MUTED, va='center'); x += 0.097 + 0.0075 * len(lab) * 0.6 + 0.04


# ------------------------------------------------------------------ page 1: overview (existing panels)
def page1(Rc, F, vmax, extra, ttl):
    task = Rc['meta']['group'].startswith('lick')
    fig, cell, H = frame(Rc, F, extra, ttl, body_mm=96 + 9 + 55 + 8, foot_mm=14)
    g = cell.subgridspec(3, 1, height_ratios=[96 if task else 103, 9, 55], hspace=0.04)
    fr.traces(fig, g[0], Rc, vmax); fr.corr_panels(fig, g[2], Rc, control='shift')
    footer(fig, 'dF/F = BestDFF recipe (Fc = F - 0.5 Fneu, running 10th-percentile baseline +-60 s); signal-like = V3 criterion; correlations on a 0.2 s grid; whisking = continuous index (codec-calibrated).  c: grey = the same axon mean against the behaviour shifted by >= 120 s (1000 shifts); d: grey = rejected ROIs.\n'
                'Behaviour colours: face black, jaw purple, whisking green, pupil magenta, ball brown, licks gold.  Video gaps (10-16 s at block ends) are blank in the behaviour rows.', H)
    return fig


# ------------------------------------------------------------------ page 2: FOV, outlines, per-ROI coupling, heterogeneity
def img_norm(a, lo=1.0, hi=99.7):
    a = np.asarray(a, float); v = a[np.isfinite(a)]
    if v.size == 0: return a, 0, 1
    return a, np.percentile(v, lo), np.percentile(v, hi)


def draw_img(ax, img, O, gamma=0.7, dim=1.0):
    a, lo, hi = img_norm(img); a = np.clip((a - lo) / max(hi - lo, 1e-9), 0, 1) ** gamma * dim
    py, px = O['px']; asp = (py / px) if np.isfinite(py) and np.isfinite(px) and px > 0 else 1.0
    ax.imshow(a, cmap='gray', vmin=0, vmax=1, interpolation='nearest', aspect=asp); ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values(): sp.set_visible(False)
    return a


def scale_bar(ax, O, um=20):
    px = O['px'][1]
    if not np.isfinite(px) or px <= 0: return
    L = um / px; h, w = O['shape']; x0 = w - L - 0.03 * w; y0 = h - 0.05 * h
    ax.plot([x0, x0 + L], [y0, y0], color='white', lw=1.6, solid_capstyle='butt'); ax.text(x0 + L / 2, y0 - 0.012 * h, '%d um' % um, color='white', fontsize=4.8, ha='center', va='bottom')


def lines(ax, conts, color, lw, alpha=1.0, z=3):
    for cs in conts:
        for c in cs: ax.plot(c[:, 0], c[:, 1], color=color, lw=lw, alpha=alpha, zorder=z, solid_joinstyle='round')


def inner(ax, letter): ax.text(0.015, 0.985, letter, transform=ax.transAxes, color='white', fontsize=9, fontweight='bold', va='top', ha='left', zorder=9)


def roi_label_xy(cs):
    c = max(cs, key=len); return c[:, 0].mean(), c[:, 1].min()


def page2(Rc, D, F, extra, ttl):
    O = D['outlines']; h, w = O['shape']; asp = w / h; wide = asp >= 1.4; sig, noise, neu = D['sig'], D['noise'], D['neuropil']; n = len(sig)
    avail_w = 183 * 0.87
    if wide: a_h = avail_w / asp; b_h = (avail_w / 2) / asp; fov_h = a_h + b_h + 16
    else: fov_h = (avail_w - 2 * 7) / 3 / asp + 8
    bot_h = 74
    fig, cell, H = frame(Rc, F, extra, ttl, body_mm=fov_h + 16 + bot_h, foot_mm=22, pad_mm=4)
    gs = cell.subgridspec(2, 1, height_ratios=[fov_h + 10, bot_h + 6], hspace=0.0)
    acc = O['acc']; rej = O['rej']; row_cls = np.where(sig, 0, np.where(neu, 2, 1)); cols = {0: C_SIG, 1: C_NOISE, 2: C_PUR}
    r_face = D['roi']['r'].get('face'); beh_c = 'face'
    if r_face is None or not np.isfinite(r_face).any(): r_face = D['roi']['r'].get('whisk'); beh_c = 'whisk'
    if wide:
        g = gs[0].subgridspec(2, 2, height_ratios=[a_h + 8, b_h + 8], hspace=0.0, wspace=0.03)
        axA = fig.add_subplot(g[0, :]); axB = fig.add_subplot(g[1, 0]); axC = fig.add_subplot(g[1, 1])
        for a_ in (axA, axB, axC): a_.set_anchor('N')
    else:
        g = gs[0].subgridspec(1, 3, wspace=0.05); axA, axB, axC = [fig.add_subplot(g[0, j]) for j in range(3)]
        for a_ in (axA, axB, axC): a_.set_anchor('N')
    tf = dict(fontsize=6.0, loc='left', pad=2, fontweight='bold')
    draw_img(axA, O['mean'], O); lines(axA, rej, '#C4CAD4', 0.3, 0.75, 2)
    for c_ in (2, 1, 0): lines(axA, [acc[i] for i in range(n) if acc[i] is not None and row_cls[i] == c_], cols[c_], 0.8, 1.0, 4)
    scale_bar(axA, O); inner(axA, 'a'); axA.set_title('every ROI outline on the mean image', **tf)
    from matplotlib.lines import Line2D
    n_noise = int((row_cls == 1).sum())
    hd = [Line2D([], [], color=C_SIG, lw=1.2, label='accepted, signal-like (%d)' % sig.sum()), Line2D([], [], color=C_NOISE, lw=1.2, label='accepted, noise-like (%d)' % n_noise)]
    if neu.any(): hd.append(Line2D([], [], color=C_PUR, lw=1.2, label='accepted, Fc <= 0 (%d)' % neu.sum()))
    if len(rej): hd.append(Line2D([], [], color='#C4CAD4', lw=1.0, label='other suite2p ROIs (%d, not accepted)' % len(rej)))
    axA.legend(handles=hd, loc='upper right', fontsize=4.8, frameon=True, framealpha=0.8, facecolor='black', labelcolor='white', borderpad=0.3, handlelength=1.2, labelspacing=0.25, edgecolor='none')
    draw_img(axB, O['maxp'] if O.get('maxp') is not None else O['mean'], O, gamma=0.6)
    for i in range(n):
        if acc[i] is None: continue
        lines(axB, [acc[i]], cols[row_cls[i]], 0.6, 1.0, 4); x, y = roi_label_xy(acc[i]); axB.text(x, y - 1.5, str(i + 1), color='white', fontsize=3.4 if n > 60 else 4.2, ha='center', va='bottom', zorder=6)
    axB.set_title('max projection, accepted ROIs numbered', **tf); inner(axB, 'b')
    draw_img(axC, O['mean'], O, dim=0.55); cm = plt.get_cmap('RdBu_r'); nm_ = Normalize(vmin=-1, vmax=1)
    for i in range(n):
        if acc[i] is None: continue
        r = r_face[i] if r_face is not None else np.nan
        for c in acc[i]: axC.fill(c[:, 0], c[:, 1], color=cm(nm_(r)) if np.isfinite(r) else '#888888', alpha=0.92, lw=0.3, ec='white', zorder=4)
    sm = plt.cm.ScalarMappable(norm=nm_, cmap=cm); cax = axC.inset_axes([0.03, 0.06, 0.30, 0.035]); cb = fig.colorbar(sm, cax=cax, orientation='horizontal', ticks=[-1, 0, 1]); cb.ax.tick_params(labelsize=4.4, length=1.0, pad=1, colors='white'); cb.outline.set_edgecolor('white')
    cax.set_title('r', fontsize=4.8, color='white', pad=1)
    axC.set_title('coupling with %s (r)' % BEH_NAME[beh_c], **tf); inner(axC, 'c')
    nu = O['n_unmatched']
    if nu: axC.text(0.99, 0.02, '%d ROI without footprint match' % nu, transform=axC.transAxes, color='white', fontsize=4.4, ha='right', va='bottom')
    # ---- bottom block
    gb = gs[1].subgridspec(1, 4, width_ratios=[1.5, 1.15, 0.9, 1.15], wspace=0.62)
    order = np.asarray(Rc['raster_order']); a = fig.add_subplot(gb[0]); rr = D['roi']['r']; ks = [k for k in ('face', 'whisk', 'pupil') if k in rr]
    T = np.stack([rr[k][order] for k in ks], 1) if ks else np.zeros((n, 0))
    im = a.imshow(T, aspect='auto', cmap='RdBu_r', vmin=-1, vmax=1, interpolation='nearest', rasterized=True)
    a.set_xticks(range(len(ks))); a.set_xticklabels([BEH_NAME[k] for k in ks], fontsize=5, rotation=30, ha='left'); a.xaxis.tick_top(); a.tick_params(axis='x', length=0, pad=1)
    step = 1 if n <= 45 else 5 if n <= 120 else 10
    a.set_yticks(np.arange(0, n, step)); a.set_yticklabels([str(order[j] + 1) for j in range(0, n, step)], fontsize=4.6); a.tick_params(axis='y', length=1.5, pad=1)
    for sp in a.spines.values(): sp.set_visible(False)
    s_ = a.inset_axes([1.01, 0, 0.06, 1.0]); s_.imshow(np.array([[to_rgb(cols[row_cls[i]])] for i in order]), aspect='auto', interpolation='nearest'); s_.axis('off')
    a.set_ylabel('ROI number (order of the raster, page 1)', fontsize=5.0, labelpad=1); plabel(a, 'd', dx=-24, dy=14)
    cax = a.inset_axes([1.16, 0.0, 0.06, 0.35]); cb = fig.colorbar(im, cax=cax, ticks=[-1, 0, 1]); cb.ax.tick_params(labelsize=4.4, length=1.0, pad=1); cb.set_label('r', fontsize=4.6, labelpad=1)
    a = fig.add_subplot(gb[1]); sp = D['roi'].get('space'); plabel(a, 'e', dx=-18, dy=14); a.set_title('r vs distance\n(signal-like pairs)', fontsize=6.0, loc='left', pad=2)
    if sp is None: empty(a, 'fewer than 8\nsignal-like ROIs')
    else:
        a.plot(sp['dist'], sp['r'], '.', ms=2.4, color=C_SIG, alpha=0.5, mew=0); a.axhline(0, color=MUTED, lw=0.4); a.set_xlabel('distance (um)', fontsize=5.4, labelpad=1); a.set_ylabel('r (band-passed)', fontsize=5.4, labelpad=1); a.tick_params(labelsize=5)
        a.text(0.97, 0.03, 'rho %+.2f, %s\n(%d ROIs)' % (sp['rho'], fmt_p(sp['p']), sp['n']), transform=a.transAxes, fontsize=5.2, ha='right', va='bottom')
    a = fig.add_subplot(gb[2]); pc = D['roi'].get('pca'); plabel(a, 'f', dx=-18, dy=14); a.set_title('PCA\n(signal-like ROIs)', fontsize=6.0, loc='left', pad=2)
    if pc is None: empty(a, 'not available')
    else:
        v = np.asarray(pc['var_frac'])[:6] * 100; a.bar(np.arange(1, len(v) + 1), v, color=C_SIG, width=0.7); a.set_xlabel('component', fontsize=5.4, labelpad=1); a.set_ylabel('variance (%)', fontsize=5.4, labelpad=1); a.tick_params(labelsize=5)
        ld = pc['loadings'][:, 0]; same = bool((ld > 0).all() or (ld < 0).all())
        a.text(0.97, 0.97, 'PC1 %.0f%%\nloadings same\nsign: %s' % (v[0], 'yes' if same else 'no'), transform=a.transAxes, fontsize=5.0, ha='right', va='top')
    a = fig.add_subplot(gb[3]); plabel(a, 'g', dx=-18, dy=14); a.set_title('axon mean vs state\n(behaviour deciles)', fontsize=6.0, loc='left', pad=2)
    if not D['tuning']: empty(a, 'no behaviour')
    else:
        for k, d in D['tuning'].items(): a.plot(d['x'], d['yz'], color=BEH_COL[k], lw=1.1, label=BEH_NAME[k] + (' (+1.2 s)' if k == 'pupil' else ''))
        a.axhline(0, color=MUTED, lw=0.4); a.set_xlabel('behaviour percentile', fontsize=5.4, labelpad=1); a.set_ylabel('axon mean (z)', fontsize=5.4, labelpad=1); a.tick_params(labelsize=5); a.legend(frameon=False, fontsize=4.6, loc='upper left', handlelength=1.0, labelspacing=0.2)
    footer(fig, 'Outlines = suite2p footprints: every ROI of the suite2p run (accepted ROIs matched to the rows of the aggregated file by position; constituents of merged ROIs are not drawn).  Numbers = row of the aggregated file / dF/F matrix (1 = first).  '
                'Coupling = Pearson r of the band-passed (1-30 s) ROI dF/F with the behaviour (pupil at +1.2 s).  Table d lists the ROIs in the order of the raster on page 1.  '
                'Distances in um from the ROI centroids; rho = Spearman, p from permutations of the ROI positions.  g: mean axon signal (z) per decile of the behaviour.', H)
    return fig


# ------------------------------------------------------------------ page 3: behavioural events, single events
def page3(Rc, D, F, extra, ttl):
    evall = [(k, D['events'].get(k)) for k in rd.EVENT_ORDER]; ev = [(k, d) for k, d in evall if d is not None and d.get('n', 0) >= 3 and 'Wp' in d]; miss = [(k, d) for k, d in evall if d is None or d.get('n', 0) < 3 or 'Wp' not in d]
    fig, cell, H = frame(Rc, F, extra, ttl, body_mm=216, foot_mm=34)
    ncol = 5; sig = D['sig']
    g = cell.subgridspec(6, ncol, height_ratios=[3.6, 1.6, 1.7, 1.3, 3.3, 1.6], hspace=0.26, wspace=0.30); last_im = {}
    for j in range(ncol):
        if j >= len(ev):
            blank = [fig.add_subplot(g[r, j]) for r in range(6)]
            for a in blank: a.axis('off')
            if j == len(ev) and miss:
                blank[0].text(0.0, 1.0, 'no usable events:\n' + '\n'.join('%s (n = %d)' % (EV_TITLE[k].replace('\n', ' '), 0 if d is None else d.get('n', 0)) for k, d in miss), transform=blank[0].transAxes, fontsize=5.4, color=MUTED, va='top')
            continue
        k, d = ev[j]; lags = d['lags']; axs = [fig.add_subplot(g[r, j]) for r in range(6)]
        axs[0].set_title('%s\nn = %d' % (EV_TITLE[k], d['n']), fontsize=6.2, loc='left', fontweight='bold', pad=2)
        Wp = d['Wp'].astype(np.float32); im = heat(axs[0], Wp, lags, NORM_EV); last_im['ax'] = im; axs[0].tick_params(labelbottom=False); axs[0].set_ylabel('event (time order)' if j == 0 else '', fontsize=5.2, labelpad=1)
        tk = EV_TRIG[k]; Wb = d['Wb'].get(tk)
        if Wb is not None: im2 = heat(axs[1], Wb.astype(np.float32), lags, NORM_BEH, CMAP_BEH); last_im['beh'] = im2
        else: empty(axs[1], 'no behaviour')
        axs[1].tick_params(labelbottom=False); axs[1].set_ylabel(('%s (z)' % BEH_NAME[tk]) if j == 0 else '', fontsize=5.0, labelpad=1)
        a = axs[2]; m, s = d['mean'], d['sem']; nb = d['null_band']
        a.fill_between(lags, nb[0], nb[1], color=C_REJ, alpha=0.30, lw=0); a.fill_between(lags, m - s, m + s, color=C_SIG, alpha=0.28, lw=0); a.plot(lags, m, color=C_SIG, lw=1.2)
        a.axvline(0, color=INK, lw=0.5, ls='--'); a.axhline(0, color=MUTED, lw=0.4); a.tick_params(labelbottom=False, labelsize=5)
        a.text(0.02, 0.97, 'z %+.1f (p %s)' % (d['Rz'], ('< 0.01' if d['p'] < 0.01 else '%.2f' % d['p'])), transform=a.transAxes, fontsize=4.9, va='top', ha='left')
        if j == 0: a.set_ylabel('axon mean dF/F\n(+- SEM, grey = null)', fontsize=5.0, labelpad=1)
        a = axs[3]
        for b_, v in d['beh_mean'].items(): a.plot(lags, v, color=BEH_COL[b_], lw=0.9, label=BEH_NAME[b_])
        a.axvline(0, color=INK, lw=0.5, ls='--'); a.axhline(0, color=MUTED, lw=0.4); a.tick_params(labelsize=5)
        if j == 0: a.set_ylabel('behaviour (z)', fontsize=5.0, labelpad=1); a.legend(frameon=False, fontsize=4.2, loc='upper left', handlelength=0.9, borderpad=0.05, labelspacing=0.1)
        a.set_xlabel('time from onset (s)', fontsize=5.0, labelpad=1)
        a = axs[4]; M = d['roi_avg'].astype(np.float32); resp = np.nanmean(M[:, (lags >= 0) & (lags < 5)], 1); o = np.argsort(-np.nan_to_num(resp, nan=-9)); im3 = heat(a, M[o], lags, NORM_ROI_EV); last_im['roi'] = im3
        class_strip(a, sig[o]); a.tick_params(labelbottom=False); a.set_ylabel('ROI (sorted)' if j == 0 else '', fontsize=5.0, labelpad=1)
        a.text(0.985, 0.03, '%d / %d ROIs > 0' % ((resp > 0).sum(), np.isfinite(resp).sum()), transform=a.transAxes, ha='right', va='bottom', fontsize=4.4, bbox=dict(fc='white', ec='none', alpha=0.75, pad=0.6))
        a = axs[5]; te = d['t_ev'] / 60; Re = d['R_events']; lo, hi = d['null95']
        a.axhspan(lo, hi, color=C_REJ, alpha=0.25, lw=0); a.plot(te, Re, '.', ms=2.6 if d['n'] < 200 else 1.6, color=C_SIG, alpha=0.7 if d['n'] < 200 else 0.35, mew=0); a.axhline(0, color=MUTED, lw=0.4); a.axhline(d['R'], color=INK, lw=0.8)
        a.set_xlabel('event time in recording (min)', fontsize=4.8, labelpad=1); a.tick_params(labelsize=5)
        if j == 0: a.set_ylabel('response per event (dF/F)', fontsize=4.8, labelpad=1)
        for r in (0, 1, 2, 3, 4): axs[r].set_xlim(lags[0], lags[-1])
    items = [(last_im[k_], lab, tks) for k_, lab, tks in (('ax', 'dF/F (axon mean)', [-1, 0, 1]), ('beh', 'triggering behaviour (z)', [-2, 0, 2]), ('roi', 'ROI dF/F', [-0.6, 0, 0.6])) if k_ in last_im]
    cbars(fig, H, items)
    footer(fig, 'Rows: a = every single event (chronological, first on top; axon mean of the signal-like ROIs, baseline -8..-3 s subtracted).  b = the behaviour that defines the event, same events.  c = mean +- SEM (blue) and the 95% band of the same onsets circularly shifted by a random offset (grey).  '
                'd = all behaviours (z).  e = every ROI averaged over the events (class strip: blue signal-like, amber other; sorted by the 0-5 s response).  f = response of every single event (mean 0..5 s minus -6..-1 s; saccades 0..2 s minus -3..-1 s) '
                'against its time in the recording; black line = mean, grey = 95% of the null of the mean.  Events: hysteresis crossings of the smoothed behaviour after >= 5 s (pupil 8 s) of quiescence, excluding 2 s before to 6 s after every stimulus onset; '
                'saccade-like = eye displacement > 4 deg in 100 ms (detection-limited).  Colour scales are common to all recordings (axon dF/F +-1, ROI +-0.6).', H)
    return fig


# ------------------------------------------------------------------ page 4: stimuli, single trials
def scatter_trial(a, d, beh, first):
    """one dot per trial: axon response (mean in the response window minus baseline) against the behaviour change evoked in the same window"""
    from scipy.stats import spearmanr
    am = d.get('amp', {}); y = am.get('P'); x = am.get('b_' + beh)
    lab = {'face': 'face motion', 'whisk': 'whisking', 'pupil': 'pupil'}[beh]
    if y is None or x is None: empty(a, 'no ' + lab); return
    ok = np.isfinite(x) & np.isfinite(y); blk = d['blk']
    a.scatter(x[ok], y[ok], c=blk[ok], cmap='viridis', s=5, linewidths=0, alpha=0.85, vmin=blk.min(), vmax=max(blk.max(), blk.min() + 1))
    a.axhline(0, color=MUTED, lw=0.4); a.axvline(0, color=MUTED, lw=0.4); a.tick_params(labelsize=4.8); a.set_xlabel('evoked %s (z)' % lab, fontsize=5.0, labelpad=1)
    if first: a.set_ylabel('axon response / trial (dF/F)', fontsize=4.8, labelpad=1)
    if ok.sum() >= 8:
        rho, p = spearmanr(x[ok], y[ok]); a.text(0.03, 0.97, 'rho %+.2f, %s\nn = %d trials' % (rho, fmt_p(p), ok.sum()), transform=a.transAxes, fontsize=4.6, va='top', ha='left')


def page4(Rc, D, F, extra, ttl):
    keys = [k for k in STIM_ORDER if k in D['stim']]
    if not keys:
        fig, cell, H = frame(Rc, F, extra, ttl, body_mm=40, foot_mm=10); a = fig.add_subplot(cell); a.axis('off')
        a.text(0.0, 0.9, 'No stimulus-locked trials in this recording (no stimulus onsets in non-interrupted blocks).', fontsize=7, va='top', color=MUTED); return fig
    fig, cell, H = frame(Rc, F, extra, ttl, body_mm=236, foot_mm=34)
    ncol = max(len(keys), 3); sig = D['sig']
    g = cell.subgridspec(7, ncol, height_ratios=[3.8, 2.0, 3.3, 1.7, 1.3, 3.3, 2.3], hspace=0.30, wspace=0.30); last = {}
    for j in range(ncol):
        if j >= len(keys):
            for r in range(6): fig.add_subplot(g[r, j]).axis('off')
            if len(keys) == 1 and j in (1, 2):           # single stimulus type: the free columns hold the trial-by-trial scatter against the other behaviours
                d = D['stim'][keys[0]]; b_ = ('whisk', 'pupil')[j - 1]; scatter_trial(fig.add_subplot(g[6, j]), d, b_, j == 1)
            else: fig.add_subplot(g[6, j]).axis('off')
            continue
        k = keys[j]; d = D['stim'][k]; rel = d['rel']; axs = [fig.add_subplot(g[r, j]) for r in range(7)]
        A = d['A'].astype(np.float32); ntr = d['n']; blk = d['blk']; aw = STIM_AW[k]; z = d.get('z', {})
        axs[0].set_title('%s\nn = %d trials, %d blocks' % (STIM_TITLE[k], ntr, len(np.unique(blk))), fontsize=6.2, loc='left', fontweight='bold', pad=2)
        Pm = d['P']; im = heat(axs[0], Pm, rel, NORM_AX, blk=blk); last['ax'] = im; axs[0].tick_params(labelbottom=False); axs[0].set_ylabel('trial (axon mean)' if j == 0 else '', fontsize=5.0, labelpad=1)
        fb = d.get('beh', {}).get('face')
        if fb is not None: im2 = heat(axs[1], fb, rel, NORM_BEH, CMAP_BEH, blk=blk); last['beh'] = im2
        else: empty(axs[1], 'no face motion')
        axs[1].tick_params(labelbottom=False); axs[1].set_ylabel('trial (face motion, z)' if j == 0 else '', fontsize=5.0, labelpad=1)
        M = np.nanmean(A, 1); resp = d['amp_roi'].mean(1) if np.isfinite(d['amp_roi']).any() else np.zeros(len(M)); o = np.argsort(-np.nan_to_num(resp, nan=-9))
        im3 = heat(axs[2], M[o], rel, NORM_ROI); last['roi'] = im3; class_strip(axs[2], sig[o]); axs[2].tick_params(labelbottom=False); axs[2].set_ylabel('ROI (sorted)' if j == 0 else '', fontsize=5.0, labelpad=1)
        axs[2].text(0.985, 0.03, '%d / %d ROIs > 0' % ((resp > 0).sum(), len(resp)), transform=axs[2].transAxes, ha='right', va='bottom', fontsize=4.4, bbox=dict(fc='white', ec='none', alpha=0.75, pad=0.6))
        a = axs[3]; m, s = np.nanmean(Pm, 0), sem(Pm); a.fill_between(rel, m - s, m + s, color=C_SIG, alpha=0.25, lw=0); a.plot(rel, m, color=C_SIG, lw=1.2, label='raw')
        if d.get('res_mv') is not None: a.plot(rel, np.nanmean(d['res_mv'], 0), color=fr.C_TEAL, lw=0.9, ls='--', label='movement removed')
        a.axvspan(aw[0], aw[1], color=C_REJ, alpha=0.13, lw=0); a.axvline(0, color=INK, lw=0.5, ls='--'); a.axhline(0, color=MUTED, lw=0.4); a.tick_params(labelbottom=False, labelsize=5)
        if z: a.text(0.02, 0.97, 'z %+.1f%s' % (z['P'], ('  |  movement removed %+.1f' % z['res_mv']) if 'res_mv' in z else ''), transform=a.transAxes, fontsize=4.7, va='top', ha='left')
        if j == 0: a.set_ylabel('axon mean dF/F', fontsize=5.0, labelpad=1); a.legend(frameon=False, fontsize=4.2, loc='lower right', handlelength=1.0, borderpad=0.05, labelspacing=0.1)
        a = axs[4]
        for b_, col in (('pupil', C_BEH['pupil']), ('face', C_BEH['face']), ('whisk', C_BEH['whisk']), ('loco', C_BEH['ball'])):
            if b_ in d.get('beh', {}): a.plot(rel, np.nanmean(d['beh'][b_], 0), color=col, lw=0.9, label=BEH_NAME[b_])
        a.axvline(0, color=INK, lw=0.5, ls='--'); a.axhline(0, color=MUTED, lw=0.4); a.axvspan(aw[0], aw[1], color=C_REJ, alpha=0.13, lw=0); a.tick_params(labelsize=5)
        if j == 0: a.set_ylabel('behaviour (z)', fontsize=5.0, labelpad=1); a.legend(frameon=False, fontsize=4.2, loc='upper left', handlelength=0.9, borderpad=0.05, labelspacing=0.1)
        a.set_xlabel('time from onset (s)', fontsize=5.2, labelpad=1)
        a = axs[5]; AM = d['amp_roi'][o]; im4 = a.imshow(AM, aspect='auto', cmap=CMAP_AX, norm=NORM_AX, interpolation='nearest', extent=(0.5, ntr + 0.5, AM.shape[0] + 0.5, 0.5), rasterized=True); last['amp'] = im4
        for b in np.where(np.diff(blk) != 0)[0]: a.axvline(b + 1.5, color='white', lw=0.7)
        class_strip(a, sig[o]); a.set_xlabel('trial', fontsize=5.2, labelpad=1); a.tick_params(labelsize=4.8); a.spines['left'].set_visible(False); a.set_yticks([1, AM.shape[0]] if AM.shape[0] > 1 else [1]); a.set_ylabel('ROI (same order as c)' if j == 0 else '', fontsize=5.0, labelpad=1)
        for r in range(5): axs[r].set_xlim(rel[0], rel[-1])
        scatter_trial(axs[6], d, 'face', j == 0)
        if not d.get('cache_ok', True): axs[0].text(0.5, 0.5, 'trial count differs from cached analysis', transform=axs[0].transAxes, ha='center', fontsize=4.6, color='red')
    cbars(fig, H, [(last[k_], lab, tks) for k_, lab, tks in (('ax', 'dF/F (axon mean / ROI, 30 s high-passed)', [-0.5, 0, 0.5]), ('beh', 'face motion (z)', [-2, 0, 2])) if k_ in last])
    footer(fig, 'Rows: a = every single trial (chronological, white lines = block boundaries; axon mean of the signal-like ROIs, baseline subtracted).  b = the same trials of face motion (z).  c = every ROI averaged over the trials (class strip: blue signal-like, amber other; sorted by response).  '
                'd = mean +- SEM raw (blue) and after removing the concurrent face / whisking / ball movement (teal dashed); z = response against onsets shifted inside the block.  e = behaviours (z).  '
                'f = response of every ROI (rows, same order as c) on every trial (columns), mean in the grey window minus baseline.  g = every trial: axon response against the behaviour change evoked in the same window (colour = block).  Windows: flash 0-2 s, full-field flash 2-32 s, bar 0.5-4 s, loom 0-4 s, square 0-3 s; trials of interrupted blocks dropped.  Colour scales are common to all recordings.', H)
    return fig


# ------------------------------------------------------------------ page 5: lick classes, single events
def page5(Rc, D, L, sel, F, extra, ttl):
    if L is None:
        fig, cell, H = frame(Rc, F, extra, ttl, body_mm=30, foot_mm=10); a = fig.add_subplot(cell); a.axis('off')
        a.text(0.0, 0.9, 'Lick categories not available: %s' % fr.LICK_NA.get(Rc['name'], 'no lick-class analysis for this recording'), fontsize=7, va='top', color=MUTED); return fig
    fig, cell, H = frame(Rc, F, extra, ttl, body_mm=190, foot_mm=34)
    raw = L['raw']; mt = L['matched'].get('P', {}); mc = L['matched'].get('control', {})
    g = cell.subgridspec(5, 5, height_ratios=[4.2, 2.8, 1.4, 1.0, 2.0], hspace=0.28, wspace=0.30); last = None
    for j, c in enumerate(fr.LICK_CLS):
        d = raw[c]; t = d['tau']; axs = [fig.add_subplot(g[r, j]) for r in range(5)]; n = d['n']
        axs[0].set_title('%s\nn = %d' % (fr.LICK_TITLE[c], n), fontsize=6.0, loc='left', fontweight='bold', pad=2)
        if n < 3:
            for a_ in axs: a_.axis('off')
            axs[0].text(0.5, 0.5, 'no events of this class\nin this recording', transform=axs[0].transAxes, ha='center', va='center', fontsize=5.6, color=MUTED); continue
        if n >= 3 and 'P_trials' in d: M = d['P_trials'].astype(np.float32); last = heat(axs[0], M, t, NORM_AX); axs[0].set_ylabel('event (time order)' if j == 0 else '', fontsize=5.0, labelpad=1)
        else: empty(axs[0], 'too few events')
        axs[0].tick_params(labelbottom=False)
        a = axs[1]
        if n >= 5:
            P, s_ = d['P'], d['P_sem']; a.fill_between(t, P - s_, P + s_, color=C_SIG, alpha=0.25, lw=0); a.plot(t, P, color=C_SIG, lw=1.1, label='signal-like')
            if 'ctl' in d: a.plot(t, d['ctl'], color=C_NOISE, lw=0.7, label='noise-like')
        a.axvline(0, color=INK, lw=0.5, ls='--'); a.axhline(0, color=MUTED, lw=0.4); a.tick_params(labelbottom=False, labelsize=5)
        if j == 0: a.set_ylabel('dF/F (raw, +- SEM)', fontsize=5.0, labelpad=1); a.legend(frameon=False, fontsize=4.2, loc='upper left', handlelength=1.0, borderpad=0.05, labelspacing=0.1)
        a = axs[2]
        for bk, col, lab in fr.BEH_Z:
            if bk in d: a.plot(t, d[bk], color=col, lw=0.8, label=lab)
        a.axvline(0, color=INK, lw=0.5, ls='--'); a.axhline(0, color=MUTED, lw=0.4); a.tick_params(labelbottom=False, labelsize=5)
        if j == 0: a.set_ylabel('behaviour (z)', fontsize=5.0, labelpad=1)
        a = axs[3]
        if 'lick_rate' in d: a.plot(t, d['lick_rate'], color=fr.C_LICK, lw=0.9)
        a.axvline(0, color=INK, lw=0.5, ls='--'); a.set_ylim(bottom=0); a.tick_params(labelbottom=False, labelsize=5)
        if j == 0: a.set_ylabel('licks/s', fontsize=5.0, labelpad=1)
        a = axs[4]; v = mt.get(c); a.set_title('event - movement-matched controls', fontsize=4.8, loc='left', color=MUTED, pad=1)
        if v and v.get('traces'):
            tau = v['tau']; tr = v['traces']['P']; dm_, ds_ = np.asarray(tr['diff_mean'], float), np.asarray(tr['diff_sem'], float)
            a.fill_between(tau, dm_ - ds_, dm_ + ds_, color=C_SIG, alpha=0.25, lw=0); a.plot(tau, dm_, color=C_SIG, lw=1.0); a.axvspan(0, 3, color='#FFF2CC', alpha=0.5, lw=0, zorder=0); a.axvline(0, color=INK, lw=0.5); a.axhline(0, color=MUTED, lw=0.4)
            ss_ = v['stats']['matched']; o = v['obs']; ctl = mc.get(c, {}).get('obs', {})
            a.text(0.02, 0.98, 'matched %+.3f (z %+.1f)\nraw %+.3f | n %d/%d' % (o['matched'], ss_['z'], o['naive'], o['n_matched'], v['n_events']), transform=a.transAxes, fontsize=4.6, va='top', ha='left')
            if ctl and 'matched' in ctl: a.text(0.98, 0.02, 'noise-like %+.3f' % ctl['matched'], transform=a.transAxes, fontsize=4.3, va='bottom', ha='right', color=C_NOISE)
        else: a.text(0.5, 0.5, 'not matched:\n' + ('fewer than 8 events' if not (v and v.get('note')) else v['note']), transform=a.transAxes, ha='center', va='center', fontsize=4.8, color=MUTED)
        a.tick_params(labelsize=5); a.set_xlabel('time from event (s)', fontsize=5.2, labelpad=1)
        if j == 0: a.set_ylabel('dF/F', fontsize=5.0, labelpad=1)
        for r in range(4): axs[r].set_xlim(t[0], t[-1])
    if last is not None: cbars(fig, H, [(last, 'dF/F (axon mean, 30 s high-passed, baseline -3..-0.5 s subtracted)', [-0.5, 0, 0.5])], y_mm=17.5)
    footer(fig, 'Row a = every single event of the class in chronological order (first on top).  Spontaneous = lick bout in the wait (> 3 s before the square) or >= 20 s into a grey break; hit = lick 0.1-3 s after the square onset, miss = none.  '
                'Last row: event minus equal face / whisking / jaw / lick-rate windows of the same recording outside square periods (yellow = 0-3 s test window).  Colour scale common to all recordings.', H)
    return fig


# ------------------------------------------------------------------ driver
PAGES = [('overview', 'overview: behaviour and coupling'), ('outlines', 'FOV, ROI outlines, heterogeneity'), ('events', 'behavioural events, single events'), ('stimuli', 'stimuli, single trials'), ('lick', 'lick categories, single events')]


def build_recording(name, Rc, F, vmax, D, L, sel, outroot):
    task = Rc['meta']['group'].startswith('lick'); extra = make_extra(Rc, L, sel); tag = name.replace('Animal', ''); d = os.path.join(outroot, tag); os.makedirs(d, exist_ok=True)
    plist = [('overview', lambda t: page1(Rc, F, vmax, extra, t)), ('outlines', lambda t: page2(Rc, D, F, extra, t)), ('events', lambda t: page3(Rc, D, F, extra, t)), ('stimuli', lambda t: page4(Rc, D, F, extra, t))]
    if task: plist.append(('lick', lambda t: page5(Rc, D, L, sel, F, extra, t)))
    pdf = PdfPages(os.path.join(outroot, tag + '.pdf')); files = []
    for i, (key, fn) in enumerate(plist):
        title = '%d / %d  %s' % (i + 1, len(plist), dict(PAGES)[key]); fig = fn(title)
        f = os.path.join(d, '%d_%s.png' % (i + 1, key)); fig.savefig(f, dpi=200, facecolor='white'); pdf.savefig(fig, facecolor='white'); plt.close(fig); files.append(f)
    pdf.close(); return files




def write_index(usable, Rs, allF, made):
    """INDEX.md: one row per recording with links to its pages, counts and flags"""
    rows = []
    for n in usable:
        if n not in made: continue
        D = pickle.load(open(os.path.join(rd.CACHE_, n + '.pkl'), 'rb')); tag = n.replace('Animal', ''); m = Rs[n]['meta']; O = D['outlines']
        ev = ', '.join('%s %d' % (k.split('_')[0], D['events'][k]['n']) for k in rd.EVENT_ORDER if k in D['events'] and D['events'][k].get('n', 0) >= 3) or 'none'
        st = ', '.join('%s %d' % (k, D['stim'][k]['n']) for k in STIM_ORDER if k in D['stim']) or 'none'
        fl_ = ', '.join('%s:%s' % (f['sev'][0], f['code']) for f in allF[n] if f['sev'] != 'INFO') or '-'
        links = ' '.join('[%s](%s/%s)' % (os.path.basename(f).split('_')[0], tag, os.path.basename(f)) for f in made[n])
        rows.append('| %s | %s | %s | %d (%d signal-like) + %d other | %s | %s | %s | [pdf](%s.pdf) %s |' % (tag, m['group'], m['codec'], len(D['sig']), int(D['sig'].sum()), len(O['rej']), ev, st, fl_, tag, links))
    hdr = ('# Per-recording figure set with single events / single trials as heatmaps and every ROI outline (%s)\n\n' % __import__('datetime').date.today().isoformat() +
           'Usable recordings = those of plots/recording_pages (no EXCL flag).  Pages: 1 overview (behaviour, correlations), 2 FOV with every ROI outline + per-ROI coupling + heterogeneity, 3 behavioural events (single events), '
           '4 stimuli (single trials), 5 lick categories (lick-task recordings).  Colour scales are common to all recordings.  Code: axon analysis/recording_figures (rec_data.py -> rec_figures.py).\n\n'
           '| recording | group | codec | ROIs | behavioural events (n) | stimulus trials (n) | flags | pages |\n|---|---|---|---|---|---|---|---|\n')
    open(os.path.join(OUTDIR, 'INDEX.md'), 'w', encoding='utf-8').write(hdr + '\n'.join(rows) + '\n')


if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    Rs = fr.load_all(); allF = fl.compute_flags(Rs); usable = rd.usable_sessions(); vmax = fr.common_vmax([Rs[n] for n in usable if n in Rs])
    sys.path.insert(0, os.path.join(rd.AX_, 'lick_classes')); import select_lick as sl
    Ls = {n: fr.load_lick(n) for n in usable if Rs[n]['meta']['group'].startswith('lick')}; Sel = sl.select({n: L for n, L in Ls.items() if L is not None})
    names = [('Animal' + a if not a.startswith('Animal') else a) for a in args] or usable; made = {}
    for n in names:
        f = os.path.join(rd.CACHE_, n + '.pkl')
        if not os.path.exists(f): print('no data cache', n); continue
        D = pickle.load(open(f, 'rb'))
        if D.get('error'): print('data error', n, D['error']); continue
        made[n] = build_recording(n, Rs[n], allF[n], vmax, D, Ls.get(n), Sel.get(n), OUTDIR); print('pages', n, len(made[n]), flush=True)
    if not args:
        write_index(usable, Rs, allF, made)
        from PIL import Image
        ims = []
        for n in usable:
            for f in made.get(n, []):
                im = Image.open(f).convert('RGB'); ims.append(im.resize((1300, int(im.height * 1300 / im.width)), Image.LANCZOS))
        if ims: ims[0].save(os.path.join(OUTDIR, 'all_recordings.pdf'), save_all=True, append_images=ims[1:], resolution=120, quality=82); print('combined pdf', len(ims), 'pages')
    print('FIG_DONE')
