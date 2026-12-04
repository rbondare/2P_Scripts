"""FIRST-LOOK FIGURE SET: one folder per aggregated recording + one sheet comparing all of them (axon analysis/recording_figures).
usage: python rec_figures.py [session ...] [--page1]      (default: every aggregated recording; needs rec_data.py caches of ALL recordings, they give each page its context)
Output: plots/recording_figures/<animal>_<date>_<time>/<n>_<page>.png + the same pages in <session>.pdf;
        without session arguments also quality_overview.pdf / _page*.png / .csv, INDEX.md and all_recordings.pdf (contact copy, 1300 px wide pages)

Pages per recording (nothing is pooled across recordings):
  1 quality        quality numbers (each with its place among all recordings); raster, mean dF/F and the 3 best ROIs with the behaviour; whisking and pupil: lag curve,
                   whole-session overlay and 3 min zoom; face / jaw / ball lag curves; ROI x ROI correlation and per-ROI r
  2 outlines       FOV with EVERY suite2p ROI outline (best 3 marked), accepted ROIs numbered, per-ROI coupling map, ROI table, PCA / distance, tuning
  3 events         face-movement starts, whisking starts, pupil dilations, locomotion onsets, saccades: SINGLE EVENTS as heatmaps, average + shift null, behaviour, ROI x time, per event
  4 stimuli        every stimulus type: SINGLE TRIALS as heatmaps (axon mean, face motion), ROI x time, mean raw / movement removed, behaviour, ROI x trial response
  5 lick task      (lick-task recordings) spontaneous lick / grey-break lick / hit / miss: SINGLE EVENTS as heatmaps, average, behaviour, lick rate, movement-matched difference
Colour scales are common to all recordings (dF/F +-0.5 for single events / trials), so pale = small, not 'rescaled'.
"""
import sys, os, csv, pickle, textwrap, numpy as np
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
from matplotlib.lines import Line2D
from matplotlib.backends.backend_pdf import PdfPages

OUTDIR = rd.OUT_
C_PUR = '#7E57C2'; C_TEAL = '#0F766E'
C_BEST = '#111827'                                  # the average of the 3 best ROIs, wherever it is drawn next to the axon mean (blue)
C_ZOOM = '#FDE68A'; C_QUIET = '#64748B'
LONG_S, OVERLAY_SMOOTH_S = 600.0, 5.0              # whole-recording overlays of recordings longer than LONG_S are smoothed over OVERLAY_SMOOTH_S (else 1 s, as the zoom)
ROI_TEST_SEP_S = 120.0                              # = state_signal.SEP: smallest time shift of the null of the per-ROI test (panel e)
CMAP_AX = 'RdBu_r'; CMAP_BEH = 'PuOr_r'
NORM_AX = TwoSlopeNorm(vmin=-0.5, vcenter=0, vmax=0.5)
NORM_EV = TwoSlopeNorm(vmin=-1.0, vcenter=0, vmax=1.0)          # behavioural events are larger than stimulus responses
NORM_ROI = TwoSlopeNorm(vmin=-0.4, vcenter=0, vmax=0.4)
NORM_ROI_EV = TwoSlopeNorm(vmin=-0.6, vcenter=0, vmax=0.6)
NORM_BEH = TwoSlopeNorm(vmin=-2.5, vcenter=0, vmax=2.5)
EV_TITLE = {'face_start': 'face movement\nstart', 'whisk_start': 'whisking\nstart', 'pupil_dilation': 'pupil dilation\nstart', 'loco_onset': 'locomotion\nonset (ball)', 'saccade': 'saccade'}
BEH_COL = {'face': C_BEH['face'], 'whisk': C_BEH['whisk'], 'pupil': C_BEH['pupil'], 'loco': C_BEH['ball'], 'jaw': fr.C_JAW}
BEH_NAME = {'face': 'face motion', 'whisk': 'whisking', 'pupil': 'pupil', 'loco': 'ball', 'jaw': 'jaw'}
STIM_ORDER = ['flash', 'fff', 'bar', 'loom_expand', 'loom_recede', 'square']
STIM_TITLE = {'flash': 'flash', 'fff': 'full-field\nflash', 'bar': 'moving bar', 'loom_expand': 'expanding\nloom', 'loom_recede': 'receding\nloom', 'square': 'square onset'}
STIM_AW = {k: sr_ for k, sr_ in __import__('stim_response').AWIN.items()}
PW = 183.0                                          # page width, mm


def sem(X): return np.nanstd(X, 0) / np.sqrt(np.maximum(np.isfinite(X).sum(0), 1))
def f32(a): return np.asarray(a, np.float32)
def tagof(name): return name.replace('Animal', '')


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


# ------------------------------------------------------------------ page 1: quality
# the numbers of the tiles: (key, label, format, 'high' / 'low' is better or None)
TILES = [('snr_best10', 'signal-to-noise,\n10 best ROIs', '%.1f', 'high'), ('snr_median', 'signal-to-noise,\nmedian ROI', '%.1f', 'high'), ('n_sig', 'signal-like ROIs\n(of accepted)', '%d', 'high'),
         ('noise_pct', 'frame noise\n(% of brightness)', '%.1f', 'low'), ('motion_px', 'image motion\n(px, jitter)', '%.2f', 'low'), ('face_still_pct', 'face still\n(% of time)', '%.0f', None),
         ('minutes', 'length\n(minutes)', '%.0f', 'high')]


def ordinal(k): return '%d%s' % (k, 'th' if 10 <= k % 100 <= 20 else {1: 'st', 2: 'nd', 3: 'rd'}.get(k % 10, 'th'))


def place(Q, name, key, better):
    """(rank of this recording, number of recordings with a value); 1 = best"""
    v = Q[name].get(key, np.nan); allv = np.array([q.get(key, np.nan) for q in Q.values()], float); allv = allv[np.isfinite(allv)]
    if not np.isfinite(v) or better is None: return None, len(allv)
    return int(1 + ((allv > v) if better == 'high' else (allv < v)).sum()), len(allv)


def ax_mm(fig, H, x, top, w, h):
    """axes placed in mm: x from the left, top from the top of the page"""
    return fig.add_axes([x / PW, 1 - (top + h) / H, w / PW, h / H])


def text_mm(fig, H, x, top, s, **kw):
    kw.setdefault('va', 'top'); kw.setdefault('ha', 'left'); kw.setdefault('color', INK)
    return fig.text(x / PW, 1 - top / H, s, **kw)


def tiles(fig, H, top, Q, name):
    w = (PW - 10) / len(TILES)
    for j, (key, label, fmt, better) in enumerate(TILES):
        x = 5 + j * w
        fig.add_artist(Rectangle(((x + 0.5) / PW, 1 - (top + 18.5) / H), (w - 1) / PW, 18.5 / H, transform=fig.transFigure, fc='#F5F6F8', ec='none', zorder=-1))
        text_mm(fig, H, x + 2, top + 0.8, label, fontsize=5.0, color=MUTED, linespacing=1.15)
        v = Q[name].get(key, np.nan)
        val = '-' if not np.isfinite(v) else (fmt % v + (' / %d' % Q[name]['n_roi'] if key == 'n_sig' else ''))
        text_mm(fig, H, x + 2, top + 5.8, val, fontsize=10.5 if key != 'n_sig' else 9.5, fontweight='bold')
        k, n = place(Q, name, key, better)
        text_mm(fig, H, x + 2, top + 10.8, '%s best of %d' % (ordinal(k), n) if k else ('not ranked' if np.isfinite(v) else 'not measured'), fontsize=4.8, color=MUTED)
        allv = np.array([q.get(key, np.nan) for q in Q.values()], float); allv = allv[np.isfinite(allv)]
        if not len(allv): continue
        a = ax_mm(fig, H, x + 2, top + 13.2, w - 4, 3.0); a.axis('off')
        lo, hi = allv.min(), allv.max(); pad = 0.03 * max(hi - lo, 1e-9); a.set_xlim(lo - pad, hi + pad); a.set_ylim(0, 1)
        a.axhline(0.5, color='#D1D5DB', lw=0.5); a.plot(allv, np.full(len(allv), 0.5), '|', ms=4.5, mew=0.5, color='#9CA3AF')
        if np.isfinite(v): a.plot([v], [0.5], 'o', ms=4.2, color=C_SIG, mec='white', mew=0.5, zorder=5)
        text_mm(fig, H, x + 2, top + 16.0, fmt % lo, fontsize=4.2, color=MUTED); text_mm(fig, H, x + w - 2, top + 16.0, fmt % hi, fontsize=4.2, color=MUTED, ha='right')


def smooth_s(y, s): return xc.nsmooth(np.asarray(y, float), s / DT)


def rowlabel(a, txt, col=INK, fs=5.2): a.set_ylabel(txt, fontsize=fs, rotation=0, ha='right', va='center', labelpad=3, color=col)


def bare(a, left=False):
    a.tick_params(axis='x', labelbottom=False, bottom=False); a.spines['bottom'].set_visible(False)
    if not left: a.set_yticks([]); a.spines['left'].set_visible(False)


TRACE_X, TRACE_W = 19.0, 156.0


def trace_rows(task):
    return [('stim', 4.5), ('raster', 22.0), ('mean', 9.0), ('best0', 9.0), ('best1', 9.0), ('best2', 9.0), ('face', 6.5), ('whisk', 6.5), ('jaw', 5.0), ('pupil', 6.5), ('ball', 5.0)] + ([('lick', 5.0)] if task else []) + [('shift', 5.0)]


ROW_GAP = 0.7


def traces_height(task): rows = trace_rows(task); return sum(h for _, h in rows) + ROW_GAP * (len(rows) - 1)


def traces(fig, H, top, Rc, D, vmax):
    t = Rc['t']; dur = float(t[-1]); st = Rc['stim']; B = Rc['beh']; S = D['states']; task = Rc.get('lick_rate') is not None; z0, z1 = D['zoom']
    ax = {}; y = top
    for key, h in trace_rows(task):
        ax[key] = ax_mm(fig, H, TRACE_X, y, TRACE_W, h); ax[key].set_xlim(0, dur); y += h + ROW_GAP
    for k, a in ax.items():
        if k != 'stim': a.axvspan(z0, z1, color=C_ZOOM, alpha=0.35, lw=0, zorder=0)
    # stimulus strip
    a = ax['stim']; a.set_ylim(0, 1); a.axis('off')
    for key, sp, it in zip(st['blk_key'], st['blk_span'], st['blk_int']):
        if not np.all(np.isfinite(sp)): continue
        a.add_patch(Rectangle((sp[0], 0), sp[1] - sp[0], 1, fc=fr.BLK_COL.get(key, '#E5E5E5'), ec='white', lw=0.4, hatch='////' if it else None))
        if sp[1] - sp[0] > 0.045 * dur: a.text((sp[0] + sp[1]) / 2, 0.5, fr.BLK_LAB.get(key, key) + (' (interrupted)' if it else ''), fontsize=4.6, ha='center', va='center', color=INK)
    on = np.asarray(st['on_t'], float); on = on[(on >= 0) & (on <= dur)]
    for o in on: a.plot([o, o], [0, 0.33], color=INK, lw=0.35)
    a.text(-0.006 * dur, 0.5, 'stimuli (n = %d)' % len(on), fontsize=5.0, ha='right', va='center', color=MUTED)
    # raster
    a = ax['raster']; M = Rc['raster']; ns = Rc['n_raster_sig']; n = len(M)
    im = a.imshow(M, aspect='auto', cmap='Blues', vmin=-0.05, vmax=vmax, extent=(0, dur, n, 0), interpolation='nearest')
    a.axvline(z0, color='#B45309', lw=0.5); a.axvline(z1, color='#B45309', lw=0.5)
    if ns and ns < n: a.axhline(ns, color=INK, lw=0.5)
    a.set_yticks([ns / 2] + ([ns + (n - ns) / 2] if n > ns else []) if ns else [n / 2]); a.set_yticklabels((['signal-like\n(%d)' % ns] + (['other\n(%d)' % (n - ns)] if n > ns else [])) if ns else ['all accepted\n(%d)' % n], fontsize=5.0)
    a.tick_params(axis='y', length=0); a.tick_params(axis='x', labelbottom=False, bottom=False); a.spines['bottom'].set_visible(False)
    cax = a.inset_axes([1.008, 0.05, 0.012, 0.9]); cb = fig.colorbar(im, cax=cax); cb.ax.tick_params(labelsize=4.6, length=1.2, pad=1); cb.set_label('dF/F', fontsize=4.8, labelpad=1)
    # mean + the three best ROIs on one common dF/F scale
    best = D['best']; P = smooth_s(Rc['P'], 0.4); rows_ = [smooth_s(r, 0.4) for r in best['dff']]
    allv = [v[np.isfinite(v)] for v in [P] + rows_]; lo = min(np.percentile(v, 0.2) for v in allv if v.size); hi = max(np.percentile(v, 99.7) for v in allv if v.size)
    tick = float('%.1g' % (0.6 * hi)) if hi > 0 else 0.5
    def dff_row(a, v, col, lab, labcol):
        a.plot(t, v, color=col, lw=0.45); a.set_ylim(lo, hi); a.set_yticks([0, tick]); a.set_yticklabels(['0', '%g' % tick], fontsize=4.4); a.tick_params(axis='y', length=1.5, pad=0.5)
        bare(a, left=True); a.text(-0.032, 0.5, lab, transform=a.transAxes, fontsize=5.0, ha='right', va='center', color=labcol, linespacing=1.2)
    dff_row(ax['mean'], P, C_SIG, 'mean dF/F\n%d ROIs' % Rc['n_pop'], C_SIG)
    for i in range(3):
        a = ax['best%d' % i]
        if i < len(rows_):
            r = int(best['rows'][i]); cls = '' if D['sig'][r] else ', noise-like'
            dff_row(a, rows_[i], C_BEST, 'best %d: ROI %d\nSNR %.1f%s' % (i + 1, r + 1, best['snr'][i], cls), C_BEST)
        else: empty(a, 'fewer than %d usable ROIs' % (i + 1))
    # behaviour rows with what the detectors see
    def beh_row(a, y_, lab, col):
        bare(a); rowlabel(a, lab, col)
        if y_ is None or not np.isfinite(y_).any(): a.text(0.5, 0.5, 'no %s channel' % lab.split('\n')[0], transform=a.transAxes, ha='center', va='center', fontsize=5.0, color=MUTED); return None
        y_ = np.asarray(y_, float); a.plot(t, y_, color=col, lw=0.45); l, h = np.nanpercentile(y_, [0.3, 99.9]); l, h = l - 0.18 * (h - l), h + 0.05 * (h - l); a.set_ylim(l, h); return l, h
    lim = beh_row(ax['face'], B.get('face'), 'face motion\n(log)', C_BEH['face'])
    if lim and 'quiet' in S: ax['face'].fill_between(t, lim[0], lim[0] + 0.10 * (lim[1] - lim[0]), where=S['quiet'], color=C_QUIET, lw=0, step='mid')
    lim = beh_row(ax['whisk'], B.get('whisk'), 'whisking\n(log index)', C_BEH['whisk'])
    if lim and 'whisk_on' in S: ax['whisk'].fill_between(t, lim[0], lim[0] + 0.10 * (lim[1] - lim[0]), where=S['whisk_on'], color=C_BEH['whisk'], lw=0, step='mid')
    beh_row(ax['jaw'], B.get('jaw'), 'jaw / chin\n(log)', fr.C_JAW)
    lim = beh_row(ax['pupil'], B.get('pupil'), 'pupil area', C_BEH['pupil'])
    if lim and 'pupil_dilation' in S.get('onsets', {}):
        d_ = S['onsets']['pupil_dilation'] - D['t0']; ax['pupil'].plot(d_, np.full(len(d_), lim[0] + 0.06 * (lim[1] - lim[0])), '|', ms=2.6, mew=0.4, color=C_BEH['pupil'])
    a = ax['ball']; bare(a)
    if Rc['loco_ok'] and 'loco' in B: a.plot(t, B['loco'], color=C_BEH['ball'], lw=0.45); rowlabel(a, 'ball speed\n(log)', C_BEH['ball'])
    elif 'loco_raw' in B and np.isfinite(B['loco_raw']).any(): a.plot(t, B['loco_raw'], color=FAINT, lw=0.45); rowlabel(a, 'ball\n(not used)', MUTED)
    else: a.text(0.5, 0.5, 'no ball readings', transform=a.transAxes, ha='center', va='center', fontsize=5.0, color=MUTED); rowlabel(a, 'ball')
    if task:
        a = ax['lick']; bare(a); a.plot(t, Rc['lick_rate'], color='#7A5C00', lw=0.45); rowlabel(a, 'licks / s\n(%d licks)' % Rc['n_licks'], '#7A5C00')
    a = ax['shift']; sh = B.get('shift')
    if sh is not None and np.isfinite(sh).any():
        a.plot(t, sh, color=C_BEH['shift'], lw=0.45); top_ = max(2.0, float(np.nanpercentile(sh, 99.8))); a.set_ylim(0, top_); a.set_yticks([0, round(top_)]); a.tick_params(axis='y', labelsize=4.4, length=1.5, pad=0.5)
        a.text(-0.032, 0.5, 'image shift\n(px)', transform=a.transAxes, fontsize=5.0, ha='right', va='center', color=C_BEH['shift'])
    else: a.text(0.5, 0.5, 'no registration shifts', transform=a.transAxes, ha='center', va='center', fontsize=5.0, color=MUTED); a.set_yticks([])
    a.spines['top'].set_visible(False); a.set_xlabel('time in recording (s)', fontsize=5.4, labelpad=1); a.tick_params(axis='x', labelsize=5)
    for k, a_ in ax.items():
        if k not in ('stim',): a_.set_xlim(0, dur)


def best_curve(Rc, D, b):
    """axon-behaviour cross-correlation of the average of the best 3 ROIs, computed exactly as the blue curve of the mean (state_signal): (r at the lags, peak r, peak lag s)"""
    d = Rc['state']['xc'][b]; lags = np.asarray(d['lags_s']); m = int(round(np.abs(lags).max() / DT))
    r = xc.xcorr_fft(xc.bandpass(np.asarray(D['best']['mean'], float)), xc.bandpass(np.asarray(Rc['beh'][b], float)), m)[1]
    k = int(np.argmax(np.abs(r))); return r, float(r[k]), float(lags[k])


def zed(v, s=1.0):
    v = smooth_s(v, s); return (v - np.nanmean(v)) / np.nanstd(v)


# ------------------------------------------------------------------ timing of the best lag, in words (lag > 0 = the behaviour comes AFTER the axons, xs_common.xcorr_fft)
VAGUE_S = 3.0                                       # a 95% range wider than this is called vague
EDGE_S = 9.9                                        # largest |r| at the end of the +-10 s window = no peak


def lag_short(lag, p):
    if not p < 0.05: return 'not above chance'
    if abs(lag) > EDGE_S: return 'no peak inside ±10 s'
    if abs(lag) < DT / 2: return 'same time (0 s)'
    return '%s by %.1f s' % ('follows' if lag > 0 else 'leads', abs(lag))


def lag_long(lag, p, r, who):
    """'pupil follows the axons by 1.2 s'"""
    s = lag_short(lag, p)
    if s.startswith(('leads', 'follows')): s = '%s %s the axons by %.1f s' % (who, s.split()[0], abs(lag))
    elif s.startswith('same'): s = '%s and axons at the same time (0 s)' % who
    else: return 'not given (r %s)' % s if not p < 0.05 else s
    return s + (', r negative' if r < 0 else '')


def ci_words(ci):
    """95% range of the lag (block bootstrap of state_signal), as 'x s before / after' the axons"""
    lo, hi = float(ci[0]), float(ci[1]); e = DT / 2
    if not (np.isfinite(lo) and np.isfinite(hi)): return 'too short for a 95% range'
    if lo > e or hi < -e:                                                   # the whole range on one side of zero
        u, v = sorted((abs(lo), abs(hi))); side = 'after' if lo > e else 'before'
        s = '%.1f s %s' % (u, side) if v - u < e else '%.1f to %.1f s %s' % (u, v, side)
    elif lo >= -e and hi <= e: s = '0 s'
    elif lo >= -e: s = '0 to %.1f s after' % hi
    elif hi <= e: s = '0 to %.1f s before' % -lo
    else: s = '%.1f s before to %.1f s after' % (-lo, hi)
    return '95%%: %s%s' % (s, ' (vague)' if hi - lo > VAGUE_S else '')


def best_p(Rc, D, b, d):
    """chance test of the best-3 average, the same one the axon mean gets"""
    return fr.shift_control(dict(Rc, P=np.asarray(D['best']['mean'], float)), b, d)['p']


def overlay_row(fig, H, top, Rc, D, b, lab, letter):
    """does dF/F follow this behaviour?  lag curve | whole session | 3 min zoom.  top = top of the title line; returns nothing"""
    t = Rc['t']; dur = float(t[-1]); z0, z1 = D['zoom']; col = C_BEH[b]
    d = (Rc['state'].get('xc') or {}).get(b); beh = Rc['beh'].get(b); h = 23.0; ax_top = top + 8.2
    text_mm(fig, H, 3, top, letter, fontsize=9, fontweight='bold')
    if d is None or beh is None:
        text_mm(fig, H, TRACE_X, top, '%s: no %s channel in this recording, nothing to compare' % (lab, lab.lower()), fontsize=6.4, fontweight='bold', color=MUTED); return
    a = ax_mm(fig, H, TRACE_X, ax_top, 25, h); null95, p = fr.lag_curve(a, Rc, b, d, 'shift', col)
    r3, pk3, lag3 = best_curve(Rc, D, b); a.plot(d['lags_s'], r3, color=C_BEST, lw=0.8, zorder=4); a.plot([lag3], [pk3], 'o', ms=2.4, mfc=C_BEST, mec='white', mew=0.4, zorder=6)
    a.set_ylim(min(-0.3, np.nanmin(r3) - 0.05), max(0.7, np.nanmax(r3) + 0.08, d['peak_r'] + 0.08))
    a.tick_params(labelsize=4.8); a.set_ylabel('r', fontsize=5.2, labelpad=1); a.set_xlabel('lag (s), behaviour after axons →', fontsize=4.6, labelpad=1)
    if p < 0.05: a.text(0.04, 0.97, 'peak %+.1f s' % d['peak_lag_s'], transform=a.transAxes, fontsize=4.8, va='top', ha='left', color=INK)
    verdict = '' if p < 0.05 else '  (not above chance)'
    text_mm(fig, H, TRACE_X, top, '%s:  peak r with the axon mean %+.2f%s,  with the best 3 ROIs %+.2f   (chance: |r| < %.2f)' % (lab, d['peak_r'], verdict, pk3, null95), fontsize=6.4, fontweight='bold', color=col)
    rng_ = ' (%s)' % ci_words(d.get('lag_ci', (np.nan, np.nan))) if p < 0.05 else ''
    p3 = best_p(Rc, D, b, d); s3 = lag_short(lag3, p3) + (', r negative' if p3 < 0.05 and pk3 < 0 else '')
    text_mm(fig, H, TRACE_X, top + 3.4, 'Best lag, axon mean: %s%s.      Best 3 ROIs: %s.' % (lag_long(d['peak_lag_s'], p, d['peak_r'], lab.lower()), rng_, s3), fontsize=6.0, color=INK)
    sm = OVERLAY_SMOOTH_S if dur > LONG_S else 1.0
    x1, w1 = TRACE_X + 34, 83.0; x2 = x1 + w1 + 7; w2 = TRACE_X + TRACE_W - x2
    # whole recording
    zb, za = zed(beh, sm), zed(Rc['P'], sm)
    both = np.concatenate([zb[np.isfinite(zb)], za[np.isfinite(za)]]); lo, hi = np.percentile(both, [0.3, 99.5])
    a = ax_mm(fig, H, x1, ax_top, w1, h); a.axvspan(z0, z1, color=C_ZOOM, alpha=0.55, lw=0, zorder=0)
    a.plot(t, zb, color=col, lw=0.55); a.plot(t, za, color=C_SIG, lw=0.55, alpha=0.9); a.set_xlim(0, dur); a.set_ylim(lo - 0.1, hi + 0.2)
    a.tick_params(labelsize=4.8); a.set_ylabel('z', fontsize=5.2, labelpad=1); a.set_xlabel('whole recording (s), %g s smoothing  |  %s vs axon mean (blue)' % (sm, lab.lower()), fontsize=4.8, labelpad=1)
    # zoom, 1 s
    zb, za, z3 = zed(beh), zed(Rc['P']), zed(D['best']['mean']); sel = (t >= z0) & (t <= z1)
    a = ax_mm(fig, H, x2, ax_top, w2, h); a.set_facecolor('#FFFBEB')
    a.plot(t[sel], zb[sel], color=col, lw=0.75); a.plot(t[sel], za[sel], color=C_SIG, lw=0.75); a.plot(t[sel], z3[sel], color=C_BEST, lw=0.45, alpha=0.85); a.set_xlim(z0, z1)
    v = np.concatenate([zb[sel], za[sel], z3[sel]]); v = v[np.isfinite(v)]
    if v.size: a.set_ylim(np.percentile(v, 0.3) - 0.1, np.percentile(v, 99.5) + 0.2)
    a.tick_params(labelsize=4.8); a.set_xlabel('zoom, 1 s (+ best 3, black)', fontsize=4.8, labelpad=1)


def lower_curves(fig, H, top, Rc, D):
    """face motion, jaw and ball lag curves (the same drawing as above) and the key"""
    X = Rc['state'].get('xc') or {}; text_mm(fig, H, 3, top, 'd', fontsize=9, fontweight='bold')
    for j, (b, lab, col) in enumerate((('face', 'face motion', C_BEH['face']), ('jaw', 'jaw / chin', fr.C_JAW), ('loco', 'ball speed', C_BEH['ball']))):
        x = TRACE_X + j * 39; d = X.get(b); beh = Rc['beh'].get(b)
        a = ax_mm(fig, H, x, top + 13.0, 30, 20)
        if d is None or beh is None:
            a.text(0.5, 0.5, 'not available' + ('\n(ball not used)' if b == 'loco' else ''), transform=a.transAxes, ha='center', va='center', fontsize=5.2, color=MUTED); a.set_xticks([]); a.set_yticks([])
            text_mm(fig, H, x, top, lab, fontsize=6.0, fontweight='bold', color=col); continue
        null95, p = fr.lag_curve(a, Rc, b, d, 'shift', col); r3, pk3, lag3 = best_curve(Rc, D, b); a.plot(d['lags_s'], r3, color=C_BEST, lw=0.8, zorder=4)
        a.plot([lag3], [pk3], 'o', ms=2.4, mfc=C_BEST, mec='white', mew=0.4, zorder=6)
        a.set_ylim(min(-0.3, np.nanmin(r3) - 0.05), max(0.7, np.nanmax(r3) + 0.08, d['peak_r'] + 0.08)); a.tick_params(labelsize=4.8); a.set_xlabel('lag (s), behaviour after axons →', fontsize=4.6, labelpad=1)
        text_mm(fig, H, x, top, '%s: r %+.2f / %+.2f%s' % (lab, d['peak_r'], pk3, '' if p < 0.05 else ' (n.s.)'), fontsize=6.0, fontweight='bold', color=col)
        p3 = best_p(Rc, D, b, d)
        text_mm(fig, H, x, top + 3.2, 'mean: ' + lag_short(d['peak_lag_s'], p) + (', r < 0' if p < 0.05 and d['peak_r'] < 0 else ''), fontsize=5.4)
        if p < 0.05: text_mm(fig, H, x, top + 6.0, ci_words(d.get('lag_ci', (np.nan, np.nan))), fontsize=4.8, color=MUTED)
        text_mm(fig, H, x, top + 8.6, 'best 3: ' + lag_short(lag3, p3) + (', r < 0' if p3 < 0.05 and pk3 < 0 else ''), fontsize=5.4)
    rg = Rc['state'].get('ridge')
    key = [(C_SIG, 'blue: axon mean'), (C_BEST, 'black: mean of the best 3 ROIs'), (C_NOISE, 'amber: noise-like ROIs'), (C_REJ, 'grey: behaviour shifted in time'), (MUTED, 'dashed: 95% of the highest |r| of a shift'),
           (INK, 'title: peak r mean / best 3')]
    if rg and rg.get('sig'): key.append((INK, 'behaviour explains R² %.2f of the mean' % rg['sig']['full']))
    for i, (col, s) in enumerate(key): text_mm(fig, H, TRACE_X + 3 * 39 - 2, top + 3 + 3.1 * i, s, fontsize=4.8, color=col)


def page1(Rc, D, F, extra, ttl, vmax, Q):
    task = Rc.get('lick_rate') is not None; name = Rc['name']; has_beh = any(k in Rc['beh'] for k in ('face', 'whisk', 'pupil'))
    hdr = max(hdr_mm(F, extra) - 3.5, 20) + (3 if extra and not F else 0); th = traces_height(task)
    mid = 2 * 39 + 4 + 42 if has_beh else 8                       # b, c (overlays) + d (lag curves)
    H = 3 + hdr + 20 + 6 + th + 12 + mid + 46 + 22
    fig = plt.figure(figsize=(W2, H * MM)); fig.set_facecolor('white')
    a = ax_mm(fig, H, 5, 3, PW - 10, hdr); fr.header(a, Rc, F, extra); page_title(a, ttl)
    y = 3 + hdr
    tiles(fig, H, y, Q, name); y += 20 + 6
    text_mm(fig, H, 3, y - 4.5, 'a', fontsize=9, fontweight='bold')
    text_mm(fig, H, TRACE_X, y - 4.3, 'Activity: all ROIs, their mean, and the 3 ROIs with the best signal (same dF/F scale)', fontsize=6.4, fontweight='bold')
    traces(fig, H, y, Rc, D, vmax); y += th + 12
    if has_beh:
        overlay_row(fig, H, y, Rc, D, 'whisk', 'Whisking', 'b'); y += 39
        overlay_row(fig, H, y, Rc, D, 'pupil', 'Pupil', 'c'); y += 39 + 4
        lower_curves(fig, H, y, Rc, D); y += 42
    else:
        text_mm(fig, H, TRACE_X, y, 'No camera behaviour in the aggregated file: nothing to compare the axons with.', fontsize=6.4, fontweight='bold', color=MUTED); y += 8
    # ROI x ROI correlation and the sign of the per-ROI coupling
    text_mm(fig, H, 3, y + 1, 'e' if has_beh else 'b', fontsize=9, fontweight='bold')
    a = ax_mm(fig, H, TRACE_X, y + 6, 30, 30); fr.corr_matrix(fig, a, Rc)
    for j, (b, lab) in enumerate((('face', 'face motion'), ('whisk', 'whisking'))):
        if not (Rc['state'].get('roi') or {}).get(b): continue
        a = ax_mm(fig, H, TRACE_X + 52 + 52 * j, y + 6, 44, 28); fr.roi_sign_hist(a, Rc, b, lab, BEH_COL[b], counts=can_test_rois(Rc)); a.set_xlabel('r at the population lag', fontsize=5.0, labelpad=1)
    b_ = D['best']
    txt = ('a: dF/F = (Fc - F0)/F0, Fc = F - 0.5 Fneu, F0 = running 10th percentile +-60 s, 0.4 s smoothing; signal-like = V3 criterion%s.  Best 3 = highest cross-frame SNR (bumps found on even frames, measured on odd frames, so noise scores 0) among '
           '%d accepted ROIs that rise with the others (r >= 0.2) and do not sit on a control bleb%s; behaviour plays no part in the choice, but picking the highest of many favours luck.'
           % (' (fewer than 3 signal-like ROIs here: all accepted ROIs are used)' if D['sig_fallback'] else '', b_['n_candidates'], ' (%d on a bleb)' % b_['bleb'].sum() if b_['bleb'].sum() else ''))
    if has_beh:
        txt += ('  Bars under a trace: face still%s; whisking on.  Pupil ticks = dilation starts.  Yellow = the zoom stretch (picked from whisking and pupil only).\n'
                'b, c: lag curves on the 1-30 s band-passed traces (blue = mean, black = best 3; grey and dashed = the mean against the behaviour shifted by >= 120 s, a quarter of recordings under 8 min).  Overlays: z-scored, same time axis, no lag shift.\n'
                'Best lag = lag of the largest |r| (0.2 s steps), 95%% range from resampling 60 s blocks; given only where r is above chance.  It is between the calcium signal and the behaviour, so the indicator\'s own delay is in it; stimuli that drive both can set it.\n'
                'e: per-ROI r; if the rejected suite2p ROIs (grey) couple as strongly as the axons, in both directions, movement of the image is likely part of the signal.' % (' (cut %.2f grey levels)' % D['states']['cut'] if D['states'].get('cut') else ''))
    txt += ('\nTiles: grey ticks = all %d recordings, blue dot = this one.  Signal-to-noise as plots/signal_quality; frame noise and image motion from the recordings database; face still = the 60 ms rule of state_trends/quiet_cut.py.' % len(Q))
    footer(fig, txt, H, wrap=196)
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
    O = D['outlines']
    if O is None:
        fig, cell, H = frame(Rc, F, extra, ttl, body_mm=30, foot_mm=10); a = fig.add_subplot(cell); a.axis('off')
        a.text(0.0, 0.9, 'ROI outlines not available: %s' % D.get('outline_error', ''), fontsize=7, va='top', color=MUTED); return fig
    h, w = O['shape']; asp = w / h; wide = asp >= 1.4; sig, noise, neu = D['sig'], D['noise'], D['neuropil']; n = len(sig); best = [int(i) for i in D['best']['rows']]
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
    placed = []
    for k, i in enumerate(best):
        if i < n and acc[i] is not None:
            lines(axA, [acc[i]], 'white', 1.5, 1.0, 6); x, y = roi_label_xy(acc[i]); y, va = y - 1.5, 'bottom'
            if any(abs(x - px_) < 0.07 * w and abs(y - py_) < 0.06 * h for px_, py_ in placed):        # neighbouring ROIs: put this label under its outline
                y, va = max(c[:, 1].max() for c in acc[i]) + 1.5, 'top'
            placed.append((x, y)); axA.text(x, y, 'best %d' % (k + 1), color='white', fontsize=5.0, fontweight='bold', ha='center', va=va, zorder=7, bbox=dict(fc='black', ec='none', alpha=0.7, pad=0.8))
    scale_bar(axA, O); inner(axA, 'a'); axA.set_title('every ROI outline on the mean image (white: best 3)', **tf)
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
    axC.set_title('coupling with %s (r)' % BEH_NAME[beh_c] if r_face is not None else 'coupling: no face / whisking channel', **tf); inner(axC, 'c')
    nu = O['n_unmatched']
    if nu: axC.text(0.99, 0.02, '%d ROI without footprint match' % nu, transform=axC.transAxes, color='white', fontsize=4.4, ha='right', va='bottom')
    # ---- bottom block
    gb = gs[1].subgridspec(1, 4, width_ratios=[1.5, 1.15, 0.9, 1.15], wspace=0.62)
    order = np.asarray(Rc['raster_order']); a = fig.add_subplot(gb[0]); rr = D['roi']['r']; ks = [k for k in ('face', 'whisk', 'pupil') if k in rr]
    plabel(a, 'd', dx=-24, dy=14)
    if not ks: empty(a, 'no behaviour:\nno per-ROI coupling')
    else:
        T = np.stack([rr[k][order] for k in ks], 1)
        im = a.imshow(T, aspect='auto', cmap='RdBu_r', vmin=-1, vmax=1, interpolation='nearest', rasterized=True)
        a.set_xticks(range(len(ks))); a.set_xticklabels([BEH_NAME[k] for k in ks], fontsize=5, rotation=30, ha='left'); a.xaxis.tick_top(); a.tick_params(axis='x', length=0, pad=1)
        step = 1 if n <= 45 else 5 if n <= 120 else 10
        a.set_yticks(np.arange(0, n, step)); a.set_yticklabels([str(order[j] + 1) for j in range(0, n, step)], fontsize=4.6); a.tick_params(axis='y', length=1.5, pad=1)
        for sp in a.spines.values(): sp.set_visible(False)
        s_ = a.inset_axes([1.01, 0, 0.06, 1.0]); s_.imshow(np.array([[to_rgb(cols[row_cls[i]])] for i in order]), aspect='auto', interpolation='nearest'); s_.axis('off')
        a.set_ylabel('ROI number (order of the raster, page 1)', fontsize=5.0, labelpad=1)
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
    evall = [(k, D['events'].get(k)) for k in rd.EVENT_ORDER]; ev = [(k, d) for k, d in evall if d is not None and 'Wp' in d]; miss = [(k, d) for k, d in evall if d is None or 'Wp' not in d]
    def why(k, d):
        if d is None: return '%s: no channel' % EV_TITLE[k].replace('\n', ' ')
        return '%s: %d (of %d detected)' % (EV_TITLE[k].replace('\n', ' '), d['n'], d['n_det'])
    if not ev:
        fig, cell, H = frame(Rc, F, extra, ttl, body_mm=40, foot_mm=10); a = fig.add_subplot(cell); a.axis('off')
        a.text(0.0, 0.9, 'No behavioural events to average (3 are needed):\n' + '\n'.join(why(k, d) for k, d in miss), fontsize=7, va='top', color=MUTED); return fig
    fig, cell, H = frame(Rc, F, extra, ttl, body_mm=216, foot_mm=36)
    ncol = 5; sig = D['sig']
    g = cell.subgridspec(6, ncol, height_ratios=[3.6, 1.6, 1.7, 1.3, 3.3, 1.6], hspace=0.26, wspace=0.30); last_im = {}
    for j in range(ncol):
        if j >= len(ev):
            blank = [fig.add_subplot(g[r, j]) for r in range(6)]
            for a in blank: a.axis('off')
            if j == len(ev) and miss:
                blank[0].text(0.0, 1.0, 'fewer than 3 usable:\n' + '\n'.join(why(k, d) for k, d in miss), transform=blank[0].transAxes, fontsize=5.0, color=MUTED, va='top')
            continue
        k, d = ev[j]; lags = d['lags']; axs = [fig.add_subplot(g[r, j]) for r in range(6)]
        axs[0].set_title('%s\nn = %d of %d detected' % (EV_TITLE[k], d['n'], d['n_det']), fontsize=6.0, loc='left', fontweight='bold', pad=2)
        Wp = d['Wp'].astype(np.float32); im = heat(axs[0], Wp, lags, NORM_EV); last_im['ax'] = im; axs[0].tick_params(labelbottom=False); axs[0].set_ylabel('event (time order)' if j == 0 else '', fontsize=5.2, labelpad=1)
        tk = d['trig']; Wb = d['Wb'].get(tk)
        if Wb is not None: im2 = heat(axs[1], Wb.astype(np.float32), lags, NORM_BEH, CMAP_BEH); last_im['beh'] = im2
        else: empty(axs[1], 'no %s trace' % BEH_NAME[tk])
        axs[1].tick_params(labelbottom=False); axs[1].set_ylabel(('%s (z)' % BEH_NAME[tk]) if Wb is not None else '', fontsize=5.0, labelpad=1)
        a = axs[2]; m, s = d['mean'], d['sem']; nb = d['null_band']
        a.fill_between(lags, nb[0], nb[1], color=C_REJ, alpha=0.30, lw=0); a.fill_between(lags, m - s, m + s, color=C_SIG, alpha=0.28, lw=0); a.plot(lags, m, color=C_SIG, lw=1.2)
        a.axvspan(d['resp'][0], d['resp'][1], color=C_ZOOM, alpha=0.35, lw=0, zorder=0)
        a.axvline(0, color=INK, lw=0.5, ls='--'); a.axhline(0, color=MUTED, lw=0.4); a.tick_params(labelbottom=False, labelsize=5)
        a.text(0.02, 0.97, 'z %+.1f (p %s)' % (d['Rz'], ('< 0.01' if d['p'] < 0.01 else '%.2f' % d['p'])), transform=a.transAxes, fontsize=4.9, va='top', ha='left')
        if j == 0: a.set_ylabel('axon mean dF/F\n(+- SEM, grey = null)', fontsize=5.0, labelpad=1)
        a = axs[3]
        for b_, v in d['beh_mean'].items(): a.plot(lags, v, color=BEH_COL[b_], lw=0.9, label=BEH_NAME[b_])
        a.axvline(0, color=INK, lw=0.5, ls='--'); a.axhline(0, color=MUTED, lw=0.4); a.tick_params(labelsize=5)
        if j == 0: a.set_ylabel('behaviour (z)', fontsize=5.0, labelpad=1); a.legend(frameon=False, fontsize=4.2, loc='upper left', handlelength=0.9, borderpad=0.05, labelspacing=0.1)
        a.set_xlabel('time from start (s)', fontsize=5.0, labelpad=1)
        a = axs[4]; M = d['roi_avg'].astype(np.float32); resp = np.nanmean(M[:, (lags >= d['resp'][0]) & (lags <= d['resp'][1])], 1); o = np.argsort(-np.nan_to_num(resp, nan=-9)); im3 = heat(a, M[o], lags, NORM_ROI_EV); last_im['roi'] = im3
        class_strip(a, sig[o]); a.tick_params(labelbottom=False); a.set_ylabel('ROI (sorted)' if j == 0 else '', fontsize=5.0, labelpad=1)
        a.text(0.985, 0.03, '%d / %d ROIs > 0' % ((resp > 0).sum(), np.isfinite(resp).sum()), transform=a.transAxes, ha='right', va='bottom', fontsize=4.4, bbox=dict(fc='white', ec='none', alpha=0.75, pad=0.6))
        a = axs[5]; te = d['t_ev'] / 60; Re = d['R_events']; lo, hi = d['null95']
        a.axhspan(lo, hi, color=C_REJ, alpha=0.25, lw=0); a.plot(te, Re, '.', ms=2.6 if d['n'] < 200 else 1.6, color=C_SIG, alpha=0.7 if d['n'] < 200 else 0.35, mew=0); a.axhline(0, color=MUTED, lw=0.4); a.axhline(d['R'], color=INK, lw=0.8)
        a.set_xlabel('event time in recording (min)', fontsize=4.8, labelpad=1); a.tick_params(labelsize=5)
        if j == 0: a.set_ylabel('response per event (dF/F)', fontsize=4.8, labelpad=1)
        for r in (0, 1, 2, 3, 4): axs[r].set_xlim(lags[0], lags[-1])
    items = [(last_im[k_], lab, tks) for k_, lab, tks in (('ax', 'dF/F (axon mean)', [-1, 0, 1]), ('beh', 'triggering behaviour (z)', [-2, 0, 2]), ('roi', 'ROI dF/F', [-0.6, 0, 0.6])) if k_ in last_im]
    cbars(fig, H, items, y_mm=20.0)
    footer(fig, 'Rows: a = every single event (chronological, first on top; axon mean of the signal-like ROIs, own baseline subtracted).  b = the behaviour that defines the event.  c = mean +- SEM (blue) and the 95% band of the same onsets circularly shifted by a random offset (grey); yellow = response window.  '
                'd = all behaviours (z).  e = every ROI averaged over the events (class strip: blue signal-like, amber other; sorted by the response).  f = response of every event against its time in the recording; black = mean, grey = 95% of the null of the mean.\n'
                'Face movement start = whisker-pad motion at or above the still cut-off for >= 1 s after >= 1 s still (60 ms rule); whisking start = the same with whisking on; baseline -3..-1 s, response 0..2 s.  Pupil dilation = rise >= 5 % of the 99.5th percentile diameter, >= 0.5 s; baseline -3..-2 s, response 0..2 s.  '
                'Saccade = eye displacement > max(4 deg, 8 MAD) in 100 ms; baseline -1..-0.2 s, response 0.2..1.4 s; only without a stimulus from 12 s before to 3 s after.  Locomotion = ball crosses 30 mm/s after 5 s rest; baseline -8..-3 s, response 0..5 s.  Other events: not within 2 s before to 6 s after a stimulus.', H, wrap=196)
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


# ------------------------------------------------------------------ overview sheet: every recording side by side
OV_W, OV_H, OV_PER = 297.0, 210.0, 20


def peak_r(Rc, D, b):
    d = (Rc['state'].get('xc') or {}).get(b)
    if d is None: return np.nan, np.nan
    return float(d['peak_r']), best_curve(Rc, D, b)[1]


def overview_rows(names, Rs, allF, Q):
    rows = []
    for n in names:
        D = pickle.load(open(os.path.join(rd.CACHE_, n + '.pkl'), 'rb')); Rc = Rs[n]; q = Q[n]
        r = dict(name=n, group=Rc['meta']['group'], codec=Rc['meta']['codec'], flags=allF[n], q=q, r={b: peak_r(Rc, D, b) for b in ('face', 'whisk', 'pupil')},
                 t=Rc['t'], P=smooth_s(Rc['P'], 1.0), best=smooth_s(D['best']['dff'][0], 1.0) if len(D['best']['dff']) else None, best_row=int(D['best']['rows'][0]) + 1 if len(D['best']['rows']) else None,
                 fallback=D['sig_fallback'])
        rows.append(r)
    rows.sort(key=lambda r: -np.nan_to_num(r['q']['snr_best10'], nan=-1.0))
    return rows


def typed_verdicts(path):
    """{session: your_verdict} of an earlier quality_overview.csv (also when a spreadsheet saved it with ';' or in the Windows code page)"""
    if not os.path.exists(path): return {}
    raw = open(path, 'rb').read()
    try: txt = raw.decode('utf-8-sig')
    except UnicodeDecodeError: txt = raw.decode('cp1252', errors='replace')
    lines = txt.splitlines()
    if not lines: return {}
    delim = ';' if lines[0].count(';') > lines[0].count(',') else ','
    return {r['session']: r['your_verdict'] for r in csv.DictReader(lines, delimiter=delim) if r.get('session') and (r.get('your_verdict') or '').strip()}


def overview_sheet(rows, outdir):
    cols = [('#', 7), ('recording', 50), ('SNR, 10 best ROIs', 27), ('SNR\nmedian', 11), ('signal-like\n/ ROIs', 14), ('noise\n(%)', 10), ('motion\n(px)', 11), ('face\nstill %', 10), ('min', 9),
            ('peak r: mean / best 3', 40), ('mean dF/F, whole recording', 49), ('best ROI, whole recording', 49)]
    npage = int(np.ceil(len(rows) / OV_PER)); files = []; vmax = max(r['q']['snr_best10'] for r in rows if np.isfinite(r['q']['snr_best10']))
    pdf = PdfPages(os.path.join(outdir, 'quality_overview.pdf'))
    for pg in range(npage):
        fig = plt.figure(figsize=(OV_W * MM, OV_H * MM)); fig.set_facecolor('white')
        def tx(x, y, s, **kw):
            kw.setdefault('fontsize', 5.6); kw.setdefault('va', 'center'); kw.setdefault('color', INK); fig.text(x / OV_W, 1 - y / OV_H, s, **kw)
        tx(5, 7, 'Recording quality at a glance: all %d aggregated recordings, sorted by signal-to-noise of the 10 best ROIs   (page %d of %d)' % (len(rows), pg + 1, npage), fontsize=10, fontweight='bold')
        x = 5.0; xs = []
        for lab, w in cols:
            xs.append((x, w)); tx(x, 16, lab, fontsize=5.4, color=MUTED, linespacing=1.2); x += w
        for i, lab in enumerate(('face', 'whisking', 'pupil')): tx(xs[9][0] + 13.3 * i, 19.2, lab, fontsize=5.0, color=MUTED)
        rh = 8.7; y0 = 22.0
        for j, r in enumerate(rows[pg * OV_PER:(pg + 1) * OV_PER]):
            rank = pg * OV_PER + j + 1; y = y0 + j * rh + rh / 2; q = r['q']
            if j % 2: fig.add_artist(Rectangle((3 / OV_W, 1 - (y + rh / 2) / OV_H), (OV_W - 6) / OV_W, rh / OV_H, transform=fig.transFigure, fc='#F5F6F8', ec='none', zorder=-1))
            tx(xs[0][0], y, '%d' % rank, color=MUTED)
            tx(xs[1][0], y - 2.0, '%s   %s%s' % (short(r['name']), GROUP_SHORT.get(r['group'], 'corridor'), '' if r['codec'] == 'mpeg4' else ' · H.264'), fontsize=5.8, fontweight='bold')
            ex = [f['code'] for f in r['flags'] if f['sev'] == 'EXCL']; wa = [f['code'] for f in r['flags'] if f['sev'] == 'WARN']
            def clip(codes, n=3): return ', '.join(codes[:n]) + (' +%d' % (len(codes) - n) if len(codes) > n else '')
            if ex: tx(xs[1][0], y + 0.9, '■ ' + clip(ex), fontsize=4.4, color=fr.C_ALERT)
            if wa: tx(xs[1][0], y + 3.0, '▲ ' + clip(wa), fontsize=4.4, color=fr.C_WARN)
            bx, bw = xs[2]; v = q['snr_best10']
            if np.isfinite(v):
                L = (bw - 9) * max(v, 0) / vmax
                fig.add_artist(Rectangle((bx / OV_W, 1 - (y + 1.4) / OV_H), L / OV_W, 2.8 / OV_H, transform=fig.transFigure, fc=C_SIG, ec='none'))
                tx(bx + L + 1, y, '%.1f' % v, fontsize=5.6)
            f1 = lambda v, fm: '-' if not np.isfinite(v) else fm % v
            tx(xs[3][0], y, f1(q['snr_median'], '%.1f')); tx(xs[4][0], y, '%d / %d%s' % (q['n_sig'], q['n_roi'], ' *' if r['fallback'] else ''))
            tx(xs[5][0], y, f1(q['noise_pct'], '%.1f')); tx(xs[6][0], y, f1(q['motion_px'], '%.2f')); tx(xs[7][0], y, f1(q['face_still_pct'], '%.0f')); tx(xs[8][0], y, f1(q['minutes'], '%.0f'))
            for i, b in enumerate(('face', 'whisk', 'pupil')):
                m, s = r['r'][b]; tx(xs[9][0] + 13.3 * i, y, '-' if not np.isfinite(m) else ('%.2f/%.2f' % (m, s)).replace('0.', '.'), fontsize=5.2)
            for (x_, w_), key, col in ((xs[10], 'P', C_SIG), (xs[11], 'best', C_BEST)):
                a = fig.add_axes([x_ / OV_W, 1 - (y + rh / 2 - 0.3) / OV_H, (w_ - 2) / OV_W, (rh - 0.6) / OV_H]); a.axis('off'); a.patch.set_alpha(0)
                if r[key] is None: continue
                a.plot(r['t'], np.clip(r[key], -0.3, 2.0), color=col, lw=0.3); a.set_xlim(0, r['t'][-1]); a.set_ylim(-0.3, 2.0)
        y_end = y0 + OV_PER * rh + 3
        x_, w_ = xs[11]; bar = (rh - 0.6) / 2.3; fig.add_artist(Line2D([(x_ + w_ - 1) / OV_W] * 2, [1 - (y_end + 4.4) / OV_H, 1 - (y_end + 4.4 - bar) / OV_H], color=INK, lw=1.2, transform=fig.transFigure))
        tx(x_ + w_ - 3, y_end + 3.4, 'upright bar = 1 dF/F (one scale for all; clipped at 2)', ha='right', fontsize=5.0, color=MUTED)
        tx(5, y_end, 'SNR = height of a typical bump / frame noise, bumps found on even frames and measured on odd frames (pure noise = 0); from plots/signal_quality.  noise / motion: recordings database.  face still: 60 ms rule.  peak r: 1-30 s band-passed, mean of the signal-like ROIs / mean of the 3 best ROIs.', fontsize=5.0, color=MUTED)
        tx(5, y_end + 3.4, '■ the automatic rule would probably exclude it, ▲ caveat (codes of rb24_recordings/flags.py; the full text is on the recording\'s own pages).  * fewer than 3 signal-like ROIs: the mean is of all accepted ROIs.  No automatic verdict: the judgement is yours.', fontsize=5.0, color=MUTED)
        f = os.path.join(outdir, 'quality_overview_page%d.png' % (pg + 1)); fig.savefig(f, dpi=200, facecolor='white'); pdf.savefig(fig, facecolor='white'); plt.close(fig); files.append(f)
    pdf.close()
    kept = typed_verdicts(os.path.join(outdir, 'quality_overview.csv'))                 # what you typed into your_verdict survives a rebuild
    with open(os.path.join(outdir, 'quality_overview.csv'), 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh)
        w.writerow(['rank', 'session', 'group', 'codec', 'snr_best10', 'snr_median_roi', 'n_signal_like', 'n_accepted', 'frame_noise_pct', 'image_motion_px', 'face_still_pct', 'whisk_on_pct', 'minutes', 'best_roi_row',
                    'r_face_mean', 'r_face_best3', 'r_whisk_mean', 'r_whisk_best3', 'r_pupil_mean', 'r_pupil_best3', 'flags_exclude', 'flags_caveat', 'your_verdict'])
        for i, r in enumerate(rows):
            q = r['q']; g = lambda v, nd=2: '' if v is None or not np.isfinite(v) else round(float(v), nd)
            w.writerow([i + 1, r['name'], r['group'], r['codec'], g(q['snr_best10']), g(q['snr_median']), q['n_sig'], q['n_roi'], g(q['noise_pct']), g(q['motion_px']), g(q['face_still_pct'], 1), g(q['whisk_on_pct'], 1), g(q['minutes'], 1), r['best_row'],
                        g(r['r']['face'][0], 3), g(r['r']['face'][1], 3), g(r['r']['whisk'][0], 3), g(r['r']['whisk'][1], 3), g(r['r']['pupil'][0], 3), g(r['r']['pupil'][1], 3),
                        ';'.join(f['code'] for f in r['flags'] if f['sev'] == 'EXCL'), ';'.join(f['code'] for f in r['flags'] if f['sev'] == 'WARN'), kept.get(r['name'], '')])
    return files


# ------------------------------------------------------------------ driver
PAGES = {'quality': 'quality, best ROIs, behaviour', 'outlines': 'FOV, ROI outlines, heterogeneity', 'events': 'behavioural events, single events', 'stimuli': 'stimuli, single trials', 'lick': 'lick categories, single events'}


def build_recording(name, Rc, F, vmax, D, L, sel, outroot, Q, only_page1=False):
    task = Rc['meta']['group'].startswith('lick'); extra = make_extra(Rc, L, sel); tag = tagof(name); d = os.path.join(outroot, tag); os.makedirs(d, exist_ok=True)
    plist = [('quality', lambda t: page1(Rc, D, F, extra, t, vmax, Q)), ('outlines', lambda t: page2(Rc, D, F, extra, t)), ('events', lambda t: page3(Rc, D, F, extra, t)), ('stimuli', lambda t: page4(Rc, D, F, extra, t))]
    if task: plist.append(('lick', lambda t: page5(Rc, D, L, sel, F, extra, t)))
    total = len(plist)
    if only_page1: plist = plist[:1]
    pdf = None if only_page1 else PdfPages(os.path.join(outroot, tag + '.pdf')); files = []
    for i, (key, fn) in enumerate(plist):
        title = '%d / %d  %s' % (i + 1, total, PAGES[key]); fig = fn(title)
        f = os.path.join(d, '%d_%s.png' % (i + 1, key)); fig.savefig(f, dpi=200, facecolor='white')
        if pdf is not None: pdf.savefig(fig, facecolor='white')
        plt.close(fig); files.append(f)
    if pdf is not None: pdf.close()
    return files


def write_index(names, Rs, allF, made, Q):
    """INDEX.md: one row per recording with links to its pages, counts and flags"""
    rows = []
    for n in sorted(names, key=lambda n: -np.nan_to_num(Q[n]['snr_best10'], nan=-1.0)):
        if n not in made: continue
        D = pickle.load(open(os.path.join(rd.CACHE_, n + '.pkl'), 'rb')); tag = tagof(n); m = Rs[n]['meta']; q = Q[n]
        ev = ', '.join('%s %d' % (k.replace('_start', '').replace('_dilation', '').replace('_onset', ''), D['events'][k]['n']) for k in rd.EVENT_ORDER if k in D['events'] and 'Wp' in D['events'][k]) or 'none'
        st = ', '.join('%s %d' % (k, D['stim'][k]['n']) for k in STIM_ORDER if k in D['stim']) or 'none'
        fl_ = ', '.join('%s:%s' % (f['sev'][0], f['code']) for f in allF[n] if f['sev'] != 'INFO') or '-'
        links = ' '.join('[%s](%s/%s)' % (os.path.basename(f).split('_')[0], tag, os.path.basename(f)) for f in made[n])
        rows.append('| %s | %.1f | %d / %d | %s | %s | %s | %s | %s | [pdf](%s.pdf) %s |' % (tag, q['snr_best10'], q['n_sig'], q['n_roi'], m['group'], m['codec'], ev, st, fl_, tag, links))
    hdr = ('# First-look figure set, one folder per aggregated recording (%s)\n\n' % __import__('datetime').date.today().isoformat() +
           'Start with [quality_overview.pdf](quality_overview.pdf) (all recordings side by side; [csv](quality_overview.csv) has an empty `your_verdict` column).  '
           'Rows below are sorted by signal-to-noise of the 10 best ROIs.  Pages: 1 quality (best ROIs, behaviour overlays), 2 FOV + ROI outlines, 3 behavioural events, 4 stimuli, 5 lick categories.  '
           'Definitions: [README.md](README.md).\n\n'
           '| recording | SNR | signal-like / ROIs | group | codec | behavioural events used (n) | stimulus trials (n) | flags | pages |\n|---|---|---|---|---|---|---|---|---|\n')
    open(os.path.join(OUTDIR, 'INDEX.md'), 'w', encoding='utf-8').write(hdr + '\n'.join(rows) + '\n')


def context(names):
    """quality numbers of every recording with a data cache (each page 1 shows where the recording sits among them)"""
    Q = {}
    for n in names:
        f = os.path.join(rd.CACHE_, n + '.pkl')
        if not os.path.exists(f): continue
        D = pickle.load(open(f, 'rb'))
        if D.get('error'): continue
        Q[n] = dict(D['quality'], n_sig=0 if D['sig_fallback'] else int(D['sig'].sum()), n_roi=int(D['n_roi']))
    return Q


def extra_flags(name, Rc):
    """caveats that matter for judging a recording and are not in rb24_recordings/flags.py"""
    out = []
    if name.startswith('AnimalRB23') and 'whisk' in Rc['beh']:
        out.append(dict(sev='WARN', code='rb23_whisking', text='RB23: the whisking index is not interpretable (on almost all the time, PIPELINE.md A1): do not judge coupling to whisking'))
    return out


def can_test_rois(Rc):
    """the single-ROI test of state_signal compares against time shifts >= 120 s either way and needs about 100 of them to reach p < 0.01"""
    return len(Rc['t']) - 2 * int(round(ROI_TEST_SEP_S / DT)) >= 100


def all_flags(Rs):
    allF = fl.compute_flags(Rs); order = {'EXCL': 0, 'WARN': 1, 'INFO': 2}
    for n, Rc in Rs.items():
        keep = [f for f in allF[n] if can_test_rois(Rc) or f['code'] != 'outlier_frac_pos_face']      # where the test cannot run, "0 ROIs coupled" is not a result
        allF[n] = sorted(keep + extra_flags(n, Rc), key=lambda f: order[f['sev']])
    return allF


if __name__ == '__main__':
    import warnings; warnings.filterwarnings('ignore', category=RuntimeWarning)
    args = [a for a in sys.argv[1:] if not a.startswith('--')]; only1 = '--page1' in sys.argv
    Rs = fr.load_all(); allF = all_flags(Rs); every = [n for n in rd.all_sessions() if n in Rs]; vmax = fr.common_vmax([Rs[n] for n in every]); Q = context(every)
    sys.path.insert(0, os.path.join(rd.AX_, 'lick_classes')); import select_lick as sl
    Ls = {n: fr.load_lick(n) for n in every if Rs[n]['meta']['group'].startswith('lick')}; Sel = sl.select({n: L for n, L in Ls.items() if L is not None})
    names = [('Animal' + a if not a.startswith('Animal') else a) for a in args] or every; made = {}; failed = []
    for n in names:
        if n not in Q: print('no data cache (run rec_data.py)', n); failed.append(n); continue
        D = pickle.load(open(os.path.join(rd.CACHE_, n + '.pkl'), 'rb'))
        try: made[n] = build_recording(n, Rs[n], allF[n], vmax, D, Ls.get(n), Sel.get(n), OUTDIR, Q, only1); print('pages', n, len(made[n]), flush=True)
        except Exception as e:
            import traceback; traceback.print_exc(); failed.append(n); print('FAILED', n, e, flush=True); plt.close('all')
    if not args:
        ov = overview_sheet(overview_rows(sorted(Q), Rs, allF, Q), OUTDIR); print('overview pages', len(ov))
        if not only1:
            write_index(every, Rs, allF, made, Q)
            from PIL import Image
            ims = []
            for f in ov + [f for n in sorted(made) for f in made[n]]:
                im = Image.open(f).convert('RGB'); ims.append(im.resize((1300, int(im.height * 1300 / im.width)), Image.LANCZOS))
            if ims: ims[0].save(os.path.join(OUTDIR, 'all_recordings.pdf'), save_all=True, append_images=ims[1:], resolution=120, quality=82); print('combined pdf', len(ims), 'pages')
    print('FIG_DONE', 'failed:', failed)
