"""Stage 1 figures: image brightness, axon brightness, scorecard  (axon analysis/same_field_days)

    miniforge3\\envs\\suite2p_venv\\python.exe -B figs_stage1.py [set ...]      (needs match.py and brightness.py to have run)
A difference counts as real only if it is larger than the spread between the 5-min windows of the recordings (2 x pooled SD) AND at least 5 % of the
reference value (the rule of brightness_qc/compare_pair.py).  Every panel title states its answer.
"""
import os, sys, math, pickle, csv, argparse
import numpy as np
from scipy import ndimage as ndi
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
import sets as SS, match as mt

INK, INK2, GRID_C = '#0b0b0b', '#52514e', '#d8d7d0'
BLUE, ORANGE = '#2a78d6', '#eb6834'
DIV = LinearSegmentedColormap.from_list('bgr', ['#104281', '#2a78d6', '#e8e7e2', '#e34948', '#8f1d1d'])
plt.rcParams.update({'font.size': 9, 'axes.titlesize': 9.5, 'axes.titleweight': 'bold', 'axes.edgecolor': INK2, 'axes.labelcolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2,
                     'axes.spines.top': False, 'axes.spines.right': False, 'savefig.dpi': 130})
FG = mt.FG


def compare(va, vb):
    """medians of two window series; 'differs' only if |diff| > 2 x pooled SD of the windows AND > 5 % of the first value"""
    va = np.asarray(va, float); vb = np.asarray(vb, float); va = va[np.isfinite(va)]; vb = vb[np.isfinite(vb)]
    if len(va) == 0 or len(vb) == 0: return dict(a=float('nan'), b=float('nan'), ratio=float('nan'), spread=float('nan'), differs=False)
    a, b = float(np.median(va)), float(np.median(vb)); dof = max(len(va) + len(vb) - 2, 1)
    sp = math.sqrt((np.sum((va - va.mean()) ** 2) + np.sum((vb - vb.mean()) ** 2)) / dof)
    return dict(a=a, b=b, ratio=b / a if a else float('nan'), spread=sp, differs=bool(abs(b - a) > 2 * sp and abs(b - a) > 0.05 * abs(a)))


def pct(r): return '%+.0f %%' % (100 * (r - 1))


def short(label): return label


def load(key):
    R = mt.load_set(key); S1 = pickle.load(open(os.path.join(SS.CACHE, key + '_stage1.pkl'), 'rb'))
    return R, S1['IM'], S1['AX'], S1['SP']


# ------------------------------------------------------------------------------------------------ rows of the scorecard
def rows(R, IM, AX):
    """list of (group, name, unit, per-recording dict(value, series, fmt)); value = median over the recording, series = per 5-min window"""
    names, ref = R['names'], R['ref']; out = []
    rec = IM['rec']
    def add(group, name, getter, fmt='%.3f', ratio=True):
        out.append(dict(group=group, name=name, vals={n: getter(n) for n in names}, fmt=fmt, ratio=ratio))
    add('SETTINGS', 'laser power (%)', lambda n: (rec[n]['laser'], None), '%.0f', False)
    add('SETTINGS', 'zoom', lambda n: (rec[n]['zoom'], None), '%.1f', False)
    add('SETTINGS', 'detector gain (counts / photon)', lambda n: (rec[n]['gain'], None), '%.0f', False)
    add('IMAGE', 'field brightness (photons / pixel)', lambda n: (rec[n]['field'], rec[n]['win_field']))
    add('IMAGE', '  ... first 20 min of the recording', lambda n: (float(np.median(rec[n]['win_field'][:4])), rec[n]['win_field'][:4]))
    add('IMAGE', '  ... last 20 min of the recording', lambda n: (float(np.median(rec[n]['win_field'][-4:])), rec[n]['win_field'][-4:]))
    add('IMAGE', 'background brightness (photons / pixel)', lambda n: (rec[n]['background'], rec[n]['win_background']))
    if not np.all(np.isnan([rec[n]['blob'] for n in names])):
        add('IMAGE', 'bright blob peak (photons / pixel)', lambda n: (rec[n]['blob'], rec[n]['win_blob']), '%.2f')
    add('IMAGE', 'vessel-scale contrast', lambda n: (rec[n]['vessel'], rec[n]['win_vessel']))
    add('IMAGE', 'fine-detail (axon-scale) contrast', lambda n: (rec[n]['fine'], rec[n]['win_fine']))
    add('IMAGE', 'image similarity to reference (tile r)', lambda n: (rec[n]['tile_r'], None), '%.2f', False)
    def ax(key, wkey=None):
        wkey = wkey or key
        def g(n):
            x = AX[n]; return float(np.nanmedian(x[key])), np.nanmedian(x['win'][wkey], axis=0)
        return g
    add('AXONS', 'ROI brightness (photons / pixel)', ax('F'), '%.2f')
    def ax_part(sl):
        def g(n):
            w = np.nanmedian(AX[n]['win']['F'], axis=0)[sl]; return float(np.median(w)), w
        return g
    add('AXONS', '  ... first 20 min of the recording', ax_part(slice(0, 4)), '%.2f')
    add('AXONS', '  ... last 20 min of the recording', ax_part(slice(-4, None)), '%.2f')
    add('AXONS', 'surround brightness (photons / pixel)', ax('Fneu', 'F'), '%.2f')
    add('AXONS', 'contrast to surround', ax('contrast'), '%.2f')
    add('AXONS', 'baseline after neuropil (photons / pixel)', ax('F0'), '%.2f')
    add('AXONS', 'frame noise (photons / pixel)', ax('noise'), '%.3f')
    add('AXONS', 'noise / brightness', ax('noise_rel'), '%.3f')
    return [r for r in out if r]


def scorecard_table(R, IM, AX):
    names, ref = R['names'], R['ref']; table = []
    for r in rows(R, IM, AX):
        cells = {}
        for n in names:
            v, s = r['vals'][n]
            c = dict(value=v, ratio=float('nan'), differs=False)
            if r['ratio'] and n != ref and s is not None:
                cmp_ = compare(r['vals'][ref][1], s); c.update(ratio=cmp_['ratio'] if np.isfinite(cmp_['ratio']) else v / r['vals'][ref][0], differs=cmp_['differs'])
            elif r['ratio'] and n != ref: c.update(ratio=v / r['vals'][ref][0])
            cells[n] = c
        table.append(dict(r, cells=cells))
    return table


def fig_scorecard(R, IM, AX):
    names, ref = R['names'], R['ref']; T = scorecard_table(R, IM, AX); labs = [SS.label(n) for n in names]
    nrow = len(T); fig, ax = plt.subplots(figsize=(1.9 * len(names) + 3.6, 0.5 * nrow + 2.6))
    ax.set_xlim(0, len(names)); ax.set_ylim(nrow + 1, 0); ax.axis('off')
    ncols = len(names); y = 1; last = None; norm = Normalize(-0.6, 0.6)
    flagged = []
    for k, r in enumerate(T):
        if r['group'] != last:
            ax.text(-0.02, y + 0.15, r['group'] + (' (%d ROIs on %d fibres)' % (len(R['axons']), len({a['fibre'] for a in R['axons']})) if r['group'] == 'AXONS' else ''), ha='right', va='center', fontsize=9, fontweight='bold', color=INK, transform=ax.transData)
            last = r['group']
        ax.text(-0.02, y + 0.58, r['name'], ha='right', va='center', fontsize=8.5, color=INK2)
        for j, n in enumerate(names):
            c = r['cells'][n]; face = 'white'
            if c['differs'] and np.isfinite(c['ratio']) and c['ratio'] > 0: face = DIV(0.5 + 0.5 * np.clip(math.log2(c['ratio']) / 0.6, -1, 1))
            ax.add_patch(plt.Rectangle((j + 0.02, y + 0.04), 0.96, 0.9, facecolor=face, edgecolor=GRID_C, linewidth=0.8))
            t1 = r['fmt'] % c['value'] if np.isfinite(c['value']) else '-'
            if r['ratio'] and n != ref and np.isfinite(c['ratio']):
                ax.text(j + 0.5, y + 0.34, t1, ha='center', va='center', fontsize=9, color=INK)
                ax.text(j + 0.5, y + 0.72, '%s%s' % (pct(c['ratio']), ' *' if c['differs'] else ''), ha='center', va='center', fontsize=8, color=INK2, fontweight='bold' if c['differs'] else 'normal')
                if c['differs'] and r['group'] in ('IMAGE', 'AXONS'): flagged.append((r['name'], SS.label(n), c['ratio']))
            else:
                ax.text(j + 0.5, y + 0.5, t1, ha='center', va='center', fontsize=9, color=INK)
        y += 1
    for j, n in enumerate(names):
        info = SS.info(n)
        ax.text(j + 0.5, 0.12, '%s%s' % (labs[j], '\nreference' if n == ref else ('\n(extra)' if n in SS.SETS[R['key']]['extra'] else '')), ha='center', va='center', fontsize=9, fontweight='bold', color=INK)
        ax.text(j + 0.5, 0.78, '%.0f min, %s' % (info['minutes'], info['task'] or '-'), ha='center', va='center', fontsize=7, color=INK2)
    n_ci = sum(1 for r in T if r['group'] in ('IMAGE', 'AXONS') and r['ratio'])
    n_cmp = n_ci * (len(names) - 1)
    fl = sorted(flagged, key=lambda f: -abs(math.log(f[2])))[:3]
    sub = '; '.join('%s %s: %s' % (a, b, pct(c)) for a, b, c in fl) if fl else 'nothing beyond the spread of single recordings'
    fig.suptitle('%s: %d of %d image and axon comparisons with the reference differ beyond within-recording spread' % (R['title'], len(flagged), n_cmp), fontsize=11, fontweight='bold', color=INK, x=0.02, ha='left', y=0.985)
    fig.text(0.02, 0.945 if nrow > 8 else 0.9, 'largest: %s.   * = beyond 2 x the spread of 5-min windows and 5 %%; second number = ratio to %s; red higher, blue lower.' % (sub, SS.label(ref)), fontsize=8.5, color=INK2, ha='left')
    fig.subplots_adjust(left=0.30, right=0.99, top=0.9 if nrow > 8 else 0.8, bottom=0.02)
    p = os.path.join(SS.OUT, R['key'], 'scorecard_stage1.png'); fig.savefig(p); plt.close(fig); print('written', p)
    with open(os.path.join(SS.OUT, R['key'], 'scorecard_stage1.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['group', 'measure'] + [x for n in names for x in (SS.label(n) + ' value', SS.label(n) + ' ratio to ref', SS.label(n) + ' beyond spread')])
        for r in T:
            w.writerow([r['group'], r['name']] + [x for n in names for x in (('%.4g' % r['cells'][n]['value']), ('%.3f' % r['cells'][n]['ratio']) if np.isfinite(r['cells'][n]['ratio']) else '', 'yes' if r['cells'][n]['differs'] else '')])
    return T


# ------------------------------------------------------------------------------------------------ image figure
def smooth_nan(a, s):
    v = np.isfinite(a); z = np.where(v, a, 0.0)
    return ndi.gaussian_filter(z, s) / np.maximum(ndi.gaussian_filter(v.astype(float), s), 1e-6), v


def fig_image(R, IM, AX):
    names, ref = R['names'], R['ref']; n = len(names); y0, y1, x0, x1 = IM['box']; rec = IM['rec']
    w = 4.4; h = w * (y1 - y0) / (x1 - x0)
    fig = plt.figure(figsize=(max(w * n, 14), 2 * (h + 0.7) + 3.4))
    gs = fig.add_gridspec(3, 1, height_ratios=[h + 0.5, h + 0.5, 2.9], hspace=0.5)
    g1 = gs[0].subgridspec(1, n, wspace=0.05); g2 = gs[1].subgridspec(1, n, wspace=0.05)
    nb = 6 if not np.all(np.isnan([rec[k]['blob'] for k in names])) else 5
    g3 = gs[2].subgridspec(1, nb + 1, wspace=0.55)
    both = IM['both']; field = IM['masks']['field']
    vmax = np.nanpercentile(np.concatenate([rec[k]['whole'][y0:y1, x0:x1][field[y0:y1, x0:x1]] for k in names]), 99.5)
    ext = (x0 * FG, x1 * FG, y1 * FG, y0 * FG)
    refsm, _ = smooth_nan(np.where(both, rec[ref]['whole'], np.nan), 1.0 / FG)
    for j, k in enumerate(names):
        a = fig.add_subplot(g1[j]); im = a.imshow(np.where(both, rec[k]['whole'], np.nan)[y0:y1, x0:x1], cmap='gray', vmin=0, vmax=vmax, extent=ext, interpolation='nearest')
        a.set_title('%s%s\nfield %.3f photons / pixel' % (SS.label(k), ' (reference)' if k == ref else '', rec[k]['field']), fontsize=9); a.axis('off')
        if j == n - 1:
            cax = fig.add_axes([a.get_position().x1 + 0.004, a.get_position().y0, 0.006, a.get_position().height]); fig.colorbar(im, cax=cax).set_label('photons / pixel', fontsize=8)
        b = fig.add_subplot(g2[j])
        if k == ref: b.text(0.5, 0.5, 'log2 ratio of the smoothed\nimage to this reference\n(blue darker, red brighter)', ha='center', va='center', fontsize=8, transform=b.transAxes, color=INK2); b.axis('off'); continue
        sm, _ = smooth_nan(np.where(both, rec[k]['whole'], np.nan), 1.0 / FG)
        ratio = np.log2(np.maximum(sm, 1e-3) / np.maximum(refsm, 1e-3)); ratio[~both] = np.nan
        b.imshow(ratio[y0:y1, x0:x1], cmap=DIV, vmin=-1, vmax=1, extent=ext, interpolation='nearest')
        b.set_title('%s vs reference: median %+.0f %%' % (SS.label(k), 100 * (2 ** np.nanmedian(ratio[field]) - 1)), fontsize=9); b.axis('off')
    meas = [('field', 'win_field', 'Field brightness', 'photons / pixel'), ('background', 'win_background', 'Background brightness', 'photons / pixel')]
    if nb == 6: meas.append(('blob', 'win_blob', 'Bright blob peak', 'photons / pixel'))
    meas += [('vessel', 'win_vessel', 'Vessel-scale contrast', 'SD / mean'), ('fine', 'win_fine', 'Fine-detail contrast', 'SD / mean')]
    for j, (key, wk, title, unit) in enumerate(meas + [('tile_r', None, 'Image similarity to reference', 'correlation after local shift')]):
        a = fig.add_subplot(g3[j]); diffs = []
        for i, k in enumerate(names):
            if wk is not None:
                v = rec[k][wk]; v = v[np.isfinite(v)]; a.scatter(i + np.linspace(-0.15, 0.15, len(v)), v, s=7, color=GRID_C, zorder=1)
                a.plot([i - 0.3, i + 0.3], [np.median(v)] * 2, color=INK, lw=2, zorder=3)
                if k != ref:
                    c = compare(rec[ref][wk], v)
                    if c['differs']: diffs.append('%s %s' % (SS.label(k)[:5], pct(c['ratio']))); a.plot([i - 0.3, i + 0.3], [np.median(v)] * 2, color=ORANGE, lw=2.4, zorder=4)
            else:
                a.scatter([i], [rec[k][key]], s=40, color=INK, zorder=3)
        a.set_xticks(range(n)); a.set_xticklabels([SS.label(k).replace(' ', '\n') for k in names], fontsize=7); a.set_ylabel(unit, fontsize=8); a.grid(axis='y', color=GRID_C, lw=0.5)
        if wk is not None:
            ans = ('differs: ' + ', '.join(d.replace(' +', ' +').replace(' -', ' -') for d in diffs)) if diffs else 'no clear change'
            import textwrap
            a.set_title('%s\n%s' % (title, textwrap.fill(ans, 30)), fontsize=8)
        else: a.set_title('%s\n(1 = same as reference)' % title, fontsize=8.5)
        if wk is None:
            for i, k in enumerate(names): a.annotate('%.2f' % rec[k][key], (i, rec[k][key]), textcoords='offset points', xytext=(0, 6), ha='center', fontsize=7.5, color=INK2)
        lo = a.get_ylim()[0]; a.set_ylim(min(lo, 0) if wk is not None and key in ('field', 'background') else lo, None)
    fig.suptitle('%s: is the image the same?' % R['title'], fontsize=11, fontweight='bold', color=INK, y=1.0, x=0.02, ha='left')
    fig.text(0.02, 0.965, 'same physical pixels, photons per pixel dwell, bright blob left out of the field value; dots = 5-min windows, bar = median, orange = beyond the spread of the windows', fontsize=8.5, color=INK2, ha='left')
    p = os.path.join(SS.OUT, R['key'], '1_image.png'); fig.savefig(p, bbox_inches='tight'); plt.close(fig); print('written', p)


# ------------------------------------------------------------------------------------------------ axon figure
def fig_axon(R, IM, AX, SP):
    names, ref = R['names'], R['ref']; others = [k for k in names if k != ref]; rec = IM['rec']
    fig, axs = plt.subplots(len(others), 3, figsize=(13.5, 3.5 * len(others) + 0.9), squeeze=False)
    nfib = len({a['fibre'] for a in R['axons']})
    for r, k in enumerate(others):
        x, y = AX[ref], AX[k]
        # (a) ROI photons
        a = axs[r, 0]; ok = np.isfinite(x['F']) & np.isfinite(y['F']) & (x['F'] > 0) & (y['F'] > 0)
        a.scatter(x['F'][ok], y['F'][ok], s=14, color=BLUE, alpha=0.85, edgecolor='none')
        lim = (0.9 * min(x['F'][ok].min(), y['F'][ok].min()), 1.1 * max(x['F'][ok].max(), y['F'][ok].max())); a.plot(lim, lim, color=INK2, lw=0.8)
        fr_ = rec[k]['field'] / rec[ref]['field']; a.plot(lim, [lim[0] * fr_, lim[1] * fr_], color=ORANGE, lw=1, ls='--')
        a.set_xscale('log'); a.set_yscale('log'); a.set_xlim(lim); a.set_ylim(lim)
        rr = y['F'][ok] / x['F'][ok]; med = np.median(rr); iqr = np.percentile(rr, [25, 75])
        a.set_title('%s: axons %.2fx as bright as on %s\n(whole field %.2fx; middle half of axons %.2f-%.2fx)' % (SS.label(k), med, SS.label(ref), fr_, iqr[0], iqr[1]), fontsize=8.5, loc='left')
        a.set_xlabel('ROI photons / pixel on %s' % SS.label(ref), fontsize=8); a.set_ylabel('on %s' % SS.label(k), fontsize=8)
        # (b) contrast
        b = axs[r, 1]; ok2 = np.isfinite(x['contrast']) & np.isfinite(y['contrast'])
        b.scatter(x['contrast'][ok2], y['contrast'][ok2], s=14, color=BLUE, alpha=0.85, edgecolor='none')
        m = max(x['contrast'][ok2].max(), y['contrast'][ok2].max()) * 1.05; b.plot([0, m], [0, m], color=INK2, lw=0.8); b.set_xlim(0, m); b.set_ylim(0, m)
        rc = np.nanmedian(y['contrast']) / np.nanmedian(x['contrast'])
        b.set_title('contrast to surround %.2fx\n(median %.2f vs %.2f)' % (rc, np.nanmedian(y['contrast']), np.nanmedian(x['contrast'])), fontsize=8.5, loc='left')
        b.set_xlabel('(ROI - surround) / surround on %s' % SS.label(ref), fontsize=8); b.set_ylabel('on %s' % SS.label(k), fontsize=8)
        # (c) same place on the mean image
        c = axs[r, 2]; sp = SP['rec']; core0 = sp[ref]['core'] - sp[ref]['ring']; core1 = sp[k]['core'] - sp[k]['ring']
        acc = SP['accepted'][k]; mk = {m[0]: m for m in R['ref_masks']}
        keep = np.array([R['blob'] is None or np.hypot(*(mt.centroid(mk[i]) - R['blob'])) > mt.BLOB_R for i in SP['ids']]) & (core0 > 0.1)      # spots clearly visible on the reference (> 0.1 photons above the ring), blob left out
        for sel, col, nm in ((acc & keep, BLUE, 'accepted there'), (~acc & keep, ORANGE, 'no accepted ROI there')):
            if sel.any(): c.scatter(core0[sel], core1[sel], s=14, color=col, alpha=0.85, edgecolor='none', label='%s (%d)' % (nm, sel.sum()))
        m = np.percentile(np.r_[core0[keep], core1[keep]], 98) * 1.1; c.plot([-0.05 * m, m], [-0.05 * m, m], color=INK2, lw=0.8); c.set_xlim(-0.05 * m, m); c.set_ylim(-0.05 * m, m)
        c.legend(fontsize=7, frameon=False, loc='upper left')
        rA = np.median(core1[acc & keep] / core0[acc & keep]) if (acc & keep).any() else float('nan'); rN = np.median(core1[~acc & keep] / core0[~acc & keep]) if (~acc & keep).any() else float('nan')
        c.set_title('same place on the mean image (above surround)\naccepted there %.2fx%s\n(image similarity to reference %.2f)' % (rA, (', no accepted ROI there %.2fx' % rN) if np.isfinite(rN) else '', rec[k]['tile_r']), fontsize=8.5, loc='left')
        c.set_xlabel('photons above ring (reference footprint) on %s' % SS.label(ref), fontsize=8); c.set_ylabel('on %s' % SS.label(k), fontsize=8)
        for a_ in (a, b, c): a_.grid(color=GRID_C, lw=0.5)
    fig.suptitle('%s: do the axons themselves change in brightness?' % R['title'], fontsize=11, fontweight='bold', color=INK, x=0.02, ha='left', y=0.995)
    fig.text(0.02, 0.955, '%d shared ROIs on %d fibres (neighbouring ROIs of one fibre are not independent). Orange dashed line = what the whole-field ratio alone would give.' % (len(R['axons']), nfib), fontsize=8.5, color=INK2, ha='left')
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    p = os.path.join(SS.OUT, R['key'], '2_axon_brightness.png'); fig.savefig(p); plt.close(fig); print('written', p)


# ------------------------------------------------------------------------------------------------ brightness through the day
def clock_start(n):
    t = n.split('_')[-1]; return int(t[:2]) * 60 + int(t[2:])


def fig_time(R, IM, AX):
    """field, axon and noise per 5-min window against the clock time of each day: does the field get darker with imaging time, and is it bright again the next day?"""
    names = R['names']; rec = IM['rec']; days = sorted({n.split('_')[-2] for n in names})
    spans = {}
    for d in days:
        ns = [n for n in names if n.split('_')[-2] == d]
        spans[d] = (min(clock_start(n) for n in ns) - 8, max(clock_start(n) + rec[n]['windows'][-1]['t_min'] + 8 for n in ns))
    fig, axs = plt.subplots(3, len(days), figsize=(3.3 * len(days) + 3.2, 8.2), squeeze=False, gridspec_kw=dict(width_ratios=[max(spans[d][1] - spans[d][0], 30) for d in days]))
    rows_ = [('field brightness\n(photons / pixel)', lambda n: rec[n]['win_field'], INK), ('axon ROI brightness, median\n(photons / pixel)', lambda n: np.nanmedian(AX[n]['win']['F'], 0), BLUE),
             ('noise / brightness of axon trace\n(lower = cleaner)', lambda n: np.nanmedian(AX[n]['win']['noise_rel'], 0), ORANGE)]
    ratio_txt = []
    for j, d in enumerate(days):
        for i, (title, get, col) in enumerate(rows_):
            a = axs[i, j]
            for n in [x for x in names if x.split('_')[-2] == d]:
                v = np.asarray(get(n), float); t = clock_start(n) + (np.arange(len(v)) + 0.5) * 5.0
                a.plot(t, v, '-o', color=col, ms=3.2, lw=1.1); a.text(t[0], v[0], ' ' + SS.label(n)[6:], fontsize=7, color=INK2, ha='left', va='bottom')
            a.set_xlim(*spans[d]); a.grid(color=GRID_C, lw=0.5)
            ticks = np.arange(np.ceil(spans[d][0] / 30) * 30, spans[d][1], 30 if spans[d][1] - spans[d][0] < 240 else 60); a.set_xticks(ticks); a.set_xticklabels(['%d:%02d' % (x // 60, x % 60) for x in ticks], fontsize=7)
            if j == 0: a.set_ylabel(title, fontsize=7.5)
            if i == 0: a.set_title('%s-%s' % (d[2:4], d[4:6]), fontsize=10)
    for i, (title, get, col) in enumerate(rows_):
        top = 1.12 * max(np.nanmax(np.asarray(get(n), float)) for n in names)
        for j in range(len(days)): axs[i, j].set_ylim(0, top)
    # answer
    firsts, lasts, minima = [], [], []
    for n in names:
        v = np.asarray(rec[n]['win_field'], float); firsts.append(v[0]); lasts.append(np.mean(v[-2:]))
    first_by_day = {d: [rec[n]['win_field'][0] for n in names if n.split('_')[-2] == d and clock_start(n) == min(clock_start(x) for x in names if x.split('_')[-2] == d)][0] for d in days}
    fig.suptitle('%s: does the field get darker with imaging time?' % R['title'], fontsize=11, fontweight='bold', color=INK, x=0.02, ha='left', y=0.995)
    fig.text(0.02, 0.955, 'first window of each day %s photons / pixel; last windows of the recordings %.2f-%.2f. Dots = 5-min windows at the clock time of the recording. Laser power and zoom unchanged within a day; detector gain constant within each recording.' % (
        ', '.join('%s %.2f' % (d[2:4] + '-' + d[4:6], first_by_day[d]) for d in days), min(lasts), max(lasts)), fontsize=8, color=INK2, ha='left', wrap=True)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    p = os.path.join(SS.OUT, R['key'], '3_brightness_over_time.png'); fig.savefig(p); plt.close(fig); print('written', p)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('sets', nargs='*'); args = ap.parse_args()
    for key in args.sets or list(SS.SETS):
        R, IM, AX, SP = load(key); R['key'] = key
        fig_image(R, IM, AX); fig_axon(R, IM, AX, SP); fig_time(R, IM, AX); fig_scorecard(R, IM, AX)


if __name__ == '__main__':
    main()
