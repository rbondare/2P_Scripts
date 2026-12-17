"""The axon trace step by step WITHOUT division by the local brightness, smoothed with 0.1 s only, NOT binned to 1 s: counts at 30 Hz.  (axon analysis/state_by_field)

    miniforge3\\python.exe -B fibre2_axon_steps_counts.py      (same inputs as fibre2_axon_steps.py; Z: only read)

Rows (steps 1-5 for ONE ROI = the one with most pixels inside the fibre outline, row 5 also all ROIs of the day):
  1  raw suite2p fluorescence F and neuropil Fneu                       (counts)
  2  F - 0.5 Fneu, with its running median over +-150 s (the baseline)   (counts)
  3  minus that running median                                           (counts)
  4  Gaussian smoothing, sigma 0.1 s  (3 frames at 30 Hz)
  5  mean over the ROIs of the day  = the axon trace of this recipe, 30 Hz, in counts
Differs from fibre2_axon_steps.py by: no division by the local brightness (so no % units, days are not on one scale), sigma 0.1 s instead of 0.5 s, no 1-s binning.
Running medians over the WHOLE recording, then cut out.  Same 5-min stretches and the same 20 s zoom windows as fibre2_axon_steps(.._zoom).png.
Output  plots/state_by_field/maxproj_fibres/fibre2_axon_steps_counts.png (5 min) and fibre2_axon_steps_counts_zoom.png (20 s)
"""
import os
import numpy as np
from scipy import ndimage as ndi
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import fibre2_axon_steps as OLD                # also puts the analysis folders on the path and imports the project modules
from fibre2_axon_steps import PC, SS, SA, CP, T3, sbf, W, bq, GREY, STRETCH_S, ZOOM_S, lims

SIGMA_S = 0.1
ZOOM_START = [1187.0, 264.0, 1330.0]           # s: the 20 s windows of fibre2_axon_steps_zoom.png (largest swing of the old 1-s trace), kept for comparison


def compute(d, s0):
    """steps for the 5-min stretch starting at s0 (s): example ROI (steps 1-4), every ROI after smoothing, and their mean"""
    name, rois = d['name'], d['o']['rois']; R = W.load(name); fs, t = R['fs'], R['t']; nfr = len(t); dark = sbf.dark_level(name); dd = bq.s2p_dir(name)
    F = np.load(os.path.join(dd, 'F.npy'), mmap_mode='r'); Fn = np.load(os.path.join(dd, 'Fneu.npy'), mmap_mode='r')
    i0, i1 = np.searchsorted(t, [s0, s0 + STRETCH_S]); sl = slice(i0, i1); tot = np.zeros(nfr); single = []; ex = None
    for k, i in enumerate(rois):
        f = np.asarray(F[i, :nfr], float); fn = np.asarray(Fn[i, :nfr], float)
        fc = f - bq.NEUROPIL * fn                                                                   # 2
        base = bq.running_pct(fc, fs, sbf.BASE_S, 50)                                               # 3: baseline
        s3 = fc - base                                                                              # 3
        s4 = ndi.gaussian_filter1d(s3, SIGMA_S * fs)                                                # 4
        old = sbf.SMOOTH_S; sbf.SMOOTH_S = 1e-3 / fs                                                # check: the pipeline's own trace without smoothing, times the brightness it divides by, is step 3
        pre = sbf.trace(f, fn, fs, dark); sbf.SMOOTH_S = old
        bright = np.maximum(bq.running_pct(f, fs, sbf.BASE_S, 50) - dark, 1.0)
        assert np.allclose(pre * bright / 100.0, s3, atol=1e-3), 'step 3 differs from the pipeline'
        tot += s4; single.append(s4[sl])
        if k == 0: ex = dict(roi=int(i), f=f[sl], fn=fn[sl], fc=fc[sl], base=base[sl], s3=s3[sl], s4=s4[sl])
    return dict(name=name, n_roi=len(rois), t=t[sl], ex=ex, single=np.array(single), mean=(tot / len(rois))[sl], s0=s0)


def draw(D, win, path, zoom):
    L = ZOOM_S if zoom else STRETCH_S
    fig, axs = plt.subplots(5, 3, figsize=(13.0, 9.0), sharex='col', gridspec_kw=dict(hspace=0.22, wspace=0.12, left=0.215, right=0.99, top=0.9, bottom=0.095))
    xs = (lambda a: a) if zoom else (lambda a: a / 60.0)                                           # seconds in the zoom, minutes in the 5-min view
    for c, (day, w) in enumerate(zip(D, win)):
        col = T3.COL[c]; m = (day['t'] >= w) & (day['t'] < w + L); t = xs(day['t'][m]); e = {k: (v[m] if k != 'roi' else v) for k, v in day['ex'].items()}; r = axs[:, c]
        single, mean = day['single'][:, m], day['mean'][m]
        r[0].plot(t, e['f'], color=PC.INK, lw=0.5); r[0].plot(t, e['fn'], color=GREY, lw=0.5); r[0].set_ylim(*lims(np.r_[e['f'], e['fn']]))
        r[1].plot(t, e['fc'], color=col, lw=0.5); r[1].plot(t, e['base'], color=PC.INK, lw=1.4); r[1].set_ylim(*lims(np.r_[e['fc'], e['base']]))
        r[2].plot(t, e['s3'], color=col, lw=0.5)
        r[3].plot(t, e['s3'], color=GREY, lw=0.4); r[3].plot(t, e['s4'], color=col, lw=0.8)
        for y in single: r[4].plot(t, y, color=col, lw=0.4, alpha=0.35)
        r[4].plot(t, mean, color=col, lw=0.9)
        yl = lims(np.r_[e['s3'], single.ravel()], *((0.05, 99.95) if zoom else (0.1, 99.9)), pad=0.05)       # wide enough for every ROI of the day
        for k in (2, 3, 4): r[k].axhline(0, color=PC.INK2, lw=0.5); r[k].set_ylim(*yl)
        r[0].set_title('%s  -  ROI %d (largest of %d)' % (SS.label(day['name']), e['roi'], day['n_roi']), color=col, fontweight='bold', fontsize=9.5)
        for ax in r: ax.margins(x=0); ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
        r[4].set_xlabel('Time in recording (s)' if zoom else 'Time in recording (min)')
        if zoom: r[4].set_xticks(np.arange(int(np.ceil(w / 5) * 5), w + L + 0.1, 5))
        else:
            r[4].set_xticks(np.arange(np.ceil(w / 60.0), (w + L) / 60.0 + 0.01, 1)); z0 = ZOOM_START[c]; r[4].axvspan(z0 / 60.0, (z0 + ZOOM_S) / 60.0, color='#ffe08a', lw=0, zorder=0)
    labels = ['1  Raw fluorescence (counts)\nF = black, neuropil Fneu = grey', '2  F - 0.5 x Fneu (counts)\nthick black = its running median\nover +-150 s (the baseline)', '3  Subtract that running median\n(counts)',
              '4  Smooth: Gaussian, sigma 0.1 s\n(grey = step 3)', '5  Average over all ROIs of the day\n(thin = single ROIs, thick = mean)\n= the axon trace: counts, 30 Hz\nROIs with larger swings weigh more']
    for k, txt in enumerate(labels):
        p = axs[k, 0].get_position(); fig.text(0.008, (p.y0 + p.y1) / 2, txt, ha='left', va='center', fontsize=8.6, linespacing=1.25)
    fig.suptitle(('20 s of the 5-min stretch (same windows as the zoom of the first step figure)' if zoom else '5-min stretch of panel b.  Yellow in row 5 = the 20 s of the zoom figure')
                 + '\nno division by the local brightness, sigma 0.1 s, no 1-s binning;  rows 3-5 share one scale per day, wide enough for all ROIs (counts differ between days);  running medians over the whole recording', fontsize=10.5, y=0.99)
    fig.savefig(path, dpi=150); fig.savefig(path.replace('.png', '.pdf')); plt.close(fig); print(path)


def main():
    PC.style()
    res, geom, days = T3.load(); n0 = min(d['n'] for d in days)
    stretch = [SA.pick_stretch(dict(n=n0, good=np.isfinite(d['x1'][:n0]), beh=dict(state=d['beh']['state'][:n0]))) for d in days]
    D = [compute(d, float(s)) for d, s in zip(days, stretch)]
    for day, s, z in zip(D, stretch, ZOOM_START):
        assert s <= z and z + ZOOM_S <= s + STRETCH_S, 'zoom window outside the stretch'
        print(SS.label(day['name']), 'stretch %.1f-%.1f min, example ROI %d, %d ROIs, SD of the ROI mean in the stretch %.1f counts, SD of the 0.1 s-smoothed example ROI %.1f' % (
            s / 60, s / 60 + 5, day['ex']['roi'], day['n_roi'], np.std(day['mean']), np.std(day['ex']['s4'])))
    draw(D, [d['s0'] for d in D], os.path.join(CP.OUT, 'fibre2_axon_steps_counts.png'), zoom=False)
    draw(D, ZOOM_START, os.path.join(CP.OUT, 'fibre2_axon_steps_counts_zoom.png'), zoom=True)


if __name__ == '__main__':
    main()
