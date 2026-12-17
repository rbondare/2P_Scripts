"""How the axon trace of fibre2_summary_paper(_23min) is made, one processing step per row, for the three days.  (axon analysis/state_by_field)

    miniforge3\\python.exe -B fibre2_axon_steps.py      (same inputs as fibre2_summary_paper.py; Z: only read)

Rows (the steps of the axon trace; steps 1-5 are drawn for ONE ROI = the ROI with most pixels inside the fibre outline, 6-7 for all ROIs of the day):
  1  raw suite2p fluorescence F and neuropil Fneu                       (counts)
  2  F - 0.5 Fneu, with its running median over +-150 s (the baseline)   (counts)
  3  minus that running median                                           (counts)
  4  divided by the local brightness (running median of F over +-150 s minus the dark level), x 100  (% of local brightness)
  5  Gaussian smoothing, sigma 0.5 s
  6  mean over the ROIs of the day
  7  mean in 1-s bins  = the axon trace of the summary figure (asserted equal to the stored trace)
All running medians are taken over the WHOLE recording and then cut out, as in sbf.trace.  Columns = days; the window = the 5-min stretch of panel b (the stretch with the
largest spread of the behaviour state in the first 22.9 min).  Second figure: the same rows for 20 s (the 20 s of that stretch with the largest swing of the final trace), where
smoothing and binning can be seen.
Output  plots/state_by_field/maxproj_fibres/fibre2_axon_steps.png (5 min) and fibre2_axon_steps_zoom.png (20 s)
"""
import os, sys
import numpy as np
from scipy import ndimage as ndi
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'paper'))
import paper_common as PC                      # puts the analysis folders on the path: keep before the next imports
import sets as SS
import same_axon_three_days as SA
import maxproj_fibre_coupling as CP
import fibre2_three_days_figure as T3
import sbf
import within as W
import pauses_look as PL

bq = sbf.bq
GREY = '#b8b8b8'
STRETCH_S, ZOOM_S = 300, 20


def compute(d, s0):
    """all steps for the 5-min stretch starting at s0 (s) of one day: example ROI (steps 1-5), every ROI (step 5), their mean (6) and its 1-s bins (7)"""
    name, rois = d['name'], d['o']['rois']; R = W.load(name); fs, t = R['fs'], R['t']; nfr = len(t); dark = sbf.dark_level(name); dd = bq.s2p_dir(name)
    F = np.load(os.path.join(dd, 'F.npy'), mmap_mode='r'); Fn = np.load(os.path.join(dd, 'Fneu.npy'), mmap_mode='r')
    i0, i1 = np.searchsorted(t, [s0, s0 + STRETCH_S]); sl = slice(i0, i1); tot = np.zeros(nfr); single = []; ex = None
    for k, i in enumerate(rois):
        f = np.asarray(F[i, :nfr], float); fn = np.asarray(Fn[i, :nfr], float)
        fc = f - bq.NEUROPIL * fn                                                                   # 2
        base = bq.running_pct(fc, fs, sbf.BASE_S, 50)                                               # 3: the baseline ...
        bright = np.maximum(bq.running_pct(f, fs, sbf.BASE_S, 50) - dark, 1.0)                      # 4: local brightness
        s3 = fc - base                                                                              # 3: ... subtracted
        s4 = 100.0 * s3 / bright                                                                    # 4
        s5 = ndi.gaussian_filter1d(s4, sbf.SMOOTH_S * fs)                                           # 5
        assert np.allclose(s5, sbf.trace(f, fn, fs, dark), atol=1e-6), 'steps differ from sbf.trace'
        tot += s5; single.append(s5[sl])
        if k == 0: ex = dict(roi=int(i), f=f[sl], fn=fn[sl], fc=fc[sl], base=base[sl], bright=bright[sl], s3=s3[sl], s4=s4[sl], s5=s5[sl])
    mean = tot / len(rois); n_full = int(t[-1])
    good = ~R['bad5'][np.minimum((np.arange(n_full) // 300).astype(int), len(R['bad5']) - 1)]
    x1 = np.where(good, PL.bins(mean, t, n_full), np.nan)                                           # 7
    ok = np.isfinite(x1) & np.isfinite(d['x1'][:n_full]); assert np.allclose(x1[ok], d['x1'][:n_full][ok], atol=1e-4), 'step 7 differs from the trace of the figure'
    return dict(name=name, n_roi=len(rois), t=t[sl], ex=ex, single=np.array(single), mean=mean[sl], bins=x1[int(s0):int(s0) + STRETCH_S], bt=int(s0) + 0.5 + np.arange(STRETCH_S), s0=s0, dark=dark)


def lims(v, lo=0.2, hi=99.8, pad=0.06):
    a, b = np.nanpercentile(v, [lo, hi]); return a - pad * (b - a), b + pad * (b - a)


def draw(D, win, path, zoom):
    """win = window start (s) per day; length 5 min, or 20 s if zoom"""
    L = ZOOM_S if zoom else STRETCH_S
    fig, axs = plt.subplots(7, 3, figsize=(13.0, 12.4), sharex='col', gridspec_kw=dict(hspace=0.2, wspace=0.09, left=0.215, right=0.99, top=0.925, bottom=0.075))
    sub = []
    for day, w in zip(D, win):
        m = (day['t'] >= w) & (day['t'] < w + L); b = (day['bt'] >= w) & (day['bt'] < w + L)
        s = dict(t=day['t'][m], bt=day['bt'][b], bins=day['bins'][b], mean=day['mean'][m], single=day['single'][:, m], ex={k: (v[m] if k != 'roi' else v) for k, v in day['ex'].items()})
        sub.append(s)
    pct = (0.05, 99.95) if zoom else (0.1, 99.9)
    ylim_pct = lims(np.concatenate([s['ex']['s4'] for s in sub]), *pct, pad=0.05)
    xs = lambda s, a: a if zoom else a / 60.0                                                       # seconds in the zoom, minutes in the 5-min view
    for c, (day, s, w) in enumerate(zip(D, sub, win)):
        col = T3.COL[c]; e = s['ex']; t = xs(s, s['t']); r = axs[:, c]
        r[0].plot(t, e['f'], color=PC.INK, lw=0.5); r[0].plot(t, e['fn'], color=GREY, lw=0.5); r[0].set_ylim(*lims(np.r_[e['f'], e['fn']]))
        r[1].plot(t, e['fc'], color=col, lw=0.5); r[1].plot(t, e['base'], color=PC.INK, lw=1.4); r[1].set_ylim(*lims(np.r_[e['fc'], e['base']]))
        r[2].plot(t, e['s3'], color=col, lw=0.5); r[2].axhline(0, color=PC.INK2, lw=0.5); r[2].set_ylim(*lims(e['s3']))
        r[3].plot(t, e['s4'], color=col, lw=0.5); r[3].axhline(0, color=PC.INK2, lw=0.5)
        r[4].plot(t, e['s4'], color=GREY, lw=0.4); r[4].plot(t, e['s5'], color=col, lw=0.9); r[4].axhline(0, color=PC.INK2, lw=0.5)
        for y in s['single']: r[5].plot(t, y, color=col, lw=0.4, alpha=0.35)
        r[5].plot(t, s['mean'], color=col, lw=1.0); r[5].axhline(0, color=PC.INK2, lw=0.5)
        r[6].plot(t, s['mean'], color=GREY, lw=0.5)
        if zoom: r[6].plot(xs(s, s['bt']), s['bins'], '-o', color=col, lw=1.0, ms=3.2)
        else: r[6].plot(xs(s, s['bt']), s['bins'], color=col, lw=1.0)
        r[6].axhline(0, color=PC.INK2, lw=0.5)
        for k in range(3, 7): r[k].set_ylim(*ylim_pct)
        if c: [ax.set_yticklabels([]) for ax in r[3:]]
        br = e['bright']
        r[3].text(0.012, 0.95, 'local brightness %d to %d (counts)' % (np.floor(br.min()), np.ceil(br.max())), transform=r[3].transAxes, va='top', fontsize=7.5, color=PC.INK2, bbox=dict(facecolor='white', edgecolor='none', alpha=0.9, pad=1.5), zorder=5)
        r[0].set_title('%s  -  ROI %d (largest of %d)' % (SS.label(day['name']), e['roi'], day['n_roi']), color=col, fontweight='bold', fontsize=9.5)
        for ax in r:
            ax.margins(x=0); ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
        r[6].set_xlabel('Time in recording (s)' if zoom else 'Time in recording (min)')
        if zoom: r[6].set_xticks(np.arange(int(np.ceil(w / 5) * 5), w + L + 0.1, 5))
        else:
            r[6].set_xticks(np.arange(np.ceil(w / 60.0), (w + L) / 60.0 + 0.01, 1))
    labels = ['1  Raw fluorescence (counts)\nF = black, neuropil Fneu = grey', '2  F - 0.5 x Fneu (counts)\nthick black = its running median\nover +-150 s (the baseline)', '3  Subtract that running median\n(counts)',
              '4  Divide by the local brightness,\nx 100  ->  % of local brightness\n(local brightness = running median\nof F over +-150 s, minus dark level)', '5  Smooth: Gaussian, sigma 0.5 s\n(grey = step 4)',
              '6  Average over all ROIs of the day\n(thin = single ROIs, thick = mean)', '7  Average in 1-s bins\n(grey = the 30 Hz mean of step 6)\n= the axon trace of the figure']
    for k, txt in enumerate(labels):
        p = axs[k, 0].get_position(); fig.text(0.008, (p.y0 + p.y1) / 2, txt, ha='left', va='center', fontsize=8.6, linespacing=1.25)
    if not zoom:
        for c, (day, w) in enumerate(zip(D, win)):                                              # where the zoom figure looks
            ax = axs[6, c]; z0 = ZOOM_WIN[c]; ax.axvspan(z0 / 60.0, (z0 + ZOOM_S) / 60.0, color='#ffe08a', lw=0, zorder=0)
    fig.suptitle(('20 s of the 5-min stretch shown in the first figure (the 20 s with the largest swing of the final trace)' if zoom else '5-min stretch of panel b (most varied behaviour in the first 22.9 min).  Yellow in row 7 = the 20 s of the zoom figure')
                 + '\nrows 1-5: one ROI;  rows 4-7 share one % scale;  running medians are taken over the whole recording', fontsize=10.5, y=0.992)
    fig.savefig(path, dpi=150); fig.savefig(path.replace('.png', '.pdf')); plt.close(fig); print(path)


ZOOM_WIN = []


def main():
    PC.style()
    res, geom, days = T3.load(); n0 = min(d['n'] for d in days)
    stretch = [SA.pick_stretch(dict(n=n0, good=np.isfinite(d['x1'][:n0]), beh=dict(state=d['beh']['state'][:n0]))) for d in days]
    D = [compute(d, float(s)) for d, s in zip(days, stretch)]
    for day, s in zip(D, stretch): print(SS.label(day['name']), 'stretch %.1f-%.1f min, example ROI %d, %d ROIs' % (s / 60, s / 60 + 5, day['ex']['roi'], day['n_roi']))
    for day in D:                                                                                     # 20 s with the largest swing of the final trace
        x = day['bins']; sw = [np.nanmax(x[j:j + ZOOM_S]) - np.nanmin(x[j:j + ZOOM_S]) for j in range(STRETCH_S - ZOOM_S + 1)]
        ZOOM_WIN.append(day['s0'] + int(np.argmax(sw))); print(SS.label(day['name']), 'zoom window %.2f-%.2f min' % (ZOOM_WIN[-1] / 60, (ZOOM_WIN[-1] + ZOOM_S) / 60))
    draw(D, [d['s0'] for d in D], os.path.join(CP.OUT, 'fibre2_axon_steps.png'), zoom=False)
    draw(D, ZOOM_WIN, os.path.join(CP.OUT, 'fibre2_axon_steps_zoom.png'), zoom=True)


if __name__ == '__main__':
    main()
