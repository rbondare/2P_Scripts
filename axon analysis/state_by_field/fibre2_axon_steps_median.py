"""Side by side: the axon trace in counts (no division by brightness, sigma 0.1 s, no 1-s binning) WITH and WITHOUT the running median.  (axon analysis/state_by_field)

    miniforge3\\python.exe -B fibre2_axon_steps_median.py      (same inputs as fibre2_axon_steps_counts.py; Z: only read)

One pair of columns per day.  Rows 1-2 are the same for both: raw F and Fneu, then F - 0.5 Fneu (thick line = its running median over +-150 s, the baseline).
Then the pipeline forks:
  left   3  subtract the running median   4  smooth, Gaussian sigma 0.1 s   5  average over the ROIs of the fibre
  right  3  nothing (the median is NOT subtracted)  4  smooth, sigma 0.1 s  5  average over the ROIs of the fibre
A ROI of suite2p = a small group of pixels on the fibre; its F is the weighted average of those pixels (checked against the mean image).  The 7 / 8 / 12 ROIs of a day all lie on the
one fibre (the yellow outline of the summary figure); row 5 averages them (thin = every ROI, thick = the mean).  Rows 1-4 show one ROI (the largest) as the example.
Same 5-min stretches and 20 s windows as the other step figures.
Output  plots/state_by_field/maxproj_fibres/fibre2_axon_steps_median.png (5 min) and fibre2_axon_steps_median_zoom.png (20 s)
"""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import fibre2_axon_steps_counts as CT
from fibre2_axon_steps_counts import PC, SS, SA, CP, T3, sbf, W, bq, ndi, GREY, STRETCH_S, ZOOM_S, ZOOM_START, SIGMA_S, lims


def compute(d, s0):
    """example ROI (steps 1-4) and every ROI (step 4), with and without the running median, for the 5-min stretch starting at s0 (s)"""
    name, rois = d['name'], d['o']['rois']; R = W.load(name); fs, t = R['fs'], R['t']; nfr = len(t); dark = sbf.dark_level(name); dd = bq.s2p_dir(name)
    F = np.load(os.path.join(dd, 'F.npy'), mmap_mode='r'); Fn = np.load(os.path.join(dd, 'Fneu.npy'), mmap_mode='r')
    i0, i1 = np.searchsorted(t, [s0, s0 + STRETCH_S]); sl = slice(i0, i1); tot_w = np.zeros(nfr); tot_n = np.zeros(nfr); with_, without, ex = [], [], None
    for k, i in enumerate(rois):
        f = np.asarray(F[i, :nfr], float); fn = np.asarray(Fn[i, :nfr], float)
        fc = f - bq.NEUROPIL * fn                                                                   # 2
        base = bq.running_pct(fc, fs, sbf.BASE_S, 50)                                               # the running median
        s3 = fc - base                                                                              # 3, left
        s4 = ndi.gaussian_filter1d(s3, SIGMA_S * fs); n4 = ndi.gaussian_filter1d(fc, SIGMA_S * fs)  # 4, left / right
        old = sbf.SMOOTH_S; sbf.SMOOTH_S = 1e-3 / fs; pre = sbf.trace(f, fn, fs, dark); sbf.SMOOTH_S = old
        bright = np.maximum(bq.running_pct(f, fs, sbf.BASE_S, 50) - dark, 1.0)
        assert np.allclose(pre * bright / 100.0, s3, atol=1e-3), 'step 3 differs from the pipeline'
        tot_w += s4; tot_n += n4; with_.append(s4[sl]); without.append(n4[sl])
        if k == 0: ex = dict(roi=int(i), f=f[sl], fn=fn[sl], fc=fc[sl], base=base[sl], s3=s3[sl], s4=s4[sl], n4=n4[sl])
    return dict(name=name, n_roi=len(rois), t=t[sl], ex=ex, single=np.array(with_), single_no=np.array(without), mean=(tot_w / len(rois))[sl], mean_no=(tot_n / len(rois))[sl], s0=s0)


def draw(D, win, path, zoom):
    L = ZOOM_S if zoom else STRETCH_S
    fig = plt.figure(figsize=(13.0, 9.4))
    gs = GridSpec(5, 8, figure=fig, width_ratios=[1, 1, 0.17, 1, 1, 0.17, 1, 1], hspace=0.24, wspace=0.13, left=0.2, right=0.99, top=0.865, bottom=0.085)
    xs = (lambda a: a) if zoom else (lambda a: a / 60.0)
    first = None; PCT = (0.05, 99.95) if zoom else (0.1, 99.9)
    for c, (day, w) in enumerate(zip(D, win)):
        col = T3.COL[c]; c0 = 3 * c; m = (day['t'] >= w) & (day['t'] < w + L); t = xs(day['t'][m]); e = {k: (v[m] if k != 'roi' else v) for k, v in day['ex'].items()}
        sw, sn, mw, mn = day['single'][:, m], day['single_no'][:, m], day['mean'][m], day['mean_no'][m]
        a0 = fig.add_subplot(gs[0, c0:c0 + 2]); a1 = fig.add_subplot(gs[1, c0:c0 + 2], sharex=a0)
        Lx = [fig.add_subplot(gs[r, c0], sharex=a0) for r in (2, 3, 4)]; Rx = [fig.add_subplot(gs[r, c0 + 1], sharex=a0) for r in (2, 3, 4)]
        a0.plot(t, e['f'], color=PC.INK, lw=0.5); a0.plot(t, e['fn'], color=GREY, lw=0.5); a0.set_ylim(*lims(np.r_[e['f'], e['fn']]))
        a1.plot(t, e['fc'], color=col, lw=0.5); a1.plot(t, e['base'], color=PC.INK, lw=1.4); a1.set_ylim(*lims(np.r_[e['fc'], e['base']]))
        a0.set_title('%s  -  ROI %d (largest of %d)' % (SS.label(day['name']), e['roi'], day['n_roi']), color=col, fontweight='bold', fontsize=9.5)
        yl = lims(np.r_[e['s3'], sw.ravel()], *PCT, pad=0.05); off = float(np.median(e['n4']))
        Lx[0].plot(t, e['s3'], color=col, lw=0.5)
        Lx[1].plot(t, e['s3'], color=GREY, lw=0.4); Lx[1].plot(t, e['s4'], color=col, lw=0.8)
        Rx[1].plot(t, e['fc'], color=GREY, lw=0.4); Rx[1].plot(t, e['n4'], color=col, lw=0.8)
        for y in sw: Lx[2].plot(t, y, color=col, lw=0.4, alpha=0.35)
        for y in sn: Rx[2].plot(t, y, color=col, lw=0.4, alpha=0.35)
        Lx[2].plot(t, mw, color=col, lw=0.9); Rx[2].plot(t, mn, color=col, lw=0.9)
        for ax in (Lx[0], Lx[1], Lx[2]): ax.axhline(0, color=PC.INK2, lw=0.5); ax.set_ylim(*yl)
        Rx[1].set_ylim(yl[0] + off, yl[1] + off); Rx[2].set_ylim(*lims(sn.ravel(), *PCT, pad=0.05))
        Rx[0].axis('off'); Rx[0].text(0.5, 0.5, 'not subtracted:\nthe trace stays as in step 2', ha='center', va='center', fontsize=8.2, color=PC.INK2, transform=Rx[0].transAxes)
        Lx[0].set_title('running median subtracted', fontsize=8.6, color=PC.INK2, pad=3); Rx[0].text(0.5, 1.02, 'running median NOT subtracted', ha='center', va='bottom', fontsize=8.6, color=PC.INK2, transform=Rx[0].transAxes)
        for ax in (a0, a1, *Lx, *Rx[1:]): ax.margins(x=0); ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
        for ax in (a0, a1, Lx[0], Lx[1], Rx[1]): plt.setp(ax.get_xticklabels(), visible=False)
        for ax in (Lx[2], Rx[2]):
            ax.set_xlabel('Time (s)' if zoom else 'Time (min)')
            if zoom: ax.set_xticks(np.arange(int(np.ceil(w / 5) * 5), w + L + 0.1, 5))
            else:
                ax.set_xticks(np.arange(np.ceil(w / 60.0), (w + L) / 60.0 + 0.01, 1)); z0 = ZOOM_START[c]; ax.axvspan(z0 / 60.0, (z0 + ZOOM_S) / 60.0, color='#ffe08a', lw=0, zorder=0)
        if c == 0: first = (a0, a1, Lx)
        print('%s: baseline of the example ROI moves %+.1f counts over the window; ROI mean %.1f counts without vs %.1f with the median (SD %.1f vs %.1f)' % (
            SS.label(day['name']), e['base'][-1] - e['base'][0], np.mean(mn), np.mean(mw), np.std(mn), np.std(mw)))
    labels = ['1  Raw fluorescence (counts)\nF = black, neuropil Fneu = grey', '2  F - 0.5 x Fneu (counts)\nthick black = its running median\nover +-150 s (the baseline)', '3  Subtract the running median\n(left) or not (right)',
              '4  Smooth: Gaussian, sigma 0.1 s\n(grey = the previous step)', '5  Average over the ROIs on the fibre\n(thin = every ROI, thick = mean)\ncounts, 30 Hz']
    rows = [first[0], first[1], first[2][0], first[2][1], first[2][2]]
    for ax, txt in zip(rows, labels):
        p = ax.get_position(); fig.text(0.008, (p.y0 + p.y1) / 2, txt, ha='left', va='center', fontsize=8.6, linespacing=1.25)
    fig.suptitle(('20 s of the 5-min stretch' if zoom else '5-min stretch of panel b.  Yellow in row 5 = the 20 s of the zoom figure')
                 + '\nleft: running median (+-150 s) subtracted;  right: not subtracted.  Both: no division by brightness, sigma 0.1 s, no 1-s binning.  Left rows 3-5 share one scale; right rows 4-5 have their own', fontsize=10.2, y=0.99)
    fig.savefig(path, dpi=150); fig.savefig(path.replace('.png', '.pdf')); plt.close(fig); print(path)


def main():
    PC.style()
    res, geom, days = T3.load(); n0 = min(d['n'] for d in days)
    stretch = [SA.pick_stretch(dict(n=n0, good=np.isfinite(d['x1'][:n0]), beh=dict(state=d['beh']['state'][:n0]))) for d in days]
    D = [compute(d, float(s)) for d, s in zip(days, stretch)]
    for s, z in zip(stretch, ZOOM_START): assert s <= z and z + ZOOM_S <= s + STRETCH_S, 'zoom window outside the stretch'
    draw(D, [d['s0'] for d in D], os.path.join(CP.OUT, 'fibre2_axon_steps_median.png'), zoom=False)
    draw(D, ZOOM_START, os.path.join(CP.OUT, 'fibre2_axon_steps_median_zoom.png'), zoom=True)


if __name__ == '__main__':
    main()
