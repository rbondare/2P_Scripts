"""Which ROIs are averaged: every suite2p ROI of the fibre on each day, drawn on the same crop as panel b of the summary figure.  (axon analysis/state_by_field)

    miniforge3\\python.exe -B fibre2_rois_figure.py      (same inputs as fibre2_summary_paper.py; Z: only read)

yellow = outline of the union of the ROIs (exactly what the summary figure outlines; built from the same list of ROIs the trace averages), thin white = each ROI with its suite2p number,
red = the example ROI of the step figures (the ROI with most pixels inside the outline).
Output  plots/state_by_field/maxproj_fibres/fibre2_rois.png (+ .pdf)
"""
import os
import numpy as np
from scipy import ndimage as ndi
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import fibre2_summary_paper as M
from fibre2_summary_paper import PC, SS, SA, CP, T3, YEL


def main():
    PC.style()
    res, geom, days = T3.load()
    fig, axs = plt.subplots(1, 3, figsize=(13.0, 3.7), gridspec_kw=dict(wspace=0.04, left=0.01, right=0.99, top=0.84, bottom=0.03))
    for c, (day, ax) in enumerate(zip(days, axs)):
        S = SA.C.Sess(day['name'], SA.INV, rois=True); rois = day['o']['rois']
        im, (yy, xx) = T3.crop(S, geom['cen'] + day['d'])
        ax.imshow(im, cmap=M.gray(), vmin=np.nanpercentile(im, 1), vmax=np.nanpercentile(im, 99.8), extent=[-T3.HX, T3.HX, T3.HY, -T3.HY], aspect='auto', interpolation='bilinear')
        gx, gy = np.linspace(-T3.HX, T3.HX, im.shape[1]), np.linspace(-T3.HY, T3.HY, im.shape[0])
        union = ndi.map_coordinates(T3.roi_image(S, rois), [yy, xx], order=1, mode='constant')
        for k, j in enumerate(rois):
            mk = ndi.map_coordinates(T3.roi_image(S, [j]), [yy, xx], order=1, mode='constant')
            ax.contour(gx, gy, mk, [0.5], colors='#ff3030' if k == 0 else 'white', linewidths=1.3 if k == 0 else 0.5)
            cy, cx = ndi.center_of_mass(mk > 0.5) if (mk > 0.5).any() else (np.nan, np.nan)
            if np.isfinite(cy): ax.text(gx[0] + (gx[-1] - gx[0]) * cx / (len(gx) - 1), gy[0] + (gy[-1] - gy[0]) * cy / (len(gy) - 1), str(int(j)), color='#ff3030' if k == 0 else 'white', fontsize=6.5, ha='center', va='center', fontweight='bold' if k == 0 else 'normal')
        ax.contour(gx, gy, union, [0.5], colors=YEL, linewidths=1.0)
        T3.style_empty(ax)
        ax.set_title('%s  -  %d ROIs' % (SS.label(day['name']), len(rois)), color=T3.COL[c], fontweight='bold', fontsize=10)
        if c == 0: M.scalebar(ax, T3.HX - 1.2, T3.HY - 1.2, 5.0, '5 µm')
    fig.suptitle('Every ROI that is averaged into the axon trace (numbers = suite2p ROI index).  Yellow = their union, the outline of the summary figure;  red = the example ROI of the step figures', fontsize=9.5, y=0.985)
    p = os.path.join(CP.OUT, 'fibre2_rois.png'); fig.savefig(p, dpi=200); fig.savefig(p.replace('.png', '.pdf')); plt.close(fig); print(p)
    for day in days: print(SS.label(day['name']), 'ROIs averaged:', day['o']['rois'])


if __name__ == '__main__':
    main()
