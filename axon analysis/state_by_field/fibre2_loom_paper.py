"""Paper version of fibre2_loom_figure.py: the same panels a-f and data, no titles or comments, only axis labels and keys.  (axon analysis/state_by_field)

    miniforge3\\python.exe -B fibre2_loom_paper.py      (same inputs as fibre2_loom_figure.py; Z: only read)

Two columns (11-05, 11-06) read top to bottom, one shared time axis for b-d.  Size 7.1 x 9.45 in (double column).
Output  plots/state_by_field/maxproj_fibres/fibre2_loom_paper.png (450 dpi) + .pdf (editable text)
"""
import os, sys, pickle
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.legend_handler import HandlerTuple
from scipy import ndimage as ndi

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'paper'))
import paper_common as PC
import fibre2_loom_figure as LF
from fibre2_loom_figure import SS, SA, MF, CP, FL, F3, GRID, SHOW, XMIN, XMAX, COLS, BAND, LOOM, CROP_REC, COUPLE

KEYS = ['11-05', '11-06']
WINC, RANDC = '#ffd400', '#c4c4c4'
W_IN, H_IN = 7.1, 9.45
ML, GAP, CW = 0.75, 0.36, 2.72                    # left margin, gap between the two columns, column width (in)
XC = [ML, ML + CW + GAP]


def box(fig, x, y, w, h, **kw):
    """axes placed in inches, y counted from the top of the page"""
    return fig.add_axes([x / W_IN, 1 - (y + h) / H_IN, w / W_IN, h / H_IN], **kw)


def text(fig, x, y, s, **kw):
    kw.setdefault('ha', 'center'); kw.setdefault('va', 'center')
    return fig.text(x / W_IN, 1 - y / H_IN, s, **kw)


def key(fig, x, y, handles, **kw):
    kw.setdefault('loc', 'center')
    fig.legend(handles=handles, bbox_to_anchor=(x / W_IN, 1 - y / H_IN), ncol=len(handles), handlelength=1.3, handletextpad=0.5, columnspacing=1.4, borderaxespad=0, **kw)


def main():
    PC.style()
    pk = pickle.load(open(FL.CACHE, 'rb')); res, day = pk['res'], pk['day']; geom = pickle.load(open(FL.CORE.replace('.pkl', '_geom.pkl'), 'rb'))
    z = pickle.load(open(MF.CACHE, 'rb')); tab = SS.sessions_table(); c = MF.summarise(None, z['cands'], z['names'], tab)[1]['rep']
    for name in res: LF.behaviour_al(res[name])
    parts = {k: [res[n] for n in v] for k, v in LOOM.items()}
    cp = {name: CP.one(c, geom['M'], name, i) for i, name in enumerate(COUPLE)}
    fig = plt.figure(figsize=(W_IN, H_IN))
    letter = lambda s, y, x=0.06: text(fig, x, y, s, fontsize=10, fontweight='bold', ha='left', va='top')

    # ------------------------------------------------------------------ a: crops
    iw = 2.55; ih = iw * F3.HY / F3.HX
    for j, k in enumerate(KEYS):
        name = CROP_REC[k]; o = res[name]; S = SA.C.Sess(name, SA.INV, rois=True); im, (yy, xx) = F3.crop(S, geom['cen'] + o['d'])
        mk = ndi.map_coordinates(F3.roi_image(S, o['rois']), [yy, xx], order=1, mode='constant'); cm = plt.get_cmap('gray').copy(); cm.set_bad('black')
        vmin, vmax = np.nanpercentile(im, 1), np.nanpercentile(im, 99.8); ext = [-F3.HX, F3.HX, F3.HY, -F3.HY]
        text(fig, XC[j] + CW / 2, 0.16, '%s  (n = %d discs)' % (k, day[k]['n']), fontsize=8, fontweight='bold', color=COLS[k])
        for row in (0, 1):
            y = 0.32 + row * (ih + 0.04); ax = box(fig, XC[j] + (CW - iw) / 2, y, iw, ih); F3.style_empty(ax)
            ax.imshow(im, cmap=cm, vmin=vmin, vmax=vmax, extent=ext, aspect='auto', interpolation='bilinear')
            if row == 1: ax.contour(np.linspace(-F3.HX, F3.HX, im.shape[1]), np.linspace(-F3.HY, F3.HY, im.shape[0]), mk, [0.5], colors=WINC, linewidths=0.8)
            if row == 0:
                ax.plot([F3.HX - 7, F3.HX - 2], [F3.HY - 1.2, F3.HY - 1.2], color='w', lw=1.6, solid_capstyle='butt')
                ax.text(F3.HX - 4.5, F3.HY - 1.7, '5 µm', color='w', ha='center', va='bottom', fontsize=6.5)
            if j == 0: text(fig, XC[0] + (CW - iw) / 2 - 0.1, y + ih / 2, ['Max. projection', 'ROIs'][row], rotation=90)
    letter('a', 0.30)

    # ------------------------------------------------------------------ b: single discs
    yb, hb = 3.34, 1.0
    allc = np.concatenate([np.vstack([p['course'] for p in parts[k]])[:, SHOW].ravel() for k in KEYS]); L = float(np.ceil(np.nanpercentile(np.abs(allc), 97) / 5.0) * 5.0)
    sv = lambda x: 1.0 if x >= 0.8 else 0.0 if x <= 0.2 else 0.5
    for j, k in enumerate(KEYS):
        trials = [(t, p) for p in parts[k] for t in p['trials']]; course = np.vstack([p['course'] for p in parts[k]])
        order = sorted(range(len(trials)), key=lambda i: (-sv(trials[i][0]['pre']), -sv(trials[i][0]['post']), trials[i][0]['t']))
        strip = np.array([[sv(trials[i][0]['pre']), sv(trials[i][0]['post'])] for i in order])
        ax = box(fig, XC[j], yb, CW, hb); ax_s = box(fig, XC[j] - 0.20, yb, 0.16, hb)
        hm = ax.imshow(course[order][:, SHOW], cmap='RdBu_r', vmin=-L, vmax=L, aspect='auto', extent=[XMIN, XMAX, len(order), 0], interpolation='nearest'); ax.axvline(0, color=PC.INK, lw=0.7)
        ax_s.imshow(strip, cmap='Greys', vmin=0, vmax=1, aspect='auto', extent=[0, 2, len(order), 0], interpolation='nearest')
        ax.set_xticks([]); ax.set_yticks([]); ax_s.set_yticks([])
        for sp in ax.spines.values(): sp.set_visible(False)
        for sp in ax_s.spines.values(): sp.set_visible(True); sp.set_linewidth(0.4)
        ax_s.set_xticks([0.5, 1.5]); ax_s.set_xticklabels(['before', 'after'], fontsize=5.5, rotation=90); ax_s.tick_params(length=0, pad=1.5)
        if j == 0: ax_s.set_ylabel('Discs', labelpad=3)
    cax = box(fig, XC[1] + CW + 0.06, yb, 0.07, hb); cb = fig.colorbar(hm, cax=cax, extend='both'); cb.set_label('% of brightness', labelpad=2); cb.ax.tick_params(length=2, pad=1.5); cb.outline.set_linewidth(0.4)
    key(fig, XC[0] + CW + GAP / 2, 3.22, [Patch(fc='black', ec=PC.INK2, lw=0.4, label='Running'), Patch(fc='#999999', ec=PC.INK2, lw=0.4, label='Partly running'), Patch(fc='white', ec=PC.INK2, lw=0.4, label='Still')])
    letter('b', 3.15)

    # ------------------------------------------------------------------ c: mean axon course, d: behaviour
    rows = [('axon', None, 'Axon signal\n(% of brightness)', 4.82, 0.85), ('run', None, 'Running\n(fraction)', 5.83, 0.46), ('face', None, 'Whisker-pad\nmotion (Δ)', 6.39, 0.46), ('pupil', None, 'Pupil area\n(Δ %)', 6.95, 0.46)]
    for r, (kind, _, lab, y, h) in enumerate(rows):
        axs = []
        for j, k in enumerate(KEYS):
            ax = box(fig, XC[j], y, CW, h); axs.append(ax)
            if kind == 'axon':
                d_ = day[k]; LF.lines(ax, np.vstack([p['course'] for p in parts[k]]), d_['c_lo'], d_['c_hi'], d_['c_mid'], COLS[k], lw=1.2)
                ax.axvspan(0.3, 2.5, color=WINC, alpha=0.18, lw=0, zorder=0); ax.axhline(0, color=PC.INK2, lw=0.5)
            else:
                tr, lo, hi, mid, _w = LF.band(parts[k], kind); LF.lines(ax, tr, lo, hi, mid, COLS[k], lw=1.0)
            ax.set_xlim(XMIN, XMAX); ax.set_xticks([-5, 0, 5, 10])
            if r < len(rows) - 1: ax.set_xticklabels([])
        lo_ = min(a.get_ylim()[0] for a in axs); hi_ = max(a.get_ylim()[1] for a in axs)
        for a in axs: a.set_ylim((-0.04, 1.04) if kind == 'run' else (lo_, hi_))
        axs[1].set_yticks(axs[0].get_yticks()); axs[1].set_ylim(axs[0].get_ylim()); axs[1].set_yticklabels([])
        text(fig, 0.34, y + h / 2, lab, rotation=90, linespacing=1.15)
    text(fig, (XC[0] + XC[1] + CW) / 2, 7.67, 'Time from disc onset (s)')
    both = tuple(plt.Line2D([], [], color=COLS[k], lw=1.2) for k in KEYS)
    fig.legend(handles=[both, Patch(fc=BAND), Patch(fc=WINC, alpha=0.3)], labels=['Disc trials (mean ± s.e.m.)', 'Random moments (95 % range)', 'Response window'], handler_map={tuple: HandlerTuple(ndivide=None, pad=0.4)},
               loc='center', bbox_to_anchor=((XC[0] + CW + GAP / 2) / W_IN, 1 - 4.66 / H_IN), ncol=3, handlelength=2.4, handletextpad=0.5, columnspacing=1.6, borderaxespad=0)
    letter('c', 4.66); letter('d', 5.76)

    # ------------------------------------------------------------------ e: coupling in the same recordings, f: response size
    ye, he = 8.08, 1.1
    axe = box(fig, ML, ye, 1.65, he); axf = box(fig, 3.45, ye, 2.9, he)
    for i, name in enumerate(COUPLE):
        o = cp[name]; k = SS.label(name)[:5]
        if 'skip' in o: axe.text(i, 0.02, 'n/a', ha='center'); continue
        axe.bar(i, o['r'], 0.55, color=COLS[k]); axe.plot([i - 0.275, i + 0.275], [o['chance']] * 2, color=PC.INK, lw=1.4)
    axe.axhline(0, color=PC.INK2, lw=0.5); axe.set_xticks(range(2)); axe.set_xticklabels(KEYS); axe.set_xlim(-0.55, 1.55); axe.set_ylim(0, 1.0); axe.set_yticks([0, 0.5, 1.0])
    axe.set_ylabel('Correlation with\nbehaviour state (r)')
    axe.legend(handles=[plt.Line2D([], [], color=PC.INK, lw=1.4, label='Chance (95th pct.)')], loc='upper right', handlelength=1.3, borderaxespad=0)
    for i, k in enumerate(KEYS):
        d_ = day[k]; axf.bar(i - 0.19, d_['mean'], 0.34, color=COLS[k]); axf.bar(i + 0.19, d_['sim_mean'], 0.34, color=RANDC); axf.plot([i + 0.19] * 2, [d_['sim_lo'], d_['sim_hi']], color=PC.INK, lw=1.0)
        axf.text(i, max(d_['mean'], d_['sim_hi']) + 0.8, 'P = %.3f' % d_['p'], ha='center', va='bottom', fontsize=6.5)
    axf.axhline(0, color=PC.INK2, lw=0.5); axf.set_xticks(range(2)); axf.set_xticklabels(KEYS); axf.set_xlim(-0.55, 1.75); axf.set_ylim(-9.5, 13.0); axf.set_yticks([-5, 0, 5, 10])
    axf.set_ylabel('Response\n(% of brightness)')
    axf.legend(handles=[Patch(fc=RANDC, label='Random moments\n(mean, 95 % range)')], loc='upper right', handlelength=1.3, borderaxespad=0)
    letter('e', ye - 0.18); letter('f', ye - 0.18, x=2.86)

    p = os.path.join(MF.OUT, 'fibre2_loom_paper.png'); fig.savefig(p, dpi=450); fig.savefig(p.replace('.png', '.pdf')); plt.close(fig); print(p)
    for k in KEYS: print(k, 'n', day[k]['n'], 'mean %+.2f' % day[k]['mean'], 'p %.3f' % day[k]['p'])
    for n in COUPLE: print(SS.label(n), 'r %+.2f chance %.2f' % (cp[n]['r'], cp[n]['chance']) if 'skip' not in cp[n] else cp[n]['skip'])


if __name__ == '__main__':
    main()
