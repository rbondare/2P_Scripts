"""Figure: the same axon (max-projection fibre 2, visible part) and the looming disc on 11-05 and 11-06.  (axon analysis/state_by_field)

    miniforge3\\python.exe -B fibre2_loom_figure.py      (needs fibre2_loom.pkl from fibre2_loom.py, core_rank2_geom.pkl from maxproj_fibre_core.py; Z: only read)

a  the axon, zoomed (max projection, suite2p ROIs used)
b  every expanding disc as a row (% of brightness, 0 = the 2 s before the onset), sorted by whether the mouse was running before / after the disc (strip on the left)
c  mean +- SEM of the discs and the chance band = the same measure at random moments with the same behaviour class (running / still before and after), 95 % range of equally many
d  behaviour at the discs (running, whisker-pad motion, pupil) with the same kind of chance band
e  r with the behaviour state in the SAME recordings (as the lick-task figure): coupling is gone on 11-06
f  size of the response (0.3-2.5 s after onset minus the 2 s before) against chance
Output  plots/state_by_field/maxproj_fibres/fibre2_loom.png (+ .pdf)
"""
import os, sys, pickle
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sbf
import sets as SS
import within as W
import fibres as FB
import same_axon_three_days as SA
import maxproj_fibres as MF
import maxproj_fibre_coupling as CP
import fibre2_loom as FL
import fibre2_three_days_figure as F3
from scipy import ndimage as ndi

OUT, A24 = MF.OUT, MF.A24
INK, INK2, BAND = F3.INK, F3.INK2, '#d9d9d9'
COLS = {'11-05': '#0072B2', '11-06': '#D55E00'}
GRID = W.TGRID; XMIN, XMAX = -5.0, 10.0
SHOW = (GRID > XMIN) & (GRID < XMAX)
LOOM = {'11-05': [A24 + '261105_1549'], '11-06': [A24 + '261106_1555', A24 + '261106_1604']}
CROP_REC = {'11-05': A24 + '261105_1549', '11-06': A24 + '261106_1604'}
COUPLE = [A24 + '261105_1549', A24 + '261106_1604']


def beh_cam(name):
    B = FB.usable(name)
    if B is None: return None
    tc = B['tc']; X = sbf.xs_vars(name, ['FacePadME', 'PupilArea', 'PupilBad'])
    face = np.log(np.maximum(np.asarray(X['FacePadME'], float), 1e-6)); pup = np.asarray(X.get('PupilArea', []), float); bad = np.asarray(X.get('PupilBad', []), float)
    pup = np.where((bad > 0) | (pup <= 0), np.nan, pup) if pup.size == tc.size and bad.size == tc.size else np.full(tc.size, np.nan)
    return dict(tc=tc, run=B['run'].astype(float), face=face, pupil=pup)


def align(sig, tc, t_ev, mode):
    ok = np.isfinite(sig); cs = np.r_[0, np.cumsum(np.where(ok, sig, 0.0))]; cn = np.r_[0, np.cumsum(ok)]; edges = np.r_[GRID - 0.25, GRID[-1] + 0.25]
    out = np.full((len(t_ev), len(GRID)), np.nan)
    for e, te in enumerate(t_ev):
        idx = np.searchsorted(tc, te + edges); n = cn[idx[1:]] - cn[idx[:-1]]; sm = cs[idx[1:]] - cs[idx[:-1]]; out[e] = np.where(n > 0, sm / np.maximum(n, 1), np.nan)
    base = np.nanmean(out[:, (GRID > -2.0) & (GRID < 0.0)], 1)[:, None]
    if mode == 'sub': out = out - base
    elif mode == 'rel': out = 100.0 * (out - base) / base
    return out


def behaviour_al(p):
    """aligned behaviour of the discs and of the random moments of each class, for one recording"""
    b = beh_cam(p['name']); p['al'] = {}; p['bank_al'] = {kl: {} for kl in p['bank']}
    for key in ('run', 'face', 'pupil'):
        mode = {'run': None, 'face': 'sub', 'pupil': 'rel'}[key]
        p['al'][key] = align(b[key], b['tc'], p['t_exp'], mode)
        for kl, bk in p['bank'].items(): p['bank_al'][kl][key] = align(b[key], b['tc'], bk['times'], mode)


def band(parts, key, n_sim=2000, seed=2):
    rng = np.random.default_rng(seed); acc = np.zeros((n_sim, len(GRID))); n = 0; trial = []
    for p in parts:
        trial.append(p['al'][key])
        for t in p['trials']:
            Bk = p['bank_al'][t['cls']][key]; j = rng.integers(0, len(Bk), n_sim); acc += np.nan_to_num(Bk[j]); n += 1
    acc /= n; w = (GRID > 0.3) & (GRID < 2.5); aw = np.nanmean(acc[:, w], 1); tr = np.vstack(trial)
    return tr, np.percentile(acc, 2.5, 0), np.percentile(acc, 97.5, 0), acc.mean(0), (float(np.nanmean(np.nanmean(tr, 0)[w])), float(np.percentile(aw, 2.5)), float(np.percentile(aw, 97.5)))


def lines(ax, tr, lo, hi, mid, col, lw=1.6):
    m = np.nanmean(tr, 0); n = np.sum(np.isfinite(tr), 0); se = np.nanstd(tr, 0) / np.sqrt(np.maximum(n, 1))
    ax.fill_between(GRID[SHOW], lo[SHOW], hi[SHOW], color=BAND, lw=0, zorder=1)
    ax.fill_between(GRID[SHOW], (m - se)[SHOW], (m + se)[SHOW], color=col, alpha=0.28, lw=0, zorder=2); ax.plot(GRID[SHOW], m[SHOW], color=col, lw=lw, zorder=3)
    ax.axvline(0, color=INK2, lw=0.7, ls=':', zorder=0)


def main():
    pk = pickle.load(open(FL.CACHE, 'rb')); res, day = pk['res'], pk['day']; geom = pickle.load(open(FL.CORE.replace('.pkl', '_geom.pkl'), 'rb'))
    z = pickle.load(open(MF.CACHE, 'rb')); tab = SS.sessions_table(); c = MF.summarise(None, z['cands'], z['names'], tab)[1]['rep']
    for name in res: behaviour_al(res[name])
    parts = {k: [res[n] for n in v] for k, v in LOOM.items()}
    # coupling in the same recordings
    cp = {}
    for i, name in enumerate(COUPLE): cp[name] = CP.one(c, geom['M'], name, i)
    keys = ['11-05', '11-06']
    fig = plt.figure(figsize=(12.5, 16.0))
    hr = [1.9, 1.9, 0.5, 2.3, 0.65, 1.5, 0.65, 0.75, 0.75, 0.75, 0.85, 1.75]
    gs = fig.add_gridspec(len(hr), 2, height_ratios=hr, hspace=0.12, wspace=0.16, left=0.085, right=0.975, top=0.885, bottom=0.075)

    # ------------------------------------------------------------------ a: crops
    top_a = []
    for j, k in enumerate(keys):
        name = CROP_REC[k]; o = res[name]; S = SA.C.Sess(name, SA.INV, rois=True); centre = geom['cen'] + o['d']; im, (yy, xx) = F3.crop(S, centre)
        mk = ndi.map_coordinates(F3.roi_image(S, o['rois']), [yy, xx], order=1, mode='constant'); cm = plt.get_cmap('gray').copy(); cm.set_bad('black')
        vmin, vmax = np.nanpercentile(im, 1), np.nanpercentile(im, 99.8); ext = [-F3.HX, F3.HX, F3.HY, -F3.HY]
        for row in (0, 1):
            ax = fig.add_subplot(gs[row, j]); F3.style_empty(ax); ax.imshow(im, cmap=cm, vmin=vmin, vmax=vmax, extent=ext, aspect='equal', interpolation='bilinear')
            if row == 1: ax.contour(np.linspace(-F3.HX, F3.HX, im.shape[1]), np.linspace(-F3.HY, F3.HY, im.shape[0]), mk, [0.5], colors='#ffd400', linewidths=1.0)
            if row == 0:
                top_a.append(ax); ax.plot([F3.HX - 7, F3.HX - 2], [F3.HY - 1.2, F3.HY - 1.2], color='w', lw=2); ax.text(F3.HX - 4.5, F3.HY - 1.8, '5 um', color='w', ha='center', va='bottom', fontsize=7)
            if j == 0: ax.annotate(['max projection', '+ suite2p ROIs\nused (yellow)'][row], xy=(0, 0.5), xycoords='axes fraction', xytext=(-6, 0), textcoords='offset points', ha='right', va='center', fontsize=7.5, color=INK2)
        nd = day[k]['n']; extra = '' if k == '11-05' else ' (+ 15:55)'
        top_a[-1].set_title('%s%s\n%d expanding discs' % (SS.label(name), extra, nd), fontsize=10, fontweight='bold', color=COLS[k], linespacing=1.5, pad=5)
    F3.head(fig, top_a[0], 'The same axon in the two recordings with looming discs of the same design (each crop on its own contrast)', 'a', dy=0.046)

    # discs that rise (response > 0) against the number expected from random moments with the same behaviour class
    npos = {}
    for k in keys:
        tot = 0.0; obs = 0; n = 0
        for p in parts[k]:
            for t in p['trials']:
                bk = p['bank'][t['cls']]['resp']; tot += float(np.nanmean(bk > 0)); obs += int(t['resp'] > 0); n += 1
        npos[k] = (obs, n, tot)
    # ------------------------------------------------------------------ b: single discs
    allc = np.concatenate([np.vstack([p['course'] for p in parts[k]])[:, SHOW].ravel() for k in keys]); L = float(np.ceil(np.nanpercentile(np.abs(allc), 97) / 5.0) * 5.0)
    first = None
    for j, k in enumerate(keys):
        sub = gs[3, j].subgridspec(1, 2, width_ratios=[0.07, 1], wspace=0.03); ax_s = fig.add_subplot(sub[0, 0]); ax = fig.add_subplot(sub[0, 1])
        trials = [(t, p) for p in parts[k] for t in p['trials']]; course = np.vstack([p['course'] for p in parts[k]])
        sv = lambda x: 1.0 if x >= 0.8 else 0.0 if x <= 0.2 else 0.5
        order = sorted(range(len(trials)), key=lambda i: (-sv(trials[i][0]['pre']), -sv(trials[i][0]['post']), trials[i][0]['t']))
        data = course[order][:, SHOW]; strip = np.array([[sv(trials[i][0]['pre']), sv(trials[i][0]['post'])] for i in order])
        im = ax.imshow(data, cmap='RdBu_r', vmin=-L, vmax=L, aspect='auto', extent=[XMIN, XMAX, len(order), 0], interpolation='nearest'); ax.axvline(0, color=INK, lw=0.8)
        ax_s.imshow(strip, cmap='Greys', vmin=0, vmax=1, aspect='auto', extent=[0, 2, len(order), 0], interpolation='nearest')
        for a_ in (ax, ax_s):
            for sp in a_.spines.values(): sp.set_visible(False)
        ax_s.set_xticks([0.5, 1.5]); ax_s.set_xticklabels(['before', 'after'], fontsize=6.5, rotation=90); ax_s.set_yticks([]); ax_s.tick_params(length=0, pad=1)
        ax.set_yticks([]); ax.set_xticks([-5, 0, 5, 10]); ax.tick_params(length=2.5, width=0.7); ax.set_xlabel('time from disc onset (s)', fontsize=7.5, labelpad=1)
        if j == 0: first = ax_s; ax_s.set_ylabel('discs', fontsize=7.5)
        if j == 1:
            cax = fig.add_axes([ax.get_position().x1 + 0.006, ax.get_position().y0, 0.007, ax.get_position().height]); cb = fig.colorbar(im, cax=cax); cb.set_label('% of brightness', fontsize=7); cb.ax.tick_params(labelsize=7, length=2)
        ax.text(0.01, 1.02, 'strip: black = running, grey = partly, white = still', transform=ax.transAxes, fontsize=6.5, color=INK2, va='bottom') if j == 0 else None
    F3.head(fig, first, 'Single discs (rows, sorted by running before / after): %d of %d rise after the onset on 11-05 (%.1f expected by chance), %d of %d on 11-06 (%.1f expected)' % (npos['11-05'][0], npos['11-05'][1], npos['11-05'][2], npos['11-06'][0], npos['11-06'][1], npos['11-06'][2]), 'b', dy=0.012)

    # ------------------------------------------------------------------ c: mean axon course
    first = None; summ = {}
    for j, k in enumerate(keys):
        ax = fig.add_subplot(gs[5, j]); course = np.vstack([p['course'] for p in parts[k]]); d_ = day[k]
        lines(ax, course, d_['c_lo'], d_['c_hi'], d_['c_mid'], COLS[k]); ax.axvspan(0.3, 2.5, color='#ffd400', alpha=0.18, lw=0, zorder=0)
        ax.set_xlim(XMIN, XMAX); ax.axhline(0, color=INK2, lw=0.6); ax.set_xticks([-5, 0, 5, 10]); ax.tick_params(length=2.5, width=0.7); [ax.spines[s].set_visible(False) for s in ('top', 'right')]
        ax.set_ylabel('axon (% of brightness)' if j == 0 else '', fontsize=7.5)
        if j == 0: first = ax
        ax.set_xlabel('time from disc onset (s)', fontsize=7.5, labelpad=1)
    ylo = min(a.get_ylim()[0] for a in fig.axes[-2:]); yhi = max(a.get_ylim()[1] for a in fig.axes[-2:])
    for a in fig.axes[-2:]: a.set_ylim(ylo, yhi)
    F3.head(fig, first, 'Mean axon peaks about 1 s after the disc: window mean %+.1f %% (p %.3f) on 11-05 and %+.1f %% (p %.3f) on 11-06,\nagainst random moments with the same behaviour (grey = 95 %% range; yellow = response window)' % (day['11-05']['mean'], day['11-05']['p'], day['11-06']['mean'], day['11-06']['p']), 'c', dy=0.006)

    # ------------------------------------------------------------------ d: behaviour at the discs
    first = None; bw = {}
    for r, (key, nm, lab) in enumerate((('run', 'running', 'running\n(share of discs)'), ('face', 'face', 'whisker pad\nmotion (change)'), ('pupil', 'pupil', 'pupil area\n(change, %)'))):
        for j, k in enumerate(keys):
            ax = fig.add_subplot(gs[7 + r, j]); tr, lo, hi, mid, wn = band(parts[k], key); bw[(k, key)] = wn; lines(ax, tr, lo, hi, mid, COLS[k], lw=1.3); ax.set_xlim(XMIN, XMAX)
            ax.set_xticks([-5, 0, 5, 10] if r == 2 else []); ax.tick_params(length=2.5, width=0.7, labelsize=7.5); [ax.spines[s].set_visible(False) for s in ('top', 'right')]
            if r == 2: ax.set_xlabel('time from disc onset (s)', fontsize=7.5, labelpad=1)
            if j == 0: ax.set_ylabel(lab, fontsize=7.5); first = first or ax
            if key == 'run': ax.set_ylim(-0.02, 1.02)
    F3.head(fig, first, 'The pupil dilates in the same window: %+.0f %% on 11-05 (random moments %+.0f to %+.0f) and %+.0f %% on 11-06 (%+.0f to %+.0f),\nso the axon rise cannot be told apart from this arousal response' % (bw[('11-05', 'pupil')] + bw[('11-06', 'pupil')]), 'd', dy=0.006)

    # ------------------------------------------------------------------ e: coupling in the same recordings, f: response size
    axe = fig.add_subplot(gs[11, 0]); axf = fig.add_subplot(gs[11, 1])
    for i, name in enumerate(COUPLE):
        o = cp[name]; k = SS.label(name)[:5]
        if 'skip' in o: axe.text(i, 0.02, 'n/a', ha='center'); continue
        axe.bar(i, o['r'], 0.55, color=COLS[k]); axe.plot([i - 0.275, i + 0.275], [o['chance']] * 2, color=INK, lw=1.8)
        axe.text(i, o['r'] + (0.02 if o['r'] >= 0 else -0.02), '%+.2f' % o['r'], ha='center', va='bottom' if o['r'] >= 0 else 'top', fontsize=8.5)
    axe.axhline(0, color=INK2, lw=0.6); axe.set_xticks(range(2)); axe.set_xticklabels(['%s\n(%.0f min)' % (SS.label(n), cp[n]['n'] / 60) for n in COUPLE], fontsize=8); axe.set_xlim(-0.6, 1.6); axe.set_ylim(-0.35, 1.0)
    axe.set_ylabel('r with behaviour state', fontsize=7.5); [axe.spines[s].set_visible(False) for s in ('top', 'right')]
    for i, k in enumerate(keys):
        d_ = day[k]; axf.bar(i - 0.2, d_['mean'], 0.36, color=COLS[k]); axf.bar(i + 0.2, d_['sim_mean'], 0.36, color='#c4c4c4'); axf.plot([i + 0.2] * 2, [d_['sim_lo'], d_['sim_hi']], color=INK, lw=1.4)
        axf.text(i - 0.2, d_['mean'] + 0.4, '%+.1f' % d_['mean'], ha='center', va='bottom', fontsize=8.5); axf.text(i + 0.2, d_['sim_hi'] + 0.4, 'random\nmoments', ha='center', va='bottom', fontsize=7, color=INK2)
    axf.axhline(0, color=INK2, lw=0.6); axf.set_xticks(range(2)); axf.set_xticklabels(['%s\n%d discs   p = %.3f' % (SS.label(LOOM[k][-1])[:5], day[k]['n'], day[k]['p']) for k in keys], fontsize=8); axf.set_xlim(-0.6, 1.6)
    axf.set_ylabel('response, 0.3-2.5 s after onset\n(% of brightness)', fontsize=7.5); [axf.spines[s].set_visible(False) for s in ('top', 'right')]
    axf.set_ylim(-9.5, 12.5)
    for ax_, tt, ltr in ((axe, 'r with behaviour in these same recordings:\n%+.2f (chance %.2f) on 11-05, %+.2f (chance %.2f) on 11-06' % (cp[COUPLE[0]]['r'], cp[COUPLE[0]]['chance'], cp[COUPLE[1]]['r'], cp[COUPLE[1]]['chance']), 'e'), (axf, 'Response to the disc: %+.1f %% on 11-05, %+.1f %% on 11-06\n(grey = random moments with the same behaviour, line = 95 %% range)' % (day['11-05']['mean'], day['11-06']['mean']), 'f')):
        pos = ax_.get_position(); fig.text(pos.x0 - 0.07, pos.y1 + 0.012, ltr, fontsize=15, fontweight='bold', va='bottom'); ax_.set_title(tt, fontsize=9.5, fontweight='bold', loc='left', pad=8, linespacing=1.4)

    rn = {k: day[k] for k in keys}
    fig.text(0.085, 0.006, 'Same stimulus on both days (looming disc, version 4: speed 1, start radius 2, max 250; 11-06 15:55 block 1, a different version, is left out). Axon = mean of the suite2p ROIs on the visible part (11-05: 10; 11-06: 9 on 15:55, 5 on 16:04). '
             'Response = F - Fneu (the screen leaks light into the detector) in 0.3-2.5 s after onset minus the 2 s before. Random moments are drawn from the same recording with the same behaviour class before / after the onset (running >= 80 % or still <= 20 % of the 3 s). '
             'No looming recording exists for 11-09; on 11-23 the fibre was not found.', fontsize=7, color=INK2, wrap=True, va='bottom')
    fig.suptitle('The same axon also answers the looming disc on 11-06, the day it no longer follows behaviour\n(on 11-05 the answer is larger but rests on a few discs)', fontsize=13, fontweight='bold', y=0.996, va='top')
    p = os.path.join(OUT, 'fibre2_loom.png'); fig.savefig(p, dpi=170); fig.savefig(p.replace('.png', '.pdf')); plt.close(fig); print(p)
    for k in keys: print(k, 'n', day[k]['n'], 'mean %+.2f' % day[k]['mean'], 'chance %+.2f (%+.2f..%+.2f)' % (day[k]['sim_mean'], day[k]['sim_lo'], day[k]['sim_hi']), 'p %.3f' % day[k]['p'])
    for n in COUPLE: print(SS.label(n), 'r %+.2f chance %.2f' % (cp[n]['r'], cp[n]['chance']) if 'skip' not in cp[n] else cp[n]['skip'])


if __name__ == '__main__':
    main()
