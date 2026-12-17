"""The axon of fibre2_summary_figure.py in 25-min windows, at fine time bins: first 25 min of 11-05 / 11-06 / 11-09 and the LAST 25 min of 11-06.  (axon analysis/state_by_field)

    miniforge3\\python.exe -B fibre2_first25_figure.py      (same inputs as fibre2_summary_figure.py; Z: only read)

Bins of 0.2 s; axon trace smoothed with a 0.1 s Gaussian (the 1 s figure uses 0.5 s, which would hide anything faster).  Behaviour state built as before (PC1 of running,
whisker pad, pupil advanced 1 s, each minus its running median over +-150 s (a 5 min window)), over the whole recording, then cut into the windows.  r and chance inside each window.
11-06 'last 25 min' = 70-95 min: everything from 95 min on fails the drift / brightness rule.
Output  plots/state_by_field/maxproj_fibres/fibre2_first25.png + .pdf, and the numbers on screen
"""
import os, sys
import numpy as np
from scipy import ndimage as ndi
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'paper'))
import paper_common as PC                      # puts the analysis folders on the path: keep before the next imports
import sbf
import sets as SS
import within as W
import fibres as FB
import pauses_look as PL
import maxproj_fibre_coupling as CP
import fibre2_three_days_figure as T3

DT, SMOOTH = 0.2, 0.1
RUNGREY = T3.RUNGREY
LAST_COL = '#7a3000'
WINDOWS = [('11-05, minutes 0-23', 0, 0, 1500, T3.COL[0], '-'), ('11-06, first 25 min (0-25)', 1, 0, 1500, T3.COL[1], '-'),
           ('11-06, last 25 min (70-95)', 1, 4200, 5700, LAST_COL, '--'), ('11-09, minutes 0-25', 2, 0, 1500, T3.COL[2], '-')]


def binned(v, t, n, dt):
    """mean of v in n bins of dt seconds; NaN unless more than half of the samples of a bin are finite (as pauses_look.bins)"""
    ok = np.isfinite(v); cs = np.r_[0.0, np.cumsum(np.where(ok, v, 0.0))]; cn = np.r_[0, np.cumsum(ok)]
    e = np.searchsorted(t, np.arange(n + 1) * dt); cnt = cn[e[1:]] - cn[e[:-1]]; tot = e[1:] - e[:-1]
    return np.where(cnt > 0.5 * np.maximum(tot, 1), (cs[e[1:]] - cs[e[:-1]]) / np.maximum(cnt, 1), np.nan)


def load(name, rois, dt, smooth):
    """axon (% of local brightness), behaviour state and its parts in bins of dt, whole recording"""
    R = W.load(name); nfr = len(R['t']); n = int(R['t'][-1] / dt); dd = sbf.bq.s2p_dir(name); dark = sbf.dark_level(name)
    F = np.load(os.path.join(dd, 'F.npy'), mmap_mode='r'); Fn = np.load(os.path.join(dd, 'Fneu.npy'), mmap_mode='r')
    old = sbf.SMOOTH_S; sbf.SMOOTH_S = smooth
    sig = np.mean([sbf.trace(F[i, :nfr], Fn[i, :nfr], R['fs'], dark) for i in rois], 0); sbf.SMOOTH_S = old
    t_bin = (np.arange(n) + 0.5) * dt
    good = ~R['bad5'][np.minimum((t_bin // 300).astype(int), len(R['bad5']) - 1)]
    axon = np.where(good, binned(sig, R['t'], n, dt), np.nan)
    B = FB.usable(name); tc = B['tc']; X = sbf.xs_vars(name, ['FacePadME', 'PupilArea', 'PupilBad'])
    face = np.log(np.maximum(np.asarray(X['FacePadME'], float), 1e-6))
    pup = np.asarray(X['PupilArea'], float); pup = np.where((np.asarray(X['PupilBad'], float) > 0) | (pup <= 0), np.nan, pup)
    run, f, p = binned(B['run'].astype(float), tc, n, dt), binned(face, tc, n, dt), binned(pup, tc, n, dt)
    lead = int(round(1.0 / dt))
    parts = [PL.slow_removed(run, dt), PL.slow_removed(f, dt), PL.slow_removed(np.r_[p[lead:], [np.nan] * lead], dt)]
    M = np.array([v for v in parts if np.isfinite(v).sum() > 200]); ok = np.isfinite(M).all(0)
    Z = np.where(ok, (M - M[:, ok].mean(1, keepdims=True)) / (M[:, ok].std(1, keepdims=True) + 1e-12), 0.0)
    u = np.linalg.svd(Z[:, ok], full_matrices=False)[0]; pc = u[:, 0] if u[0, 0] >= 0 else -u[:, 0]
    return dict(axon=axon, state=np.where(ok, pc @ Z, np.nan), run=run, face=f, pupil=p)


def link(x, y, dt, seed, n_shift=500):
    """pauses_look.link for any bin width: best r over lags -2..+3 s, 95th percentile of the same after circular shifts >= 60 s, the lag (s, + = behaviour later)"""
    rng = np.random.default_rng(seed); ks = np.arange(int(round(-2 / dt)), int(round(3 / dt)) + 1); edge = int(round(60 / dt))
    ok = np.isfinite(x) & np.isfinite(y)
    x = np.where(ok, x - x[ok].mean(), 0.0); y = np.where(ok, y - y[ok].mean(), 0.0)
    x = x / (np.sqrt((x ** 2).sum()) + 1e-12); y = y / (np.sqrt((y ** 2).sum()) + 1e-12)
    Y = np.array([np.roll(y, -k) for k in ks]); got = Y @ x; best = int(np.argmax(np.abs(got)))
    null = [np.max(np.abs(Y @ np.roll(x, int(rng.integers(edge, len(x) - edge))))) for _ in range(n_shift)]
    return float(got[best]), float(np.percentile(null, 95)), float(ks[best] * dt)


def deciles(x, y, dt, rng, nb=300):
    """mean state and mean axon (95 % interval from resampling 60-s blocks) in each tenth of the state; x = state (lag applied), y = axon"""
    ok = np.isfinite(x) & np.isfinite(y); q = np.percentile(x[ok], np.linspace(0, 100, 11)); idx = np.where(ok, np.clip(np.digitize(x, q[1:-1]), 0, 9), -1)
    blk = (np.arange(len(x)) * dt // 60).astype(int); nbk = blk.max() + 1; S = np.zeros((nbk, 10)); N = np.zeros((nbk, 10))
    for k in range(10):
        m = idx == k; np.add.at(S[:, k], blk[m], y[m]); np.add.at(N[:, k], blk[m], 1)
    est = lambda w: (w @ S) / np.maximum(w @ N, 1)
    boot = np.array([est(np.bincount(rng.integers(0, nbk, nbk), minlength=nbk).astype(float)) for _ in range(nb)])
    return np.array([x[idx == k].mean() for k in range(10)]), est(np.ones(nbk)), np.percentile(boot, 2.5, 0), np.percentile(boot, 97.5, 0)


def main():
    res, geom, days = T3.load(); PC.style(); rng = np.random.default_rng(3)
    # check: at 1 s bins and 0.5 s smoothing the functions here must give the r of the figure
    coarse = [load(d['name'], d['o']['rois'], 1.0, 0.5) for d in days]
    for d, c in zip(days, coarse):
        r = link(c['axon'], c['state'], 1.0, 0)[0]
        print('check %s: r %+.3f here, %+.3f in the figure' % (SS.label(d['name']), r, d['o']['r'])); assert abs(r - d['o']['r']) < 0.02
    fine = [load(d['name'], d['o']['rois'], DT, SMOOTH) for d in days]

    cut = []
    for k, (label, di, a, b, col, ls) in enumerate(WINDOWS):
        D = fine[di]; s = slice(int(round(a / DT)), int(round(b / DT))); w = {key: v[s] for key, v in D.items()}
        run = np.nan_to_num(w['run']) > 0.5
        r, ch, lag = link(w['axon'], w['state'], DT, k)
        rr, rch, _ = link(np.where(run, w['axon'], np.nan), np.where(run, w['state'], np.nan), DT, k + 100)
        c = {key: v[a:b] for key, v in coarse[di].items()}; r1, ch1, _ = link(c['axon'], c['state'], 1.0, k)
        lab, nstop = ndi.label(~run); still = ~run & np.isfinite(w['axon'])
        dur = np.bincount(lab)[1:] * DT
        print('%-28s stopped %.0f s in all, median stop %.1f s, longest %.0f s' % (label, dur.sum(), np.median(dur), dur.max()))
        w.update(label=label, col=col, ls=ls, r=r, ch=ch, lag=lag, rr=rr, rch=rch)
        cut.append(w)
        print('%-28s 0.2 s: r %+.2f (chance %.2f, lag %+.1f s), running only %+.2f (%.2f) | 1 s: r %+.2f (%.2f) | running %.0f %%, %d stops | axon running %+.1f, stopped %+.1f | axon SD %.1f' % (
            label, r, ch, lag, rr, rch, r1, ch1, 100 * run.mean(), nstop, np.nanmean(w['axon'][run]), np.nanmean(w['axon'][still]) if still.sum() else np.nan, np.nanstd(w['axon'])))

    w = cut[2]; tm = (np.arange(len(w['axon'])) + 0.5) * DT / 60; drop = (tm < 1.0) | ((tm > 15.5) & (tm < 17.8))
    r = link(np.where(drop, np.nan, w['axon']), np.where(drop, np.nan, w['state']), DT, 2)[:2]
    print('11-06 last window without minutes 0-1 and 15.5-17.8 (pupil jumps): r %+.2f (chance %.2f)' % r)

    W_IN, H_IN = 13.0, 15.9
    fig = plt.figure(figsize=(W_IN, H_IN))
    box = lambda x, y, wd, h: fig.add_axes([x / W_IN, 1 - (y + h) / H_IN, wd / W_IN, h / H_IN])
    text = lambda x, y, s, **kw: fig.text(x / W_IN, 1 - y / H_IN, s, **{'ha': 'center', 'va': 'center', **kw})
    LEFT, TW = 1.15, 11.35
    lo = min(np.nanpercentile(w['axon'], 0.05) for w in cut); hi = max(np.nanpercentile(w['axon'], 99.95) for w in cut)
    slo = min(np.nanpercentile(w['state'], 0.5) for w in cut); shi = max(np.nanpercentile(w['state'], 99.8) for w in cut)

    # ------------------------------------------------------------------ a: traces
    text(0.08, 0.14, 'a', fontsize=13, fontweight='bold', ha='left')
    y = 0.12
    for i, w in enumerate(cut):
        di = WINDOWS[i][1]; t = (np.arange(len(w['axon'])) + 0.5) * DT / 60
        text(LEFT, y + 0.08, w['label'], ha='left', fontsize=9, fontweight='bold', color=w['col']); y += 0.19
        run = np.nan_to_num(w['run']) > 0.5; edges = np.flatnonzero(np.diff(np.r_[0, run.astype(int), 0])) * DT / 60
        for key, name, hh in (('axon', 'Axon', 0.85), ('state', 'Behaviour state', 0.45), ('face', 'Whisker pad', 0.35), ('pupil', 'Pupil', 0.35)):
            ax = box(LEFT, y, TW, hh); T3.style_empty(ax)
            for e0, e1 in zip(edges[::2], edges[1::2]): ax.axvspan(e0, e1, color=RUNGREY, lw=0, zorder=0)
            ax.plot(t, w[key], color={'axon': w['col'], 'state': PC.INK}.get(key, PC.INK2), lw=0.45); ax.set_xlim(0, 25)
            if key == 'axon':
                ax.set_ylim(lo, hi)
                if i == 0:
                    ax.plot([25.12] * 2, [0, 20], color=PC.INK, lw=1.5, clip_on=False, solid_capstyle='butt'); ax.annotate('20 %', xy=(25.2, 10), va='center', fontsize=7.5, annotation_clip=False)
            elif key == 'state': ax.set_ylim(slo, shi)
            else:
                both = fine[di][key]; ax.set_ylim(np.nanmin(both), np.nanpercentile(both, 99.8))          # one scale per recording
            text(LEFT - 0.08, y + hh / 2, name, ha='right', fontsize=8)
            y += hh + 0.02
        y += 0.08
    ax.spines['bottom'].set_visible(True); ax.set_xticks(np.arange(0, 26, 5)); ax.set_xlabel('Time in window (min)')
    fig.legend(handles=[Patch(fc=RUNGREY, label='Running')], loc='center right', bbox_to_anchor=((LEFT + TW) / W_IN, 1 - 0.2 / H_IN), handlelength=1.2, borderaxespad=0)

    # ------------------------------------------------------------------ b: scatter
    yb = y + 0.62; hb = 2.3; gap = 0.14; sw = (TW - 3 * gap) / 4
    text(0.08, yb - 0.25, 'b', fontsize=13, fontweight='bold', ha='left')
    pts = [(np.roll(w['state'], -int(round(w['lag'] / DT))), w['axon']) for w in cut]
    xlim = [min(np.nanpercentile(x, 0.5) for x, _ in pts) - 0.2, max(np.nanpercentile(x, 99.7) for x, _ in pts) + 0.2]
    ylim = [min(np.nanpercentile(v, 0.3) for _, v in pts) - 2, max(np.nanpercentile(v, 99.5) for _, v in pts) + 16]
    for i, (w, (x, v)) in enumerate(zip(cut, pts)):
        ax = box(LEFT + i * (sw + gap), yb, sw, hb); ok = np.isfinite(x) & np.isfinite(v)
        ax.scatter(x[ok], v[ok], s=1.2, color=w['col'], alpha=0.12, lw=0, rasterized=True)
        mx, my, l_, h_ = deciles(x, v, DT, rng); slope, icpt = np.polyfit(x[ok], v[ok], 1); xf = np.percentile(x[ok], [0.5, 99.5])
        ax.plot(xf, icpt + slope * xf, color=PC.INK, lw=1.2, zorder=3)
        ax.errorbar(mx, my, yerr=[my - l_, h_ - my], fmt='o', ms=4, mfc=PC.INK, mec='white', mew=0.5, ecolor=PC.INK, elinewidth=0.9, zorder=4)
        ax.set_xlim(*xlim); ax.set_ylim(*ylim); ax.set_title(w['label'], fontsize=8.5, fontweight='bold', color=w['col'])
        ax.text(0.03, 0.97, ('r = %.2f (chance %.2f)\nrunning only: %.2f (%.2f)' % (w['r'], w['ch'], w['rr'], w['rch'])).replace('-0.', '−0.'), transform=ax.transAxes, va='top', fontsize=7.5)
        if i == 0: ax.set_ylabel('Axon activity (% of brightness)')
        else: ax.set_yticklabels([])
    text(LEFT + TW / 2, yb + hb + 0.33, 'Behaviour state (a.u.)', fontsize=8)

    # ------------------------------------------------------------------ c: cross-correlogram
    yc = yb + hb + 0.75; hc = H_IN - yc - 0.45
    text(0.08, yc - 0.15, 'c', fontsize=13, fontweight='bold', ha='left')
    ax = box(LEFT, yc, TW, hc); ks = np.arange(int(round(-30 / DT)), int(round(30 / DT)) + 1)
    for w in cut:
        a, st = w['axon'], w['state']; n = len(a); cc = []
        for k in ks:                                                  # axon at t against behaviour at t + k
            xa = a[max(0, -k): n - max(0, k)]; sb = st[max(0, k): n - max(0, -k)]; f = np.isfinite(xa) & np.isfinite(sb); cc.append(np.corrcoef(xa[f], sb[f])[0, 1])
        ax.plot(ks * DT, cc, color=w['col'], lw=1.5, ls=w['ls'], label=w['label'])
    ax.axhline(0, color=PC.INK2, lw=0.6); ax.axvline(0, color=PC.INK2, lw=0.6, ls=':'); ax.set_xlim(-30, 30)
    ax.set_xlabel('Behaviour time relative to axon (s)'); ax.set_ylabel('Correlation (r)'); ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.01), ncol=4, borderaxespad=0)

    p = os.path.join(CP.OUT, 'fibre2_first25.png'); fig.savefig(p, dpi=220); fig.savefig(p.replace('.png', '.pdf'), dpi=300); plt.close(fig); print(p)


if __name__ == '__main__':
    main()
