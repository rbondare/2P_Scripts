"""Does the signal of a max-projection fibre follow behaviour, recording by recording?  (axon analysis/state_by_field)

    miniforge3\\python.exe -B maxproj_fibre_coupling.py          (needs maxproj_fibres.pkl from maxproj_fibres.py; Z: only read)

Fibres: ranks 1 and 2 of plots/state_by_field/maxproj_fibres (confirmed by the user by eye on the crops; rank 3 dropped by the user: not an axon).
Recordings: the lick-task recordings of 11-04, 11-05 (two), 11-06, 11-09, 11-11 (two), the same task on all of them; a recording where the fibre was not accepted (maxproj_fibres status) is left out.
1. The fibre outline (ridge mask of its source recording, dilated by 0.5 um) is moved onto each recording with the local match shift (whole-field shift if the local match was not accepted).
2. suite2p ROIs of that recording (accepted ones if there are any, else all) with >= 50 % of their pixels inside the moved outline are the fibre.
3. Trace = mean of the ROI traces (sbf.trace, % of brightness), 1-s bins.  Behaviour = state (PC1 of running, face, pupil; why_1106_blocks_analysis.state_trace), the same as the three checks.
   r = best of lags -2..+3 s, chance = 95th percentile after circular shifts >= 60 s (pauses_look.link).  Also inside the seconds with the mouse running only.
Output  plots/state_by_field/maxproj_fibres/  coupling.txt, coupling.csv, coupling_bars.png
"""
import os, sys, csv, pickle
import numpy as np
from scipy import ndimage as ndi
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sbf
import sets as SS
import within as W
import pauses_look as PL
import fibres as FB
import same_axon_three_days as SA
import maxproj_fibres as MF

OUT, G, A24 = MF.OUT, MF.G, MF.A24
RANKS = (1, 2)
RECS = [A24 + r for r in '261104_1540 261105_1423 261105_1520 261106_1317 261109_1506 261111_1452 261111_1626'.split()]
DAYCOL = {'261104': '#6a5acd', '261105': '#0072B2', '261106': '#D55E00', '261109': '#CC79A7', '261111': '#009E73'}
INK, INK2 = '#1a1a1a', '#666666'
MIN_SHARE, MIN_PX = 0.5, 5
CACHE = os.path.join(sbf.CACHE, 'maxproj_fibre_coupling.pkl')


def log(t):
    print(t, flush=True); open(os.path.join(OUT, 'coupling.txt'), 'a').write(t + '\n')


def shift_for(c, name):
    if name == c['src']: return np.zeros(2), 'source recording'
    m = c['res'].get(name)
    if m is not None and m['status'] in ('ok', 'unverified'): return m['d'], 'local match r %.2f' % m['r']
    return -SA.global_shift(c['src'], name), 'whole-field shift'


def dense_mask(c):
    M = np.zeros((c['ii'].max() + 4, c['jj'].max() + 4), bool); M[c['ii'], c['jj']] = True
    return ndi.binary_dilation(M, iterations=1)


def rois_on(S, M, d):
    """suite2p ROIs of Sess S with >= MIN_SHARE of their pixels inside mask M (grid of the source recording) moved by d (um): [(roi, share, accepted, n pixels inside, area um2)]"""
    out = []
    for j, s in enumerate(S.stat):
        yy = np.asarray(s['ypix'], int); xx = np.asarray(s['xpix'], int)
        gi = np.round((yy * S.py - d[0]) / G).astype(int); gj = np.round((xx * S.px - d[1]) / G).astype(int)
        ok = (gi >= 0) & (gj >= 0) & (gi < M.shape[0]) & (gj < M.shape[1]); n_in = int(M[gi[ok], gj[ok]].sum())
        if n_in >= MIN_PX and n_in / len(yy) >= MIN_SHARE: out.append((j, n_in / len(yy), bool(S.accepted[j]), n_in, len(yy) * S.py * S.px))
    return sorted(out, key=lambda t: -t[3])


def r_at(x, y, lag):
    ys = np.roll(y, -int(lag)); ok = np.isfinite(x) & np.isfinite(ys)
    return float(np.corrcoef(x[ok], ys[ok])[0, 1]) if ok.sum() >= 200 and x[ok].std() > 0 and ys[ok].std() > 0 else np.nan


def one(c, M, name, k):
    d, how = shift_for(c, name)
    m = c['res'].get(name)
    if name != c['src'] and (m is None or m['status'] != 'ok'): return dict(name=name, skip='fibre not accepted here (%s)' % ('outside the field' if m is None else 'visible %.2f, r %.2f, %s' % (m['vis_ratio'], m['r'], m['status'])), how=how)
    if FB.usable(name) is None: return dict(name=name, skip='no usable behaviour record (camera frame drops / excluded)', how=how)
    S = SA.C.Sess(name, SA.INV, rois=True); under = rois_on(S, M, d)
    if not under: return dict(name=name, skip='no suite2p ROI under the fibre', how=how)
    acc = [u for u in under if u[2]]; use = acc if acc else under; rois = [u[0] for u in use]
    R = W.load(name); n = int(R['t'][-1]); fs = R['fs']; nfr = len(R['t'])
    dark = sbf.dark_level(name); dd = sbf.bq.s2p_dir(name)
    F = np.load(os.path.join(dd, 'F.npy'), mmap_mode='r'); Fn = np.load(os.path.join(dd, 'Fneu.npy'), mmap_mode='r')
    per = [sbf.trace(F[i, :nfr], Fn[i, :nfr], fs, dark) for i in rois]
    good = ~R['bad5'][np.minimum((np.arange(n) // 300).astype(int), len(R['bad5']) - 1)]
    x1 = np.where(good, PL.bins(np.mean(per, 0), R['t'], n), np.nan)
    xr = [np.where(good, PL.bins(p, R['t'], n), np.nan) for p in per]
    beh = SA.behaviour(name, n); st = beh['state']; run = np.nan_to_num(beh['run']) > 0.5
    r, ch, lag = SA.link_stats(x1, st, seed=k); rr, rch, rlag = SA.link_stats(x1, st, mask=run, seed=k + 100)
    roi_r = [r_at(x, st, lag) for x in xr]
    return dict(name=name, how=how, d=d, rois=rois, accepted=[bool(S.accepted[i]) for i in rois], n_under=len(under), n_acc_under=len(acc), area=float(sum(u[4] for u in use)),
                share=[round(u[1], 2) for u in use], n=n, good_pct=100 * float(good.mean()), r=r, chance=ch, lag=lag, r_run=rr, chance_run=rch, pct_run=100 * float(run.mean()),
                sd_pct=float(np.nanstd(x1)), state_sd=float(np.nanstd(st)), state_sd_run=float(np.nanstd(np.where(run, st, np.nan))), roi_r=roi_r, x1=x1, state=st, run=run)


def bars(res, rows):
    chk = {r['recording']: r for r in csv.DictReader(open(os.path.join(sbf.OUT, 'three_checks', 'checks.csv')))}
    fig, axs = plt.subplots(len(RANKS), 1, figsize=(12.5, 4.6 * len(RANKS)), sharey=True)
    for ax, rank in zip(np.atleast_1d(axs), RANKS):
        for i, name in enumerate(RECS):
            o = res[rank].get(name)
            if o is None or 'skip' in o: ax.text(i, 0.02, 'fibre not\nfound', ha='center', fontsize=8, color=INK2); continue
            col = DAYCOL[name[11:17]]
            ax.bar(i, o['r'], 0.62, color=col); ax.plot([i - 0.31, i + 0.31], [o['chance']] * 2, color=INK, lw=1.8)
            ax.text(i, o['r'] + (0.02 if o['r'] >= 0 else -0.02), '%+.2f' % o['r'], ha='center', va='bottom' if o['r'] >= 0 else 'top', fontsize=8.5)
            rec_r = chk.get(SS.label(name), {}).get('r')
            if rec_r not in (None, '', 'nan'): ax.plot(i + 0.44, float(rec_r), marker='D', ms=5, mfc='white', mec=INK2, ls='none')
        ax.axhline(0, color=INK2, lw=0.6); ax.set_xticks(range(len(RECS))); ax.set_ylim(-0.25, 0.8)
        ax.set_xticklabels(['%s\n%s' % (SS.label(n), ('%d ROIs, running %.0f %%' % (len(res[rank][n]['rois']), res[rank][n]['pct_run'])) if n in res[rank] and 'skip' not in res[rank][n] else 'fibre not found') for n in RECS], fontsize=8)
        ax.set_ylabel('r with behaviour state'); [ax.spines[s].set_visible(False) for s in ('top', 'right')]
        ax.set_title(TITLE[rank], fontsize=9, loc='left', wrap=True)
    fig.suptitle('Black tick = chance (95th percentile after shifting the behaviour in time); diamond = mean of ALL axons of that recording (three checks)', fontsize=9, y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.97)); fig.savefig(os.path.join(OUT, 'coupling_bars.png'), dpi=110); plt.close(fig)


TITLE = {1: 'Fibre 1 (thin beaded vertical axon): strong link on 11-04 (+0.71), weaker on every later recording (+0.56, +0.29, +0.15 on 11-06, +0.16 / +0.14 on 11-11); not found on 11-09',
         2: 'Fibre 2 (beaded arm of the hooked axon): follows behaviour on 11-04 / 11-05 (+0.30 to +0.41), at chance on 11-06 (-0.05), back on 11-09 (+0.20), at or barely above chance on 11-11 (+0.06, +0.16)'}


def main():
    open(os.path.join(OUT, 'coupling.txt'), 'w').write('')
    z = pickle.load(open(MF.CACHE, 'rb')); tab = SS.sessions_table()
    rows = MF.summarise(None, z['cands'], z['names'], tab)
    if '--cached' in sys.argv and os.path.isfile(CACHE): res = pickle.load(open(CACHE, 'rb'))
    else:
        res = {}
        for rank in RANKS:
            c = rows[rank - 1]['rep']; M = dense_mask(c); res[rank] = {}
            for k, name in enumerate(RECS):
                res[rank][name] = one(c, M, name, k); print('done rank %d %s' % (rank, SS.label(name)), flush=True)
        pickle.dump(res, open(CACHE, 'wb'))
    log('fibre outline = ridge mask of the max projection (rank 1: 11-04 15:40, rank 2: 11-11 14:52), moved with the local match shift; suite2p ROIs with >= %.0f %% of their pixels inside' % (100 * MIN_SHARE))
    log('r = best lag -2..+3 s with the behaviour state, chance = 95th percentile of circular shifts; run = only the seconds the mouse runs\n')
    out = open(os.path.join(OUT, 'coupling.csv'), 'w', newline=''); w = csv.writer(out)
    w.writerow(['rank', 'recording', 'placed_by', 'n_roi_used', 'n_accepted', 'area_um2', 'r', 'chance', 'lag_s', 'r_running_only', 'chance_running', 'pct_running', 'axon_sd_pct', 'state_sd', 'state_sd_running', 'median_roi_r', 'min_roi_r', 'max_roi_r', 'minutes_good'])
    for rank in RANKS:
        c = rows[rank - 1]['rep']; log('FIBRE %d  (%.0f um, source %s)' % (rank, c['length'], SS.label(c['src'])))
        log('recording      placed by           ROIs(acc)  area   r      chance  lag  r run   chance  %run  axon SD  state SD (all/run)  per-ROI r median [min, max]')
        for name in RECS:
            o = res[rank][name]
            if 'skip' in o: log('%-13s %s' % (SS.label(name), o['skip'])); continue
            rr = np.array(o['roi_r'], float)
            log('%-13s %-19s %3d(%2d)  %5.1f  %+.2f  %.2f   %+d   %+.2f  %.2f   %3.0f   %5.1f %%   %.2f / %.2f          %+.2f [%+.2f, %+.2f]' % (SS.label(name), o['how'], len(o['rois']), sum(o['accepted']), o['area'], o['r'], o['chance'], o['lag'], o['r_run'], o['chance_run'],
                                                                                                                       o['pct_run'], o['sd_pct'], o['state_sd'], o['state_sd_run'], np.nanmedian(rr), np.nanmin(rr), np.nanmax(rr)))
            w.writerow([rank, SS.label(name), o['how'], len(o['rois']), sum(o['accepted']), '%.1f' % o['area'], '%.3f' % o['r'], '%.3f' % o['chance'], o['lag'], '%.3f' % o['r_run'], '%.3f' % o['chance_run'], '%.0f' % o['pct_run'], '%.2f' % o['sd_pct'],
                        '%.2f' % o['state_sd'], '%.2f' % o['state_sd_run'], '%.3f' % np.nanmedian(rr), '%.3f' % np.nanmin(rr), '%.3f' % np.nanmax(rr), '%.0f' % (o['good_pct'] * o['n'] / 6000.0)])
        log('')
    out.close(); bars(res, rows)


if __name__ == '__main__':
    main()
