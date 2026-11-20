"""Figure D: heterogeneity of LC axons in the SC - how many independent signals, and are per-axon coupling differences stable across sessions?
usage: python lc_fig_D.py
Inputs: axon_groups / axon_factors caches (2P_cache), recording_figures caches (per-ROI coupling), Recordings_DB rois.csv (master axon ids from fov_matching, tentative), fov_matching/master_axons.csv (positions).
Stability test: for master axons accepted + signal-like in two sessions of RB24, Spearman rho across axons of the coupling (face / whisking / pupil, pupil minus face, face-bout amplitude).
Nulls: (i) axon identity shuffled across the shared set (2000 permutations); (ii) 'neighbour null': every axon of session A is paired with the NEAREST DIFFERENT matched axon of session B (regional similarity without identity).
"""
import sys, os, csv, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lc_common import *
from matplotlib.gridspec import GridSpec
from scipy.stats import spearmanr
RF_CACHE = os.path.join(AX, 'plots', 'recording_figures', 'cache')
AG = r'C:\Users\rbondarenko\2P_cache\axon_groups'; FM = r'C:\Users\rbondarenko\2P_cache\axon_factors'
DAY = {'1021': 0, '1023': 2, '1027': 6, '1029': 8, '1030': 9, '1104': 14, '1105': 15}
MEAS = [('face', 'r(face)'), ('whisk', 'r(whisking)'), ('pupil', 'r(pupil)'), ('prof', 'r(pupil) - r(face)'), ('amp', 'face-bout response')]


def sdot(ax, x, y, n, ms=4.2, color=INK, **kw):
    mk = MARK[animal(n)]; return ax.plot(x, y, mk, mfc=color, mec='white', mew=0.3, ms=ms, zorder=3, **kw)


def snr_f0(n):
    """per accepted ROI row: log10 of the V3 slow-variance ratio (a signal-to-noise measure) and log10 baseline brightness (cached)"""
    f = os.path.join(CACHE, 'snr_%s.pkl' % n)
    if os.path.exists(f): return pickle.load(open(f, 'rb'))
    S = Sess(n, with_rejected=False, verbose=False); out = dict(snr=np.log10(np.maximum(S.slow_ratio, 1e-3)), f0=np.log10(np.maximum(np.nanmedian(S.F0, 1), 1)))
    pickle.dump(out, open(f, 'wb')); return out


def partial_rho(xa, xb, covs):
    """Spearman correlation of xa and xb after regressing the ranks of both on the ranks of the covariates (columns)"""
    from scipy.stats import rankdata
    ra, rb = rankdata(xa), rankdata(xb); C = np.column_stack([np.ones(len(xa))] + [rankdata(c) for c in covs.T])
    ea = ra - C @ np.linalg.lstsq(C, ra, rcond=None)[0]; eb = rb - C @ np.linalg.lstsq(C, rb, rcond=None)[0]
    return float(np.corrcoef(ea, eb)[0, 1])


def roi_table():
    """session -> master -> dict(face, whisk, pupil, prof, amp) for accepted signal-like ROIs with a master axon id"""
    rois = list(csv.DictReader(open(r'Z:\Group Members\Rima\Recordings_DB\rois.csv', encoding='utf-8')))
    cs = set(clean_sessions()); out = {}
    for n in sorted(cs):
        if animal(n) != 'RB24': continue
        f = os.path.join(RF_CACHE, n + '.pkl')
        if not os.path.exists(f): continue
        R = pickle.load(open(f, 'rb'))
        if R.get('error'): continue
        rr = R['roi']['r']; sig = R['sig']; ev = R['events'].get('face_bout', {}); amp = None
        if ev.get('roi_avg') is not None:
            lags = ev['lags']; amp = np.nanmean(np.asarray(ev['roi_avg'], np.float32)[:, (lags >= 0) & (lags <= 5)], 1)
        d = {}; sf = snr_f0(n)
        for r in rois:
            if r['session'] != n or r['accepted'] != 'yes' or r['master_axon'] in ('', None) or not r['agg_row']: continue
            i = int(r['agg_row']) - 1
            if i < 0 or i >= len(sig) or not sig[i]: continue
            m = int(r['master_axon']); d.setdefault(m, dict(face=rr['face'][i], whisk=rr['whisk'][i], pupil=rr['pupil'][i], prof=rr['pupil'][i] - rr['face'][i], amp=amp[i] if amp is not None else np.nan, row=i, snr=sf['snr'][i], f0=sf['f0'][i]))
        out[n] = d
    return out


def master_pos():
    pos = {}
    for r in csv.DictReader(open(os.path.join(AX, 'plots', 'fov_matching', 'master_axons.csv'), encoding='utf-8')): pos[int(r['master'])] = (float(r['y_um']), float(r['x_um']))
    return pos


def pair_stats(A, B, pos, rng, n_perm=2000):
    sh = sorted(set(A) & set(B)); out = {}
    if len(sh) < 10: return None
    cand = sorted(B); P = np.array([pos[m] for m in cand]); Pi = {m: k for k, m in enumerate(cand)}
    nn = []
    for m in sh:
        d = np.hypot(*(P - P[Pi[m]]).T); d[Pi[m]] = np.inf; nn.append(cand[int(np.argmin(d))])
    for k, _ in MEAS:
        xa = np.array([A[m][k] for m in sh]); xb = np.array([B[m][k] for m in sh]); xn = np.array([B[j][k] for j in nn]); ok = np.isfinite(xa) & np.isfinite(xb)
        if ok.sum() < 10: continue
        rho = spearmanr(xa[ok], xb[ok])[0]; okn = np.isfinite(xa) & np.isfinite(xn); rho_nn = spearmanr(xa[okn], xn[okn])[0]
        nul = np.array([spearmanr(xa[ok], rng.permutation(xb[ok]))[0] for _ in range(n_perm)])
        cov = np.column_stack([[A[m]['snr'] for m in sh], [B[m]['snr'] for m in sh], [A[m]['f0'] for m in sh], [B[m]['f0'] for m in sh]]); okc = ok & np.isfinite(cov).all(1)
        rho_p = partial_rho(xa[okc], xb[okc], cov[okc]) if okc.sum() >= 10 else np.nan
        out[k] = dict(rho=float(rho), rho_nn=float(rho_nn), rho_partial=rho_p, p=float((1 + (np.abs(nul) >= abs(rho)).sum()) / (1 + n_perm)), n=int(ok.sum()), xa=xa[ok], xb=xb[ok])
    return dict(n_shared=len(sh), shared=sh, stats=out)


def main():
    T = roi_table(); pos = master_pos(); rng = np.random.default_rng(0)
    print('sessions with master axons', {k[6:]: len(v) for k, v in T.items()})
    fig = plt.figure(figsize=(W2, 150 * MM)); gs = GridSpec(2, 12, figure=fig, left=0.115, right=0.99, top=0.93, bottom=0.095, hspace=0.55, wspace=4.2)
    # ---------------- a: ROIs vs independent units (axon_groups)
    ax = fig.add_subplot(gs[0, 0:4]); plabel(ax, 'a'); rows = []
    for n in usable():
        f = os.path.join(AG, n + '_groups.pkl')
        if not os.path.exists(f) or is_late(n): continue
        g = pickle.load(open(f, 'rb')); acc = np.where(g['src'] == 0)[0]; ns = len(acc); nu = len(g['units']); multi = sum(len(u) >= 2 for u in g['units'])
        sizes = sorted([len(u) for u in g['units']], reverse=True); rows.append((n, ns, nu, multi, sizes))
    rows.sort(key=lambda r: (animal(r[0])[::-1], r[0]))
    for i, (n, ns, nu, multi, sizes) in enumerate(rows):
        ax.barh(i, ns, color=FAINT, height=0.7); ax.barh(i, nu, color=C_SIG, height=0.7); ax.text(ns + 1, i, '%d -> %d' % (ns, nu), va='center', fontsize=5, color=MUTED)
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0].replace('Animal', '')[:4] + ' ' + date_of(r[0])[2:] + ' ' + r[0][-4:] for r in rows], fontsize=5); ax.invert_yaxis(); ax.set_xlabel("accepted ROIs (grey) -> units (blue)"); ax.set_xlim(0, 140)
    ax.set_title('How many independent axons?', loc='left', fontsize=6.5)
    if rows: print('units/ROIs per session:', [(r[0][6:], r[1], r[2]) for r in rows]); print('median ratio units/ROIs %.2f' % np.median([r[2] / r[1] for r in rows]))
    # ---------------- b: factor spectra
    ax = fig.add_subplot(gs[0, 4:8]); plabel(ax, 'b'); fm = []
    for n in usable():
        f = os.path.join(FM, n + '_fm_band.pkl')
        if os.path.exists(f) and not is_late(n): fm.append((n, pickle.load(open(f, 'rb'))))
    fm.sort(key=lambda r: (animal(r[0])[::-1], r[0]))
    for i, (n, o) in enumerate(fm):
        sh = np.asarray(o['share'], float); left = 0.0
        for j, s in enumerate(sh): ax.barh(i, s, left=left, height=0.7, color=[C_SIG, '#5B8FD6', '#9DB8E0', '#C8D6EC', '#E1E9F5', '#EEF2F9'][min(j, 5)], edgecolor='white', lw=0.4); left += s
        ax.text(left + 0.01, i, 'k*=%d' % o['kstar'], va='center', fontsize=5, color=MUTED)
    ax.set_yticks(range(len(fm))); ax.set_yticklabels([r[0].replace('Animal', '')[:4] + ' ' + date_of(r[0])[2:] + ' ' + r[0][-4:] for r in fm], fontsize=5); ax.invert_yaxis(); ax.set_xlabel("variance share per factor"); ax.set_xlim(0, 1.0); ax.set_title('How many shared signals?', loc='left', fontsize=6.5)
    if fm: print('factor model k*:', [(n[6:], o['kstar'], round(float(o['share'][0]), 2)) for n, o in fm])
    # ---------------- stability
    sess = sorted(T); res = {}
    for a, b in itertools.combinations(sess, 2):
        s = pair_stats(T[a], T[b], pos, rng)
        if s: res[(a, b)] = s
    print('pairs:', {(a[-9:], b[-9:]): v['n_shared'] for (a, b), v in res.items()})
    ax = fig.add_subplot(gs[0, 8:12]); plabel(ax, 'c')
    for (a, b), s in res.items():
        st = s['stats'].get('face')
        if st: ax.plot(st['xa'], st['xb'], '.', ms=2.6, color=C_SIG if date_of(a) == date_of(b) else C_NOISE, alpha=0.5, mew=0)
    ax.plot([-0.6, 1], [-0.6, 1], color=MUTED, lw=0.5, ls=':'); ax.axhline(0, color=MUTED, lw=0.4); ax.axvline(0, color=MUTED, lw=0.4)
    ax.set_xlabel('r(face), session A'); ax.set_ylabel('r(face), session B'); ax.set_title('Same axon, two sessions', loc='left', fontsize=6.5); ax.plot([], [], '.', color=C_SIG, label='same day'); ax.plot([], [], '.', color=C_NOISE, label='1 day apart'); ax.legend(frameon=False, fontsize=5, loc='upper left')
    # ---------------- d: rho per pair and measure: matched vs neighbour null
    ax = fig.add_subplot(gs[1, 0:7]); plabel(ax, 'd'); ncol = len(MEAS); pairs = list(res)
    for j, (k, lb) in enumerate(MEAS):
        for i, pr in enumerate(pairs):
            st = res[pr]['stats'].get(k)
            if not st: continue
            x = j + (i - len(pairs) / 2) * 0.06; same = date_of(pr[0]) == date_of(pr[1])
            ax.plot([x, x], [st['rho_nn'], st['rho']], color=FAINT, lw=0.6, zorder=1); ax.plot(x, st['rho_nn'], 'o', mfc='white', mec=MUTED, ms=2.6, mew=0.6, zorder=2); ax.plot(x, st['rho'], 'o', mfc=C_SIG if same else C_NOISE, mec='white', mew=0.3, ms=3.4, zorder=3)
            if np.isfinite(st.get('rho_partial', np.nan)): ax.plot(x, st['rho_partial'], 'D', mfc='none', mec=INK, ms=2.8, mew=0.6, zorder=3)
        v = [res[pr]['stats'][k]['rho'] for pr in pairs if k in res[pr]['stats']]; vn = [res[pr]['stats'][k]['rho_nn'] for pr in pairs if k in res[pr]['stats']]
        if v: ax.hlines(np.mean(v), j - 0.38, j + 0.38, color=INK, lw=1.3, zorder=4); print('%-6s matched rho mean %.2f (range %.2f..%.2f), nearest-different-axon rho mean %.2f, pairs significant (perm p<0.05): %d / %d' % (k, np.mean(v), np.min(v), np.max(v), np.mean(vn), sum(res[pr]['stats'][k]['p'] < 0.05 for pr in pairs if k in res[pr]['stats']), len(v)))
        vp = [res[pr]['stats'][k]['rho_partial'] for pr in pairs if k in res[pr]['stats'] and np.isfinite(res[pr]['stats'][k].get('rho_partial', np.nan))]
        if vp: print('   %-6s partial rho (controlling SNR and brightness of both ROIs) mean %.2f (range %.2f..%.2f)' % (k, np.mean(vp), np.min(vp), np.max(vp)))
    ax.axhline(0, color=MUTED, lw=0.5); ax.set_xticks(range(ncol)); ax.set_xticklabels([m[1] for m in MEAS], fontsize=5.5); ax.set_ylabel('Spearman rho across shared axons'); ax.set_title('Does an axon keep its coupling?', loc='left', fontsize=6.5)
    ax.text(0.99, 0.99, 'dot = same axon (blue same-day pair, amber 1 day apart), diamond = same axon with SNR and brightness removed,\nsmall circle = nearest different axon, bar = mean of the 10 pairs', transform=ax.transAxes, ha='right', va='top', fontsize=4.8, color=MUTED)
    # ---------------- e: anti-coupled persistence
    ax = fig.add_subplot(gs[1, 7:12]); plabel(ax, 'e'); keys = ['weakest third\nin session A', 'middle third', 'strongest third']; cols_ = [C_NOISE, MUTED, C_SIG]; groups = [[], [], []]
    for (a, b), s in res.items():
        st = s['stats'].get('face')
        if not st: continue
        for xa_, xb_ in ((st['xa'], st['xb']), (st['xb'], st['xa'])):                    # both directions
            q = np.percentile(xa_, [33.3, 66.7])
            for u, v in zip(xa_, xb_): groups[0 if u <= q[0] else 2 if u > q[1] else 1].append(v)
    for j in range(3):
        v = np.array(groups[j])
        ax.plot(j + np.random.default_rng(j).uniform(-0.28, 0.28, len(v)), v, '.', ms=2.6, color=cols_[j], alpha=0.5, mew=0); ax.hlines(np.median(v), j - 0.3, j + 0.3, color=INK, lw=1.3, zorder=4)
        print('tercile %d: n=%d, median r(face) of the same axon in the other session %.2f' % (j, len(v), np.median(v)))
    ax.axhline(0, color=MUTED, lw=0.5); ax.set_xticks(range(3)); ax.set_xticklabels(keys, fontsize=5.3); ax.set_ylabel('r(face) in the other session'); ax.set_title('Weakly coupled axons stay weakly coupled', loc='left', fontsize=6.5)
    ax.text(0.99, 0.03, 'all session pairs, both directions (descriptive: pairs share axons)', transform=ax.transAxes, ha='right', fontsize=4.8, color=MUTED)
    fig.text(0.075, 0.012, 'Master axon identities from fov_matching (tentative, no reference channel).  Only accepted signal-like ROIs, RB24 recordings up to 11-05.  Units / factors: axon_groups (residual correlation after PC1, footprints <= 5 um) and axon_factors (cross-validated factor analysis).', fontsize=5.2, color=MUTED, ha='left')
    savefig(fig, 'D_axon_heterogeneity')
    pickle.dump(dict(pairs={k: {kk: {a: b for a, b in v.items() if a not in ('xa', 'xb')} for kk, v in s['stats'].items()} for k, s in res.items()}), open(os.path.join(CACHE, 'stability_summary.pkl'), 'wb'))


if __name__ == '__main__':
    main()
