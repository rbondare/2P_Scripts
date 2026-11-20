"""Figure B: visual responses of LC axons in the SC - habituation, response vs spontaneous pseudo-onsets of the same behaviour, latency, behaviour-matched response, expanding vs receding loom.
usage: python lc_fig_B.py     (reads cache/stim_<session>.pkl from lc_stim.py and plots/matched_behaviour/cache)"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lc_common import *
from matplotlib.gridspec import GridSpec
from scipy.stats import spearmanr
FL = fc.FLAG
MB_CACHE = os.path.join(AX, 'plots', 'matched_behaviour', 'cache')
RF_CACHE = os.path.join(AX, 'plots', 'recording_figures', 'cache')
C_PUP = C_BEH['pupil']
KCOL = {'flash': C_SIG, 'loom_expand': C_EXP, 'loom_recede': C_REC}
KLAB = {'flash': 'flash', 'loom_expand': 'expanding loom', 'loom_recede': 'receding loom'}


def pooled_flag(n): return (not is_late(n)) and (n not in FL)


def sdot(ax, x, y, n, ms=4.2, color=INK, **kw):
    mk = MARK[animal(n)]
    if pooled_flag(n): return ax.plot(x, y, mk, mfc=color, mec='white', mew=0.3, ms=ms, zorder=3, **kw)
    return ax.plot(x, y, mk, mfc='white', mec=color, mew=0.8, ms=ms, zorder=3, **kw)


def load_stim():
    out = {}
    for n in usable():
        f = os.path.join(CACHE, 'stim_%s.pkl' % n)
        if os.path.exists(f):
            R = pickle.load(open(f, 'rb'))
            if R.get('error') is None: out[n] = R
    return out


def load_matched():
    out = {}
    for f in glob.glob(os.path.join(MB_CACHE, '*.pkl')):
        try: out[os.path.basename(f)[:-4]] = pickle.load(open(f, 'rb'))
        except Exception: pass
    return out


def within_block_rho(d, key='P'):
    a = np.asarray(d['A'][key], float); pos = d['pos']; blk = d['blk']; ok = np.isfinite(a)
    if ok.sum() < 8: return np.nan
    r = a.copy()
    for b in np.unique(blk): m = (blk == b) & ok; r[m] = a[m] - np.nanmean(a[m])
    return float(spearmanr(pos[ok], r[ok])[0])


def residual_effect(d, n_boot=2000, seed=0, feats=('face', 'whisk', 'shift')):
    """regression of the axon amplitude on evoked face motion + whisking, trained on the pseudo-onsets (spontaneous windows of the same shape); residual of the stimulus trials = response not explained by those two"""
    A = d['A']; Pz = d['pseudo']; fe = [b for b in feats if b in A and b in Pz]
    if not fe: return None
    Xp = np.stack([Pz[b] for b in fe], 1); yp = Pz['P']; ok = np.isfinite(Xp).all(1) & np.isfinite(yp)
    Xp, yp = Xp[ok], yp[ok]
    if len(yp) < 200: return None
    Xd = np.column_stack([np.ones(len(yp)), Xp]); beta = np.linalg.lstsq(Xd, yp, rcond=None)[0]
    Xt = np.stack([A[b] for b in fe], 1); yt = np.asarray(A['P'], float); okt = np.isfinite(Xt).all(1) & np.isfinite(yt)
    if okt.sum() < 6: return None
    res = yt[okt] - np.column_stack([np.ones(okt.sum()), Xt[okt]]) @ beta; r = np.random.default_rng(seed)
    bs = np.array([res[r.integers(0, len(res), len(res))].mean() for _ in range(n_boot)])
    return dict(raw=float(np.mean(yt[okt])), resid=float(res.mean()), lo=float(np.percentile(bs, 2.5)), hi=float(np.percentile(bs, 97.5)), n=int(okt.sum()), r2_pseudo=float(1 - np.var(yp - Xd @ beta) / np.var(yp)))


def main():
    D = load_stim(); M = load_matched(); print('stim sessions', len(D), 'matched', len(M))
    fig = plt.figure(figsize=(W2, 160 * MM)); gs = GridSpec(2, 12, figure=fig, left=0.095, right=0.99, top=0.93, bottom=0.085, hspace=0.50, wspace=4.4)
    # ---------------- a: flash trials 1630
    ex = 'AnimalRB24_261021_1630'; Rr = pickle.load(open(os.path.join(RF_CACHE, ex + '.pkl'), 'rb'))['stim']['flash']; d = D[ex]['keys']['flash']
    ax = fig.add_subplot(gs[0, 0:3]); plabel(ax, 'a'); rel = Rr['rel']; Pm = Rr['P']
    ax.imshow(Pm, aspect='auto', cmap='RdBu_r', vmin=-0.5, vmax=0.5, extent=[rel[0], rel[-1], len(Pm) + 0.5, 0.5], interpolation='nearest')
    for i in np.where(np.diff(Rr['blk']) != 0)[0]: ax.axhline(i + 1.5, color='white', lw=1.0)
    ax.axvline(0, color=INK, lw=0.5, ls='--'); ax.set_xlabel('time from flash (s)'); ax.set_ylabel('flash number'); ax.set_title('1630: every flash', loc='left', fontsize=6.5)
    # ---------------- b: per-flash amplitude
    ax = fig.add_subplot(gs[0, 3:6]); plabel(ax, 'b'); n_ = len(d['A']['P']); xs = np.arange(1, n_ + 1)
    ax.plot(xs, d['A']['P'], 'o-', color=C_SIG, ms=2.4, lw=0.5)
    for i in np.where(np.diff(d['blk']) != 0)[0]: ax.axvline(i + 1.5, color=MUTED, lw=0.5, ls=':')
    ax.set_xlabel('flash number'); ax.set_ylabel('axon response (dF/F)'); ax.axhline(0, color=MUTED, lw=0.4); ax.set_title('1630: size of each response', loc='left', fontsize=6.5)
    rho_a = within_block_rho(d, 'P'); ax.text(0.97, 0.03, 'order in block: rho %+.2f' % rho_a, transform=ax.transAxes, ha='right', va='bottom', fontsize=5.3, color=MUTED, bbox=dict(fc='white', ec='none', pad=1))
    # ---------------- c: trials vs spontaneous pseudo-onsets (flash, loom), 1630 and 1549
    for k_, (sess, key, lab) in enumerate((('AnimalRB24_261021_1630', 'flash', 'flash, 1630'), ('AnimalRB24_261021_1630', 'loom_expand', 'expanding loom, 1630'))):
        ax = fig.add_subplot(gs[0, 6:9]) if k_ == 0 else ax_c2
        if k_ == 0:
            pos = ax.get_position(); ax.set_position([pos.x0, pos.y0 + 0.5 * pos.height + 0.015, pos.width, 0.5 * pos.height - 0.015]); ax_c2 = fig.add_axes([pos.x0, pos.y0, pos.width, 0.5 * pos.height - 0.015]); plabel(ax, 'c')
        dd = D[sess]['keys'][key]; px = dd['pseudo']['face']; py = dd['pseudo']['P']; okp = np.isfinite(px) & np.isfinite(py)
        ii = np.random.default_rng(0).choice(np.where(okp)[0], min(600, okp.sum()), replace=False); ax.plot(px[ii], py[ii], '.', color=FAINT, ms=2, mew=0, rasterized=True)
        edges = np.percentile(px[okp], np.linspace(0, 100, 9)); cen, mn = [], []
        for lo, hi in zip(edges[:-1], edges[1:]): m = okp & (px >= lo) & (px <= hi); cen.append(np.median(px[m])); mn.append(np.mean(py[m]))
        ax.plot(cen, mn, '-', color=MUTED, lw=1.0, label='spontaneous windows'); ax.plot(dd['A']['face'], dd['A']['P'], 'o', color=KCOL[key], ms=2.8, mec='white', mew=0.3, label=lab, zorder=4)
        ax.axhline(0, color=MUTED, lw=0.4); ax.set_ylabel('axon (dF/F)', fontsize=5.8); ax.legend(frameon=False, fontsize=4.8, loc='upper left', handlelength=1.0, borderaxespad=0.1)
        if k_ == 1: ax.set_xlabel('evoked face motion (z)')
        else: ax.set_title('Trials vs spontaneous', loc='left', fontsize=6.5)
    # ---------------- d: habituation
    ax = fig.add_subplot(gs[0, 9:12]); plabel(ax, 'd'); cols = [('P', 'axon', C_SIG), ('pupil', 'pupil', C_PUP), ('face', 'face', C_BEH['face'])]; allr = {k: [] for k, _, _ in cols}
    for n, R in D.items():
        dd = R['keys'].get('flash')
        if not dd or dd['n'] < 28: continue
        for j, (k, lb, col) in enumerate(cols):
            r = within_block_rho(dd, k)
            if np.isfinite(r): sdot(ax, j + (hash(n) % 9 - 4) * 0.05, r, n, color=col)
            if np.isfinite(r) and pooled_flag(n): allr[k].append(r)
    for j, (k, lb, col) in enumerate(cols):
        if allr[k]: ax.hlines(np.mean(allr[k]), j - 0.3, j + 0.3, color=INK, lw=1.3, zorder=4)
    ax.axhline(0, color=MUTED, lw=0.4); ax.set_xticks(range(3)); ax.set_xticklabels([c[1] for c in cols]); ax.set_ylabel('rho (response, order)', fontsize=6); ax.set_ylim(-0.7, 0.7); ax.set_title('Habituation (flash)', loc='left', fontsize=6.5)
    ax.text(0.5, 0.03, 'black bar = mean of pooled', transform=ax.transAxes, ha='center', fontsize=5, color=MUTED)
    print('habituation rho means', {k: (round(float(np.mean(v)), 3), len(v)) for k, v in allr.items()})
    # ---------------- e: residual forest
    ax = fig.add_subplot(gs[1, 0:4]); plabel(ax, 'e'); rows = []
    for n, R in D.items():
        for key in ('flash', 'loom_expand', 'loom_recede'):
            dd = R['keys'].get(key)
            if not dd: continue
            r = residual_effect(dd)
            if r: rows.append((n, key, r))
    rows.sort(key=lambda r: (['flash', 'loom_expand', 'loom_recede'].index(r[1]), animal(r[0])[::-1], r[0]))
    for i, (n, key, q) in enumerate(rows):
        col = KCOL[key]; ax.plot([q['lo'], q['hi']], [i, i], '-', color=col if pooled_flag(n) else FAINT, lw=1.0); sdot(ax, q['resid'], i, n, color=col); ax.plot(q['raw'], i, '|', color=MUTED, ms=5, mew=0.8, zorder=2)
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([n.replace('Animal', '')[:4] + ' ' + date_of(n)[2:] + ' ' + n[-4:] for n, _, _ in rows], fontsize=4.6); ax.invert_yaxis(); ax.axvline(0, color=MUTED, lw=0.5)
    ax.set_xlabel('axon response not explained by face, whisking, brain shift (dF/F)', fontsize=5.6); ax.set_title('Left over after the spontaneous relation', loc='left', fontsize=6.5)
    for key in KCOL: ax.plot([], [], 'o', color=KCOL[key], label=KLAB[key], ms=3.5)
    ax.plot([], [], '|', color=MUTED, label='raw mean response', ms=5); ax.legend(frameon=False, fontsize=4.8, loc='lower right', handletextpad=0.3)
    pooled_res = {}
    for key in KCOL:           # same pooled number with face + whisking only (before the brain shift is added to the regression)
        v2 = [(n, residual_effect(R['keys'][key], feats=('face', 'whisk'))) for n, R in D.items() if key in R['keys'] and pooled_flag(n)]; v2 = [(n, r['resid']) for n, r in v2 if r]
        if v2: h2 = hboot([v for _, v in v2], [n for n, _ in v2]); print('residual (face + whisk only)', key, 'est %.3f [%.3f, %.3f] sessions %d' % (h2['est'], h2['lo'], h2['hi'], h2['n_sessions']))
    for key in KCOL:
        vs = [(n, q['resid']) for n, k_, q in rows if k_ == key and pooled_flag(n)]
        if vs: h = hboot([v for _, v in vs], [n for n, _ in vs]); pooled_res[key] = h; print('residual', key, 'est %.3f [%.3f, %.3f] sessions %d animals %d' % (h['est'], h['lo'], h['hi'], h['n_sessions'], h['n_animals']))
    # ---------------- f: latency
    ax = fig.add_subplot(gs[1, 4:7]); plabel(ax, 'f'); pts = []
    for n, R in D.items():
        for key in ('flash', 'loom_expand'):
            L = R['keys'].get(key, {}).get('latency')
            if not L or not np.isfinite(L['axon']['lat']): continue
            for b, mk_col in (('face', C_BEH['face']), ('whisk', C_BEH['whisk'])):
                if b in L and np.isfinite(L[b]['lat']):
                    ax.errorbar(L[b]['lat'], L['axon']['lat'], xerr=[[max(L[b]['lat'] - L[b]['lo'], 0)], [max(L[b]['hi'] - L[b]['lat'], 0)]], yerr=[[max(L['axon']['lat'] - L['axon']['lo'], 0)], [max(L['axon']['hi'] - L['axon']['lat'], 0)]], fmt='none', ecolor=FAINT, lw=0.5, zorder=1)
                    sdot(ax, L[b]['lat'], L['axon']['lat'], n, color=mk_col, ms=3.8); pts.append((n, key, b, L[b]['lat'], L['axon']['lat']))
    ax.plot([-0.1, 0.7], [-0.1, 0.7], color=MUTED, lw=0.5, ls=':'); ax.set_xlim(-0.1, 0.7); ax.set_ylim(-0.1, 0.7); ax.set_xlabel('behaviour onset (s)'); ax.set_ylabel('axon onset (s)'); ax.set_title('Onset latency', loc='left', fontsize=6.5)
    ax.text(0.98, 0.03, 'dark = face, green = whisking;\nbelow line: axon after behaviour', transform=ax.transAxes, ha='right', fontsize=4.8, color=MUTED)
    dif = np.array([p[4] - p[3] for p in pts]); print('latency axon - behaviour: median %.3f s, n=%d, axon later in %d' % (np.median(dif), len(dif), (dif > 0).sum()))
    # ---------------- g: raw -> matched
    ax = fig.add_subplot(gs[1, 7:10]); plabel(ax, 'g'); xs = {'flash': 0, 'loom_expand': 2.5, 'loom_recede': 5.0}; vals = {k: [] for k in xs}
    for n, r in M.items():
        for key, x0 in xs.items():
            c = r.get('contrasts', {}).get(key); o = (c or {}).get('obs')
            if not o or not np.isfinite(o.get('matched', np.nan)) or o.get('n_matched', 0) < 5: continue
            ax.plot([x0, x0 + 1], [o['naive'], o['matched']], '-', color=FAINT if not pooled_flag(n) else '#B8C4D8', lw=0.6, zorder=1)
            sdot(ax, x0, o['naive'], n, color=C_BEH['face'], ms=3.4); sdot(ax, x0 + 1, o['matched'], n, color=KCOL[key], ms=3.6)
            if pooled_flag(n): vals[key].append((n, o['matched']))
    for key, x0 in xs.items():
        if vals[key]: ax.hlines(np.mean([v for _, v in vals[key]]), x0 + 0.7, x0 + 1.3, color=INK, lw=1.3, zorder=5)
    ax.set_xticks([0, 1, 2.5, 3.5, 5, 6]); ax.set_xticklabels(['raw', 'adj.'] * 3, fontsize=5)
    for key, x0, lb in (('flash', 0, 'flash'), ('loom_expand', 2.5, 'expanding'), ('loom_recede', 5.0, 'receding')): ax.text(x0 + 0.5, 1.0, lb, transform=ax.get_xaxis_transform(), ha='center', va='bottom', fontsize=6, fontweight='bold')
    ax.axhline(0, color=MUTED, lw=0.4); ax.set_ylabel('axon response (dF/F)')
    ax.text(0.99, 0.02, 'matched: same face, whisking,\nball, pupil state (black bar = mean)', transform=ax.transAxes, ha='right', va='bottom', fontsize=4.8, color=MUTED)
    print('matched means (pooled sessions)', {k: (round(float(np.mean([v for _, v in vs])), 3), len(vs)) for k, vs in vals.items()})
    # ---------------- h: expanding - receding
    ax = fig.add_subplot(gs[1, 10:12]); plabel(ax, 'h'); dv = []; names_ = []
    for n, r in sorted(M.items(), key=lambda kv: (animal(kv[0])[::-1], kv[0])):
        c = r.get('contrasts', {}).get('expand_vs_recede'); o = (c or {}).get('obs')
        if not o or not np.isfinite(o.get('matched', np.nan)) or o['n_matched'] < 3: continue
        names_.append(n); dv.append(o['matched'])
    for i, (n, v) in enumerate(zip(names_, dv)): sdot(ax, i, v, n, color=INK)
    pv = [v for n, v in zip(names_, dv) if pooled_flag(n)]; h = hboot(pv, [n for n in names_ if pooled_flag(n)]) if pv else None
    ax.axhline(0, color=MUTED, lw=0.5); ax.set_xticks([]); ax.set_xlabel('recordings'); ax.set_ylabel('expanding - receding,\nmatched (dF/F)', fontsize=5.8)
    if h: print('expand - recede matched: est %.3f [%.3f, %.3f], %d sessions' % (h['est'], h['lo'], h['hi'], h['n_sessions'])); ax.set_title('mean %+.3f\n[%+.3f, %+.3f]' % (h['est'], h['lo'], h['hi']), loc='left', fontsize=5.2)
    fig.text(0.095, 0.012, 'Filled = clean recordings up to 11-05, unflagged (pooled); hollow = 11-06 or later / flagged.  Circle RB24, square RB23, triangle RB22.  Axon = mean of signal-like ROIs, 30 s high-passed.  Heatmap colour +-0.5 dF/F.  e: spontaneous windows = random times outside every stimulus window with the same response / baseline windows.', fontsize=5.2, color=MUTED, ha='left')
    savefig(fig, 'B_stimulus_responses')
    return pooled_res


if __name__ == '__main__':
    main()
