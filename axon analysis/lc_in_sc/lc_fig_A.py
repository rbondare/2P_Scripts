"""Figure A: is the axon signal calcium?  (screen light, neuropil subtraction, rejected-ROI control).   usage: python lc_fig_A.py"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lc_common import *
from matplotlib.gridspec import GridSpec

C_NP = '#00897B'            # neuropil annulus
FL = fc.FLAG


def load_all():
    out = {}
    for n in usable():
        f = os.path.join(CACHE, 'ref_%s.pkl' % n)
        if os.path.exists(f):
            R = pickle.load(open(f, 'rb'))
            if R.get('error') is None: out[n] = R
    return out


def pooled_flag(n): return (not is_late(n)) and (n not in FL)


def sdot(ax, x, y, n, ms=4.2, color=INK, **kw):
    mk = MARK[animal(n)]
    if pooled_flag(n): return ax.plot(x, y, mk, mfc=color, mec='white', mew=0.3, ms=ms, zorder=3, **kw)
    return ax.plot(x, y, mk, mfc='white', mec=color, mew=0.8, ms=ms, zorder=3, **kw)


def win_mean(g, lo, hi):
    t = g['t']; return float(np.nanmean(g['mean'][(t >= lo) & (t < hi)]))


def main():
    D = load_all(); print('sessions', len(D))
    fig = plt.figure(figsize=(W2, 150 * MM)); gs = GridSpec(2, 12, figure=fig, left=0.07, right=0.99, top=0.93, bottom=0.10, hspace=0.50, wspace=3.4)
    # ---------------- a: native flash traces, 1630
    ax = fig.add_subplot(gs[0, 0:5]); plabel(ax, 'a'); ex = 'AnimalRB24_261021_1630'
    g = D[ex]['leak']['flash']['native']; lab = {'sig': ('signal-like ROIs', C_SIG, '-'), 'fneu_sig': ('their neuropil annulus', C_NP, '-'), 'rej_dim': ('rejected ROIs, dimmest third', C_REJ, '-'), 'rej_bright': ('rejected ROIs, brightest third', C_REJ, '--')}
    ax.axvspan(0, 0.5, color='#FFF3C4', lw=0)
    for k, (lb, col, ls) in lab.items():
        v = g[k]
        if v is None: continue
        t = v['t']; ax.plot(t, v['mean'], color=col, ls=ls, lw=1.1, label='%s (n=%d)' % (lb, v['n_rows'])); ax.fill_between(t, v['mean'] - v['sem'], v['mean'] + v['sem'], color=col, alpha=0.18, lw=0)
    ax.axhline(0, color=MUTED, lw=0.4); ax.set_xlim(-1, 3.5); ax.set_xlabel('time from flash onset (s)'); ax.set_ylabel('change in F (counts, F - 0.5 Fneu)'); ax.legend(frameon=False, loc='upper right', fontsize=5.3)
    ax.set_title('Flash, RB24 10-21 1630 (50 trials)', loc='left', fontsize=6.5)
    # ---------------- b: first frames
    ax = fig.add_subplot(gs[0, 5:8]); plabel(ax, 'b'); ax.axvspan(0, 0.5, color='#FFF3C4', lw=0)
    for k, (lb, col, ls) in lab.items():
        v = g[k]
        if v is None: continue
        t = v['t']; m = (t >= -0.3) & (t <= 0.5); ax.plot(t[m], v['mean'][m], color=col, ls=ls, lw=0.9, marker='.', ms=3)
    ax.axhline(0, color=MUTED, lw=0.4); ax.set_xlim(-0.3, 0.5); ax.set_xlabel('time from flash onset (s)'); ax.set_ylabel('counts'); ax.set_title('First frames', loc='left', fontsize=6.5)
    # ---------------- c: ratios, per session
    ax = fig.add_subplot(gs[0, 8:12]); plabel(ax, 'c'); cols = [('fneu_sig', 'neuropil\nannulus'), ('rej_dim', 'rejected,\ndimmest'), ('rej_bright', 'rejected,\nbrightest')]
    rows = []
    for i, (key, ttl) in enumerate((('flash', 'flash'), ('loom_expand', 'expanding loom'))):
        for j, (gk, gl) in enumerate(cols):
            xs = i * 4 + j; vals = []
            for n, R in D.items():
                d = R['leak'].get(key, {}).get('native')
                if not d or d.get('sig') is None or d.get(gk) is None: continue
                s = win_mean(d['sig'], 0.2, 1.0)
                if not np.isfinite(s) or s < 1.5: continue                      # only sessions with a clear population response (> 1.5 counts)
                r = win_mean(d[gk], 0.2, 1.0) / s; vals.append((n, r)); sdot(ax, xs + (hash(n) % 7 - 3) * 0.06, r, n, color=C_BEH['face'] if False else INK)
            if vals: ax.hlines(np.median([v[1] for v in vals]), xs - 0.3, xs + 0.3, color=C_EXP, lw=1.2, zorder=4)
            rows.append((key, gk, vals))
    ax.axhline(1, color=MUTED, lw=0.5, ls=':'); ax.axhline(0, color=MUTED, lw=0.4); ax.set_xticks([0, 1, 2, 4, 5, 6]); ax.set_xticklabels([c[1] for c in cols] * 2, fontsize=5)
    ax.text(1, 1.02, 'flash', transform=ax.get_xaxis_transform(), ha='center', fontsize=6.5, fontweight='bold'); ax.text(5, 1.02, 'expanding loom', transform=ax.get_xaxis_transform(), ha='center', fontsize=6.5, fontweight='bold')
    ax.set_ylabel('ratio to signal-like ROIs', fontsize=6); ax.set_ylim(-0.4, 1.3)
    ax.text(0.99, 0.02, 'leak: ~1, calcium: << 1\nred = median', transform=ax.transAxes, ha='right', va='bottom', fontsize=5.3, color=MUTED)
    # step in the first two frames as a fraction of the signal-like response (leak upper bound)
    # ---------------- d: neuropil coefficient, example 1540 + 1630
    ax = fig.add_subplot(gs[1, 0:3]); plabel(ax, 'd'); ex2 = 'AnimalRB24_261104_1540' if 'AnimalRB24_261104_1540' in D else ex
    R = D[ex2]; cf = np.array(R['coefs']); r = R['r']['face']; acc = np.where(R['sig'] | R['noise'])[0]
    for i in acc:
        neg = r[:, i].min() < -0.05 or r[2, i] < 0; ax.plot(cf, r[:, i], color=C_EXP if r[2, i] < 0 else FAINT, lw=0.9 if r[2, i] < 0 else 0.6, zorder=3 if r[2, i] < 0 else 1)
    ax.axhline(0, color=MUTED, lw=0.4); ax.axvline(0.5, color=MUTED, lw=0.4, ls=':'); ax.set_xlabel('neuropil coefficient c'); ax.set_ylabel('r with face motion'); ax.set_title(short(ex2) + ', all ROIs', loc='left', fontsize=6.5)
    ax.text(0.02, 0.03, 'red = coupling < 0 at c = 0.5', transform=ax.transAxes, fontsize=5.3, color=C_EXP)
    # ---------------- e: pooled, number of accepted ROIs flipping sign
    ax = fig.add_subplot(gs[1, 3:6]); plabel(ax, 'e'); flips = []; negs = []
    for n, R in D.items():
        r = R['r']['face']; m = (R['sig'] | R['noise']) & np.isfinite(r[2])
        if m.sum() < 5: continue
        fneg = [(r[i][m] < 0).mean() for i in range(len(R['coefs']))]; ax.plot(R['coefs'], fneg, '-', color=INK if pooled_flag(n) else FAINT, lw=0.7, alpha=0.8)
        flips.append(((np.sign(r[0][m]) != np.sign(r[-1][m]))).sum() / m.sum())
    ax.axvline(0.5, color=MUTED, lw=0.4, ls=':'); ax.set_xlabel('neuropil coefficient c'); ax.set_ylabel('fraction of accepted ROIs\nwith r(face) < 0'); ax.set_title('Per recording', loc='left', fontsize=6.5)
    ax.text(0.98, 0.02, 'sign flips, c 0 -> 1: median %.1f %%, max %.1f %%' % (100 * np.median(flips), 100 * np.max(flips)), transform=ax.transAxes, ha='right', va='bottom', fontsize=4.8, color=MUTED, bbox=dict(fc='white', ec='none', pad=1))
    # ---------------- f: ROI coupling vs neuropil coupling
    ax = fig.add_subplot(gs[1, 6:9]); plabel(ax, 'f'); xs_, ys_ = [], []
    for n, R in D.items():
        m = R['sig'] & np.isfinite(R['r']['face'][2]) & np.isfinite(R['r_neuropil']['face'])
        if m.sum() < 3 or not pooled_flag(n): continue
        ax.plot(R['r_neuropil']['face'][m], R['r']['face'][2][m], '.', ms=2.2, color=C_SIG, alpha=0.45, mew=0); xs_ += list(R['r_neuropil']['face'][m]); ys_ += list(R['r']['face'][2][m])
    ax.plot([-0.5, 1], [-0.5, 1], color=MUTED, lw=0.5, ls=':'); ax.axhline(0, color=MUTED, lw=0.4); ax.axvline(0, color=MUTED, lw=0.4)
    ax.set_xlabel('r(face) of the neuropil trace'); ax.set_ylabel('r(face) of the ROI'); ax.set_title('Signal-like ROIs', loc='left', fontsize=6.5)
    ax.text(0.03, 0.97, 'Spearman %.2f\nmedian ROI %.2f vs annulus %.2f' % (__import__('scipy.stats', fromlist=['spearmanr']).spearmanr(xs_, ys_)[0], np.median(ys_), np.median(xs_)), transform=ax.transAxes, va='top', fontsize=5.3, color=MUTED)
    # ---------------- g: accepted vs rejected
    ax = fig.add_subplot(gs[1, 9:12]); plabel(ax, 'g'); names = [n for n in D if D[n].get('rej') is not None]
    for n in names:
        R = D[n]; a = np.nanmedian(R['r']['face'][2][R['sig']]) if R['sig'].any() else np.nan; rj = np.nanmedian(R['rej']['r']['face']); pr = np.nanmean(R['rej']['r']['face'] > 0)
        sdot(ax, a, rj, n)
    ax.plot([-0.2, 1], [-0.2, 1], color=MUTED, lw=0.5, ls=':'); ax.axhline(0, color=MUTED, lw=0.4); ax.set_xlim(-0.1, 1); ax.set_ylim(-0.2, 0.6)
    ax.set_xlabel('median r(face), signal-like'); ax.set_ylabel('median r(face), rejected'); ax.set_title('Rejected ROIs', loc='left', fontsize=6.5)
    fig.text(0.07, 0.012, 'Filled = clean recordings up to 11-05, unflagged (pooled); hollow = 11-06 or later, or flagged (not pooled).  Shapes: circle RB24, square RB23, triangle RB22.  Counts = F - 0.5 Fneu of the suite2p traces at native frame rate (30 Hz), baseline = -1..0 s.', fontsize=5.5, color=MUTED, ha='left')
    savefig(fig, 'A_reference_checks')
    # numbers for the log
    for key in ('flash', 'loom_expand'):
        for gk in ('fneu_sig', 'rej_dim', 'rej_bright'):
            v = [x[1] for kk, g_, vals in rows if kk == key and g_ == gk for x in vals]
            print(key, gk, 'n=%d median ratio %.2f (range %.2f..%.2f)' % (len(v), np.median(v) if v else np.nan, np.min(v) if v else np.nan, np.max(v) if v else np.nan))
    print('sign flips c=0 -> 1: median %.1f%%  max %.1f%%' % (100 * np.median(flips), 100 * np.max(flips)))


if __name__ == '__main__':
    main()
