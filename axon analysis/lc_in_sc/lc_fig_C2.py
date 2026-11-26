"""Figure C2: WHEN is the axon activity around saccades higher?  Time course of saccade windows minus their behaviour-matched controls.
usage: python lc_fig_C2.py   (reads cache/sacc[_<variant>]_<session>.pkl from lc_saccade.py)
Same pairs, recordings and pooling as figure C: clean unflagged recordings, mean of the per-animal means, 95% hierarchical bootstrap at every time point.
Time resolution is the 5 Hz grid (0.2 s; bin 0 holds the saccade onset); the calcium indicator adds its own delay, so differences of ~0.2 s cannot be resolved."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lc_common import *
from lc_fig_C import pooled_flag, eff

VARIANTS = [('', 'Matched: face, whisk, ball,\npupil before the window'), ('pupilin_dyn', '+ pupil inside the window\nand within-window dynamics'), ('shiftm', '+ brain shift')]
BEH = [('face', 'face motion', C_BEH['face']), ('whisk', 'whisking', C_BEH['whisk']), ('loco', 'ball', C_BEH['ball']), ('pupil', 'pupil', C_BEH['pupil']), ('shift', 'brain shift', MUTED)]
T_LO, T_HI = -4.0, 4.0


def load(vn):
    out = {}
    for n in usable():
        f = os.path.join(CACHE, 'sacc%s_%s.pkl' % (('_' + vn) if vn else '', n))
        if not (pooled_flag(n) and os.path.exists(f)): continue
        R = pickle.load(open(f, 'rb'))
        if R.get('error') is None and eff(R, 'all_post'): out[n] = R
    return out


def pooled(D, key, n_boot=2000):
    """(tau, est, lo, hi, per-animal means, n recordings); the axon is in SD of the recording's axon mean, behaviours in z"""
    names, rows, tau = [], [], None
    for n, R in D.items():
        rr = R['res']['all_post']; tr = rr.get('traces', {})
        if key not in tr: continue
        tau = rr['tau']; m = (tau >= T_LO - 1e-6) & (tau <= T_HI + 1e-6)
        rows.append(tr[key]['diff_mean'][m] / (R['sd_P'] if key == 'P' else 1.0)); names.append(n)
    if not rows: return None
    X = np.array(rows); tau = tau[(tau >= T_LO - 1e-6) & (tau <= T_HI + 1e-6)]
    H = [hboot(X[:, i], names, n_boot=n_boot) for i in range(X.shape[1])]
    animals = {a: np.nanmean(X[[animal(n) == a for n in names]], 0) for a in sorted({animal(n) for n in names})}
    return tau, np.array([h['est'] for h in H]), np.array([h['lo'] for h in H]), np.array([h['hi'] for h in H]), animals, len(names)


def main():
    fig, axs = plt.subplots(2, 3, figsize=(W2, 105 * MM), sharex=True, sharey='row', gridspec_kw=dict(left=0.07, right=0.985, top=0.88, bottom=0.14, hspace=0.18, wspace=0.12))
    for j, (vn, title) in enumerate(VARIANTS):
        D = load(vn); ax = axs[0, j]
        tau, est, lo, hi, animals, nrec = pooled(D, 'P')
        for a, y in animals.items(): ax.plot(tau, y, color=C_SIG, lw=0.5, alpha=0.45, ls={'RB22': ':', 'RB23': '--', 'RB24': '-'}.get(a, '-'), label=a)
        ax.fill_between(tau, lo, hi, color=C_SIG, alpha=0.18, lw=0); ax.plot(tau, est, color=C_SIG, lw=1.6, label='pooled, 95 % bootstrap')
        if vn == '':                                                   # same pairs, behaviour + brain-shift time course regressed out as well (lc_saccade_resid.py)
            fs_ = {n: os.path.join(CACHE, 'saccresid_shift_%s.pkl' % n) for n in D}; fs_ = {n: f for n, f in fs_.items() if os.path.exists(f)}
            if fs_:
                L = [pickle.load(open(f, 'rb')) for f in fs_.values()]; m = (L[0]['tau'] >= T_LO - 1e-6) & (L[0]['tau'] <= T_HI + 1e-6)
                Y = np.array([o['left'][m] for o in L]); Hl = [hboot(Y[:, i], list(fs_), n_boot=2000) for i in range(Y.shape[1])]
                ax.fill_between(L[0]['tau'][m], [h['lo'] for h in Hl], [h['hi'] for h in Hl], color=INK, alpha=0.12, lw=0)
                ax.plot(L[0]['tau'][m], [h['est'] for h in Hl], color=INK, lw=1.4, label='left after also regressing out\nbehaviour + brain shift over time')
        ax.set_title('%s  (%d recordings)' % (title, nrec), loc='left', fontsize=6.2)
        i0 = int(np.argmin(np.abs(tau))); pk = int(np.nanargmax(est))
        print('%-12s axon: at -4 s %+.3f | -2 s %+.3f | -1 s %+.3f | -0.4 s %+.3f | onset bin %+.3f [%+.3f, %+.3f] | +0.6 s %+.3f | +1.6 s %+.3f | +4 s %+.3f | largest %+.3f at %+.1f s' % (
            vn or 'default', est[0], est[int(np.argmin(np.abs(tau + 2)))], est[int(np.argmin(np.abs(tau + 1)))], est[int(np.argmin(np.abs(tau + 0.4)))], est[i0], lo[i0], hi[i0],
            est[int(np.argmin(np.abs(tau - 0.6)))], est[int(np.argmin(np.abs(tau - 1.6)))], est[-1], est[pk], tau[pk]))
        for a, y in animals.items(): print('              %s: before (-1.6..0) %+.3f, after (0..1.6) %+.3f' % (a, np.nanmean(y[(tau >= -1.6 - 1e-6) & (tau < -1e-6)]), np.nanmean(y[(tau >= -1e-6) & (tau < 1.6 - 1e-6)])))
        bx = axs[1, j]
        for key, lab, col in BEH:
            p = pooled(D, key, n_boot=500)
            if p is None: continue
            t_, e_, l_, h_, _, _ = p; bx.fill_between(t_, l_, h_, color=col, alpha=0.12, lw=0); bx.plot(t_, e_, color=col, lw=1.0, label=lab)
            k = int(np.nanargmax(np.abs(e_)))
            print('              %-6s difference: largest %+.3f z at %+.1f s | at onset %+.3f' % (key, e_[k], t_[k], e_[int(np.argmin(np.abs(t_)))]))
        bx.set_xlabel('time from saccade onset (s)'); bx.legend(frameon=False, fontsize=4.6, loc='upper left', ncol=2)
        for q in (ax, bx): q.axvline(0, color=INK, lw=0.5, ls='--'); q.axhline(0, color=MUTED, lw=0.4)
    axs[0, 0].set_ylabel('axons: saccade minus control\n(SD of axon mean)'); axs[1, 0].set_ylabel('behaviour: saccade minus\ncontrol (z)')
    axs[0, 0].legend(frameon=False, fontsize=4.6, loc='upper left')
    fig.text(0.07, 0.97, 'When is LC axon activity higher around saccades?  (saccades > about 4 deg, onsets corrected 2026-11-25)', fontsize=7, weight='bold', color=INK)
    fig.text(0.07, 0.015, 'Clean unflagged recordings up to 11-05.  Thin blue lines = single animals.  Top row: what is left after matching.  Bottom row: how well the behaviour was matched over time (flat = well matched).\n5 Hz grid (0.2 s bins); calcium indicator delay not removed.  Black line (first column) uses the same pairs as that column.', fontsize=5.2, color=MUTED)
    savefig(fig, 'C2_saccade_timecourse')


if __name__ == '__main__':
    main()
