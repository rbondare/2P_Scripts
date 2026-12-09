"""Are the fibres that go DOWN with running real, or made by movement or by the background subtraction?  (after fibres.py)

    miniforge3\\python.exe -B fibre_checks.py
DOWN / UP fibre = response r below / above 0 in BOTH halves of the switches.
  immobile   correlation of each fibre with the pupil using only seconds without running and >= 3 s from any (pupil 1 s later).  Nothing moves, so a depth
             artefact of running cannot act.  Do the DOWN fibres go the opposite way to the UP fibres there too?
  spots      the same r for control spots (not axons).  A depth artefact would move them both ways about as much as the axons.
  background r from F alone (no neuropil subtraction) and from the neuropil alone, DOWN fibres.
  sharpness  suite2p's frame-to-reference correlation (corrXY), change from before to after a switch: a proxy for the field moving out of focus.
READING (written before running): the DOWN fibres are believed real only if (1) they are still DOWN without neuropil subtraction, (2) they also differ from
the UP fibres while immobile in the same direction, and (3) control spots swing much less.  Anything else = cannot be told apart from an artefact.
Output  plots/state_by_field/fibres/  fibre_checks.png  checks.txt.   Z: is only read.
"""
import os, sys, pickle
import numpy as np
from scipy import ndimage as ndi
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sbf
import running as RUN
import within as W
import fibres as FB
import pauses_look as PL
import brightness_qc as bq

SAVED = os.path.join(sbf.CACHE, 'fibre_checks.pkl')


def switch_response(R, ev, neuropil):
    S = {k: W.steps(R, ev[k], W.POST, neuropil=neuropil) for k in ev}
    return (np.nanmean(S['start'], 0) - np.nanmean(S['stop'], 0)) / 2


def analyse(name, d, log):
    B = FB.usable(name); R = W.load(name); ev = d['ev']; tc = B['tc']
    up = (d['rA'] > 0) & (d['rB'] > 0); down = (d['rA'] < 0) & (d['rB'] < 0)
    out = dict(mouse=d['mouse'], n=R['nf'], up=up, down=down, r=d['r'])
    out['r_F'] = switch_response(R, ev, 0.0)
    Rn = dict(R, f=R['fn'], fn=np.zeros_like(R['fn'])); out['r_np'] = switch_response(Rn, ev, 0.0)
    # immobile: fibres against the pupil
    X = sbf.xs_vars(name, ['PupilArea', 'PupilBad'])
    pup = np.asarray(X.get('PupilArea', []), float); bad = np.asarray(X.get('PupilBad', []), float)
    out['immobile'] = None
    if pup.size == tc.size and bad.size == tc.size:
        pup = np.where((bad > 0) | (pup <= 0), np.nan, pup)
        n = int(min(tc[-1], R['t'][-1])); still = ndi.binary_erosion(PL.bins(B['run'].astype(float), tc, n) <= 0.001, iterations=3)
        y = PL.slow_removed(PL.bins(pup, tc, n)); y = np.r_[y[1:], np.nan]                  # pupil 1 s later
        w5 = np.minimum((np.arange(n) // 300).astype(int), len(R['bad5']) - 1)
        use = still & np.isfinite(y) & ~R['bad5'][w5]
        if use.sum() >= 120:
            F = np.array([PL.bins(x, R['t'], n) for x in R['X']])
            use &= np.isfinite(F).all(0)
            out['immobile'] = np.array([np.corrcoef(F[i, use], y[use])[0, 1] for i in range(R['nf'])]); out['immobile_s'] = int(use.sum())
    # control spots
    S = W.spot_load(R)
    out['spots'] = None
    if S is not None: out['spots'] = switch_response(S, ev, bq.NEUROPIL)
    # sharpness
    ops = np.load(os.path.join(bq.s2p_dir(name), 'ops.npy'), allow_pickle=True).item()
    c = np.asarray(ops.get('corrXY', []), float)[:len(R['t'])]
    out['sharp'] = np.nan
    if len(c) == len(R['t']):
        def step(t_ev):
            v = []
            for te in t_ev:
                a0, a1, b0, b1 = np.searchsorted(R['t'], [te + W.PRE[0], te + W.PRE[1], te + W.POST[0], te + W.POST[1]])
                v.append(c[b0:b1].mean() - c[a0:a1].mean())
            return float(np.mean(v))
        out['sharp'] = 100 * (step(ev['start']) - step(ev['stop'])) / 2 / np.median(c)
    f = lambda a, m: '%+.1f' % a[m].mean() if m.any() else '-'
    log('  %s %s  up %2d down %2d of %2d | DOWN fibres: r %s, without neuropil subtr. %s, neuropil itself %s | immobile corr with pupil: up %s down %s | spots: %s | sharpness %+.2f %%' % (
        d['mouse'], sbf.label(name), up.sum(), down.sum(), R['nf'], f(d['r'], down), f(out['r_F'], down), f(out['r_np'], down),
        *(('%+.2f' % out['immobile'][m].mean() if out['immobile'] is not None and m.any() else '-') for m in (up, down)),
        '-' if out['spots'] is None else 'SD %.1f, %d of %d below 0 (axons SD %.1f)' % (out['spots'].std(), (out['spots'] < 0).sum(), len(out['spots']), d['r'].std()), out['sharp']))
    return out


def figure(res, path):
    fig, axs = plt.subplots(1, 3, figsize=(17, 6.2), gridspec_kw=dict(left=0.055, right=0.99, top=0.74, bottom=0.12, wspace=0.26))
    INK, INK2, GRID_C, UP, DN = '#191919', '#666666', '#dddddd', '#c0392b', '#2f6f9f'

    def head(ax, title, sub_):
        ax.set_title(title, fontsize=11, fontweight='bold', loc='left', pad=21)
        ax.annotate(sub_, xy=(0, 1), xycoords='axes fraction', xytext=(0, 6), textcoords='offset points', fontsize=8.5, color=INK2)

    # 1 immobile
    ax = axs[0]
    have = [(n, d) for n, d in res.items() if d['immobile'] is not None and d['down'].any() and d['up'].any()]
    a = np.array([d['immobile'][d['up']].mean() for _, d in have]); b = np.array([d['immobile'][d['down']].mean() for _, d in have])
    for x, y in zip(a, b): ax.plot([0, 1], [x, y], color=GRID_C, lw=1.2, zorder=1)
    ax.plot(np.zeros(len(a)), a, 'o', color=UP, ms=7); ax.plot(np.ones(len(b)), b, 'o', color=DN, ms=7)
    ax.axhline(0, color=INK, lw=0.8); ax.set_xticks([0, 1]); ax.set_xticklabels(['fibres that go UP\nwith running', 'fibres that go DOWN\nwith running'], fontsize=9); ax.set_xlim(-0.4, 1.4)
    ax.set_ylabel('correlation with the pupil while immobile', fontsize=9, color=INK2)
    lower = int(np.sum(b < a))
    head(ax, 'Immobile, they still behave differently' if len(a) and lower >= 0.8 * len(a) else 'Immobile, no clear difference', '%d recordings; DOWN below UP in %d   (mean %+.2f against %+.2f)' % (len(a), lower, b.mean() if len(b) else np.nan, a.mean() if len(a) else np.nan))
    # 2 spots
    ax = axs[1]
    have = [(n, d) for n, d in res.items() if d['spots'] is not None]
    for k, (n, d) in enumerate(have):
        ax.plot(np.full(len(d['r']), k - 0.16), d['r'], 'o', ms=4, color=INK2, alpha=0.7, mew=0)
        ax.plot(np.full(len(d['spots']), k + 0.16), d['spots'], 'x', ms=5, color=INK)
    ax.axhline(0, color=INK, lw=0.8); ax.set_xticks(range(len(have))); ax.set_xticklabels([sbf.label(n) for n, _ in have], fontsize=8.5)
    ax.set_ylabel('response to running (% of brightness)', fontsize=9, color=INK2)
    ratio = np.median([d['spots'].std() / d['r'].std() for _, d in have]) if have else np.nan
    head(ax, 'Static spots swing much less' if ratio < 0.5 else 'Static spots swing nearly as much', 'grey dots = fibres, x = control spots; spread of spots / spread of fibres = %.2f' % ratio)
    # 3 without subtraction
    ax = axs[2]
    x = np.concatenate([d['r'][d['down']] for d in res.values()]); y = np.concatenate([d['r_F'][d['down']] for d in res.values()])
    ax.plot(x, y, 'o', ms=4.5, color=DN, alpha=0.7, mew=0); lim = [min(x.min(), y.min()) * 1.05, max(y.max(), 1.0) * 1.1]
    ax.plot(lim, lim, color=INK2, lw=0.8, ls=(0, (3, 2))); ax.axhline(0, color=INK, lw=0.8); ax.axvline(0, color=INK, lw=0.8); ax.set_xlim(lim[0], 1); ax.set_ylim(lim)
    ax.set_xlabel('response of DOWN fibres, as analysed', fontsize=9, color=INK2); ax.set_ylabel('same, without subtracting the neuropil', fontsize=9, color=INK2)
    still = float(np.mean(y < 0))
    head(ax, 'Not made by the background subtraction' if still >= 0.8 else 'Partly made by the background subtraction', '%.0f %% of %d DOWN fibres stay below 0 without it' % (100 * still, len(y)))
    for ax in axs: [ax.spines[q].set_visible(False) for q in ('top', 'right')]; ax.tick_params(labelsize=8.5, colors=INK2)
    passed = len(a) and lower >= 0.8 * len(a) and ratio < 0.5 and still >= 0.8
    fig.suptitle('The axons that go down with running ' + ('look real' if passed else 'cannot be told apart from an effect of movement'), fontsize=14, fontweight='bold', color=INK, x=0.012, ha='left', y=0.96)
    fig.text(0.012, 0.875, 'RB24 and RB22.  A fibre counts as UP or DOWN only if both halves of the switches agree.', fontsize=9.5, color=INK2)
    fig.savefig(path, dpi=110); plt.close(fig); print('written', path)


def main():
    lines = []

    def log(s): print(s, flush=True); lines.append(s)

    recs, _, _ = pickle.load(open(FB.SAVED, 'rb'))
    res = {n: analyse(n, d, log) for n, d in recs.items()}
    n_up = sum(int(d['up'].sum()) for d in res.values()); n_dn = sum(int(d['down'].sum()) for d in res.values()); n = sum(d['n'] for d in res.values())
    log(''); log('ALL: %d fibres, %d UP (%.0f %%), %d DOWN (%.0f %%);  sharpness change at switches, median %+.2f %%' % (n, n_up, 100 * n_up / n, n_dn, 100 * n_dn / n, np.nanmedian([d['sharp'] for d in res.values()])))
    have = [d for d in res.values() if d['immobile'] is not None and d['down'].any() and d['up'].any()]
    log('immobile: DOWN below UP in %d of %d recordings; mean correlation with the pupil UP %+.2f, DOWN %+.2f' % (
        sum(d['immobile'][d['down']].mean() < d['immobile'][d['up']].mean() for d in have), len(have), np.mean([d['immobile'][d['up']].mean() for d in have]), np.mean([d['immobile'][d['down']].mean() for d in have])))
    r = [np.corrcoef(d['r'], d['immobile'])[0, 1] for d in res.values() if d['immobile'] is not None]
    log('across fibres, response to running against immobile pupil correlation: median r %+.2f, above 0 in %d of %d recordings' % (np.median(r), sum(v > 0 for v in r), len(r)))
    open(os.path.join(FB.OUT, 'checks.txt'), 'w').write('\n'.join(lines) + '\n')
    pickle.dump(res, open(SAVED, 'wb'))
    figure(res, os.path.join(FB.OUT, 'fibre_checks.png'))


if __name__ == '__main__':
    if sys.argv[1:] == ['figure']: figure(pickle.load(open(SAVED, 'rb')), os.path.join(FB.OUT, 'fibre_checks.png'))
    else: main()
