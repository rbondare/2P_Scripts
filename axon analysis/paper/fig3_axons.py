"""Figure 3: do all axons carry the signal equally?  Spontaneous time only.

    miniforge3\\python.exe -B fig3_axons.py            compute, then figure, numbers, legend
    miniforge3\\python.exe -B fig3_axons.py figure     redraw from the saved results

SHARED SIGNAL  share of the fibres' variance that one common time course explains (largest eigenvalue of their correlation matrix / number of fibres),
  against the same with every fibre shifted in time on its own.  Needs >= 8 fibres and >= 120 s.
RUNNING RESPONSE of a fibre  (mean step at running starts - mean step at stops) / 2; switches and windows as in Figure 1.  Needs >= 4 starts, >= 4 stops, >= 8 fibres.
REPEATABLE  the response from odd against even switches; and the same fibres (matched by position) in two recordings of one field.
OPTICS  a fibre partly out of focus carries more background light and would answer less in every recording.  Checked by removing, within each recording, what
  the share of the ROI light above its surroundings and the ROI brightness predict, and repeating the three comparisons.
PUPIL AT REST  correlation of a fibre with pupil diameter 1 s later, using only time >= 3 s from any running (independent of the running response).
"""
import os, sys, csv, pickle, itertools
import numpy as np
from scipy import ndimage as ndi
import paper_common as pc
from paper_common import plt, INK, INK2, MOUSE_C, MICE
import sets as SS
import match as mt
import sbf
import brightness_qc as bq
import fibres as FB
import bundle as bd
from fig2_behaviour import prepare

DT = bd.DT
MIN_SW, MIN_FIB, MIN_SHARED, MIN_S = 4, 8, 6, 120.0
PRE, POST = (-4.0, -1.0), (1.0, 4.0)
N_NULL = 500
EXAMPLE, EXAMPLE_S = 'AnimalRB24_261021_1630', 300.0
PAIRS = [('AnimalRB24_261105_1423', 'AnimalRB24_261105_1520'), ('AnimalRB24_261105_1423', 'AnimalRB24_261105_1549'),
         ('AnimalRB24_261105_1520', 'AnimalRB24_261105_1549'), ('AnimalRB24_261023_1453', 'AnimalRB24_261023_1538')]
SAVED = os.path.join(pc.CACHE, 'fig3_results.pkl')


def steps(F, times):
    """switches x fibres: mean of the signal in POST minus mean in PRE"""
    out = np.full((len(times), len(F)), np.nan)
    for e, t in enumerate(times):
        a0, a1, b0, b1 = [int(round((t + d) / DT)) for d in (*PRE, *POST)]
        if a0 < 0 or b1 > F.shape[1]: continue
        out[e] = np.nanmean(F[:, b0:b1], 1) - np.nanmean(F[:, a0:a1], 1)
    return out


def responses(F, D, rng):
    """per fibre: running response (all switches, odd, even), with the drift at random stimulus-free times removed"""
    got = {}
    for kind in ('start', 'stop'):
        t_ev, pool = D['switch'][kind]
        if len(t_ev) < MIN_SW: return None
        near = [pool[(np.abs(pool - t) >= 20) & (np.abs(pool - t) <= 600)] for t in t_ev]
        near = [c if len(c) else pool for c in near]
        drift = np.nanmean([np.nanmean(steps(F, [c[rng.integers(len(c))] for c in near]), 0) for _ in range(N_NULL // 5)], 0)
        got[kind] = steps(F, t_ev) - drift
    half = lambda s: (np.nanmean(got['start'][s], 0) - np.nanmean(got['stop'][s], 0)) / 2
    return dict(r=half(slice(None)), rA=half(slice(0, None, 2)), rB=half(slice(1, None, 2)), n_start=len(got['start']), n_stop=len(got['stop']))


def optics(name, groups):
    """per fibre (groups of ROI rows): share of the ROI light that is above its surroundings, and its brightness"""
    D = bd.load(name); d = bq.s2p_dir(name); dark = sbf.dark_level(name)
    F = np.load(os.path.join(d, 'F.npy'), mmap_mode='r'); Fn = np.load(os.path.join(d, 'Fneu.npy'), mmap_mode='r')
    f = np.array([np.mean(F[i]) for i in D['rois']]); fn = np.array([np.mean(Fn[i]) for i in D['rois']])
    return np.array([((f - fn) / (f - dark))[g].mean() for g in groups]), np.array([(f - dark)[g].mean() for g in groups])


def without(y, o):
    """y with the part that the optics values predict removed"""
    A = np.stack([np.ones(len(y)), *o], 1)
    return y - A @ np.linalg.lstsq(A, y, rcond=None)[0]


def shared_share(Z, rng, n=200):
    """largest eigenvalue / number of fibres, and the same with every fibre shifted independently"""
    Z = (Z - Z.mean(1, keepdims=True)) / Z.std(1, keepdims=True); N = Z.shape[1]
    top = lambda A: float(np.linalg.eigvalsh(A @ A.T / N)[-1] / len(A))
    null = [top(np.stack([np.roll(z, rng.integers(N // 10, N - N // 10)) for z in Z])) for _ in range(n)]
    return top(Z), float(np.mean(null)), float(np.percentile(null, 97.5))


def analyse(name):
    D = bd.load(name); rng = np.random.default_rng(int(name[-4:]) + int(name[-11:-5]))
    F = bd.fibre_mean(D['roi_raw'], D['fib']); det = D['fib_det']
    use = D['spont'] & np.isfinite(det).all(0)
    out = dict(name=name, mouse=D['mouse'], n_fib=len(F))
    if len(F) >= MIN_FIB and use.sum() * DT >= MIN_S:
        out['share'] = shared_share(det[:, use].astype(float), rng)
    if len(F) >= MIN_FIB and not D['run_why_not']:
        got = responses(F, D, rng)
        if got:
            out['resp'] = got
            out['optics'] = optics(name, [np.flatnonzero(D['fib'] == k) for k in range(len(F))])
            still = ndi.binary_erosion(np.nan_to_num(D['run'], nan=1.0) <= 0.001, iterations=int(3 / DT))
            pup = prepare(D['pupil']); later = np.r_[pup[int(1 / DT):], np.full(int(1 / DT), np.nan)]
            m = use & still & np.isfinite(later)
            if m.sum() * DT >= MIN_S:
                out['rest'] = np.array([np.corrcoef(det[i, m], later[m])[0, 1] for i in range(len(F))]); out['rest_s'] = float(m.sum() * DT)
    if name == EXAMPLE:
        L = int(EXAMPLE_S / DT); run = np.nan_to_num(D['run']) > 0.5
        starts = [i for i in range(0, len(run) - L, int(5 / DT)) if D['spont'][i:i + L].all()]
        i0 = max(starts, key=lambda i: np.sum(run[i + 1:i + L] != run[i:i + L - 1]) - 20 * abs(run[i:i + L].mean() - 0.4))
        out['example'] = dict(det=det[:, i0:i0 + L].astype(np.float32), run=run[i0:i0 + L], img=D['img'], pix=D['pix'], fib=D['fib'], py=D['py'], px=D['px'])
    return out


def matched_pair(a, b, log):
    """the fibres of recording a that are found again in b, each recording's running response measured from its own ROIs of that fibre"""
    key = 'paper_%s_%s' % (a[-11:], b[-11:])
    SS.SETS[key] = dict(title=key, animal=pc.mouse(a), ref=a, sessions=[a, b], extra=[])
    M = mt.match_set(key, verbose=False)
    out = {}; light = {}; ids = sorted({x['fibre'] for x in M['axons']})
    rows = {}
    for n in (a, b):
        D = bd.load(n); at = {int(r): i for i, r in enumerate(D['rois'])}
        rows[n] = (D, [[at[x[n]] for x in M['axons'] if x['fibre'] == f and x[n] in at] for f in ids])
    keep = [i for i in range(len(ids)) if rows[a][1][i] and rows[b][1][i]]
    if len(keep) < MIN_SHARED: log('%s / %s: only %d shared fibres' % (pc.label(a), pc.label(b), len(keep))); return None
    for tag, n in (('a', a), ('b', b)):
        D, groups = rows[n]
        F = np.stack([np.nanmean(D['roi_raw'][groups[i]], 0) for i in keep])
        got = responses(F, D, np.random.default_rng(int(n[-4:])))
        if got is None or D['run_why_not']: log('%s / %s: too few running switches' % (pc.label(a), pc.label(b))); return None
        out[tag] = got['r']; light[tag] = optics(n, [groups[i] for i in keep])
    log('%s / %s: %d shared fibres, r = %.2f' % (pc.label(a), pc.label(b), len(keep), np.corrcoef(out['a'], out['b'])[0, 1]))
    return dict(a=a, b=b, mouse=pc.mouse(a), n=len(keep), ra=out['a'], rb=out['b'], oa=light['a'], ob=light['b'])


def summary(res, pairs):
    rng = np.random.default_rng(12); S = {}
    have = [r for r in res if 'resp' in r]
    S['halves'] = FB.pooled_r([(r['resp']['rA'], r['resp']['rB']) for r in have], rng)
    if pairs: S['pairs'] = FB.pooled_r([(p['ra'], p['rb']) for p in pairs], rng)
    S['rest'] = FB.pooled_r([(r['resp']['r'], r['rest']) for r in have if 'rest' in r], rng)
    S['halves_opt'] = FB.pooled_r([(without(r['resp']['rA'], r['optics']), without(r['resp']['rB'], r['optics'])) for r in have], rng)
    if pairs: S['pairs_opt'] = FB.pooled_r([(without(p['ra'], p['oa']), without(p['rb'], p['ob'])) for p in pairs], rng)
    S['rest_opt'] = FB.pooled_r([(without(r['resp']['r'], r['optics']), without(r['rest'], r['optics'])) for r in have if 'rest' in r], rng)
    S['optics_share'] = FB.pooled_r([(r['optics'][0], r['resp']['r']) for r in have], rng)
    sh = [r for r in res if 'share' in r]
    S['share'] = pc.by_mouse([(r['mouse'], 100 * r['share'][0]) for r in sh]); S['share_null'] = pc.by_mouse([(r['mouse'], 100 * r['share'][1]) for r in sh])
    S['share_above'] = (sum(r['share'][0] > r['share'][2] for r in sh), len(sh))
    r_all = np.concatenate([r['resp']['r'] for r in have]); both_down = np.concatenate([(r['resp']['rA'] < 0) & (r['resp']['rB'] < 0) for r in have])
    S['fibres'] = (len(r_all), int((r_all > 0).sum()), int(both_down.sum()), len(have))
    return S


def write(res, pairs, S):
    with open(os.path.join(pc.OUT, 'Figure3_numbers.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['mouse', 'recording', 'fibre', 'running_response_pct', 'odd', 'even', 'pupil_corr_at_rest', 'shared_share_pct', 'shared_share_shifted_pct'])
        for r in res:
            share = ('%.1f' % (100 * r['share'][0]), '%.1f' % (100 * r['share'][1])) if 'share' in r else ('', '')
            if 'resp' not in r: w.writerow([r['mouse'], pc.label(r['name']), '', '', '', '', '', *share]); continue
            for i in range(r['n_fib']):
                w.writerow([r['mouse'], pc.label(r['name']), i + 1, '%.2f' % r['resp']['r'][i], '%.2f' % r['resp']['rA'][i], '%.2f' % r['resp']['rB'][i], '%.3f' % r['rest'][i] if 'rest' in r else '', *share])
        w.writerow([]); w.writerow(['pair', 'shared_fibres', 'r_of_responses'])
        for p in pairs: w.writerow(['%s / %s' % (pc.label(p['a']), pc.label(p['b'])), p['n'], '%.2f' % np.corrcoef(p['ra'], p['rb'])[0, 1]])
    nf, up, down, nrec = S['fibres']
    text = """# Figure 3. One signal is shared by the axons, and they differ repeatably in how strongly they carry it

Spontaneous time only.

**a**, One recording (%s): every fibre (rows, strongest running response on top) over five minutes; the bar above marks running. Right, the field with each
fibre coloured by its running response.
**b**, Share of the fibres' variance explained by one common time course, per recording, and the same with each fibre shifted in time on its own.
**c**, Each fibre's running response from the odd against the even running switches. **d**, The same fibres in two recordings of one field on the same day.
**e**, Running response against the fibre's correlation with the pupil while the mouse was at rest. In c-e values are standardised within each recording.

- Common time course: %s; above the shifted control in %d of %d recordings.
- Odd against even switches: r = %.2f, p = %.4f (%d fibres, %d recordings).
- Same fibres in another recording: %s
- Running response against pupil at rest: r = %.2f, p = %.4f.
- Optics (share of ROI light above its surroundings, brightness) removed: odd against even r = %.2f; same fibres in another recording r = %s; against pupil at
  rest r = %.2f.  The agreement across recordings is therefore partly optical.
- %d of %d fibres rise with running. %d fall in both halves of the switches. These are not reported as suppressed: control spots that are not axons
  swing about as much, so they cannot be told apart from an effect of movement.

Neighbouring fibres may belong to the same neuron, so fibre counts overstate the number of independent units; p values from fibre shuffles are optimistic.
""" % (pc.label(EXAMPLE), '; '.join('%s %.0f %% (shifted %.0f %%)' % (m, v['mean'], S['share_null'][m]['mean']) for m, v in S['share'].items()),
       *S['share_above'], S['halves']['r'], S['halves']['p'], S['halves']['n'], S['halves']['k'],
       'r = %.2f, p = %.4f (%d fibre pairs, %d recording pairs, one mouse).' % (S['pairs']['r'], S['pairs']['p'], S['pairs']['n'], S['pairs']['k']) if 'pairs' in S else 'not testable.',
       S['rest']['r'], S['rest']['p'], S['halves_opt']['r'], '%.2f (p = %.3f)' % (S['pairs_opt']['r'], S['pairs_opt']['p']) if 'pairs_opt' in S else '-', S['rest_opt']['r'], up, nf, down)
    open(os.path.join(pc.OUT, 'Figure3_legend.md'), 'w', encoding='utf-8').write(text)


# ------------------------------------------------------------------------------------------------ figure
def panel_example(fig, gs, E, resp):
    order = np.argsort(-resp)
    left = gs[0].subgridspec(2, 1, height_ratios=[0.08, 1.0], hspace=0.03)
    top = fig.add_subplot(left[0]); ax = fig.add_subplot(left[1])
    n = E['det'].shape[1]; t = np.arange(n) * DT
    top.imshow(E['run'][None, :], aspect='auto', cmap='Greys', vmin=0, vmax=1.6, extent=(0, EXAMPLE_S, 0, 1), interpolation='nearest')
    top.set_yticks([]); top.set_xticks([]); [s.set_visible(False) for s in top.spines.values()]
    top.annotate('running', xy=(0, 0.5), xycoords='axes fraction', xytext=(-4, 0), textcoords='offset points', ha='right', va='center', fontsize=6)
    lim = float(np.nanpercentile(np.abs(E['det']), 98))
    im = ax.imshow(E['det'][order], aspect='auto', cmap='RdBu_r', vmin=-lim, vmax=lim, extent=(0, EXAMPLE_S, len(order), 0), interpolation='nearest')
    ax.set_yticks([]); ax.set_ylabel('%d fibres' % len(order), labelpad=3); [s.set_visible(False) for s in ax.spines.values()]
    ax.set_xticks([0, 60, 120, 180, 240, 300]); ax.set_xlabel('time (s)', labelpad=1)
    cax = ax.inset_axes([1.012, 0.25, 0.014, 0.5]); cb = fig.colorbar(im, cax=cax); cb.outline.set_visible(False); cax.tick_params(labelsize=5.5, length=1.5)
    cax.set_title('% ', fontsize=5.5, pad=2)

    ax_i = fig.add_subplot(gs[1]); ax_i.set_anchor('N')
    img = E['img']; h, w = img.shape; lo, hi = np.percentile(img, [1, 99.3])
    ax_i.imshow(np.clip((img - lo) / (hi - lo), 0, 1) ** 0.8 * 0.8, cmap='gray', vmin=0, vmax=1, extent=[0, w * E['px'], h * E['py'], 0], aspect='equal')
    top_v = float(np.max(np.abs(resp))); cmap = plt.get_cmap('RdBu_r')
    for k in range(len(resp)):
        rgba = cmap(0.5 + 0.5 * resp[k] / top_v)
        for i in np.flatnonzero(E['fib'] == k):
            yy, xx = E['pix'][i]; m = np.zeros((h, w, 4)); m[yy, xx] = rgba
            ax_i.imshow(m, extent=[0, w * E['px'], h * E['py'], 0], aspect='equal', interpolation='nearest')
    ax_i.set_xticks([]); ax_i.set_yticks([]); [s.set_visible(False) for s in ax_i.spines.values()]
    sm = plt.cm.ScalarMappable(norm=plt.Normalize(-top_v, top_v), cmap=cmap)
    cax = ax_i.inset_axes([0.2, -0.13, 0.6, 0.055]); cb = fig.colorbar(sm, cax=cax, orientation='horizontal'); cb.outline.set_visible(False)
    cax.tick_params(labelsize=5.5, length=1.5); cax.set_xlabel('running response (%)', fontsize=6, labelpad=1)
    return top, ax_i


def scatter(ax, S, groups, mice, xlabel, ylabel):
    k = 0
    for (a, _), m in zip(groups, mice):
        ax.plot(S['x'][k:k + len(a)], S['y'][k:k + len(a)], 'o', ms=2.4, color=MOUSE_C[m], alpha=0.5, mew=0); k += len(a)
    lim = 3.2
    ax.plot([-lim, lim], [-lim * S['r'], lim * S['r']], color=INK, lw=1.3); ax.axhline(0, color=INK2, lw=0.5); ax.axvline(0, color=INK2, lw=0.5)
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_xticks([-2, 0, 2]); ax.set_yticks([-2, 0, 2])
    ax.set_xlabel(xlabel, labelpad=1); ax.set_ylabel(ylabel, labelpad=0)


def p_text(p): return 'p < 0.001' if p < 0.001 else 'p = %.3f' % p


def figure(res, pairs):
    S = summary(res, pairs); pc.style()
    fig = plt.figure(figsize=(7.2, 5.4))
    ex = next(r for r in res if 'example' in r)
    top = fig.add_gridspec(1, 2, left=0.075, right=0.985, top=0.925, bottom=0.53, width_ratios=[2.5, 1.0], wspace=0.17)
    ax_a, ax_i = panel_example(fig, top, ex['example'], ex['resp']['r'])
    bottom = fig.add_gridspec(1, 4, left=0.07, right=0.985, top=0.34, bottom=0.1, width_ratios=[0.85, 1.0, 1.0, 1.0], wspace=0.46)
    axb, axc, axd, axe = [fig.add_subplot(bottom[i]) for i in range(4)]
    # b: shared signal
    for r in res:
        if 'share' in r: axb.plot([0, 1], [100 * r['share'][0], 100 * r['share'][1]], color=MOUSE_C[r['mouse']], lw=0.6, alpha=0.5, marker='o', ms=2.2, mew=0)
    for m, v in S['share'].items():
        axb.plot([0, 1], [v['mean'], S['share_null'][m]['mean']], color=MOUSE_C[m], lw=2.0, marker='D', ms=3.6, mec='white', mew=0.5)
    axb.set_xlim(-0.3, 1.3); axb.set_xticks([0, 1]); axb.set_xticklabels(['axons', 'shifted\nin time']); axb.set_ylim(0, 100); axb.set_ylabel('variance in one\ncommon signal (%)', labelpad=0)
    # c, d, e
    have = [r for r in res if 'resp' in r]
    scatter(axc, S['halves'], [(r['resp']['rA'], r['resp']['rB']) for r in have], [r['mouse'] for r in have], 'odd switches', 'even switches')
    if 'pairs' in S: scatter(axd, S['pairs'], [(p['ra'], p['rb']) for p in pairs], [p['mouse'] for p in pairs], 'one recording', 'another recording')
    rest = [r for r in have if 'rest' in r]
    scatter(axe, S['rest'], [(r['resp']['r'], r['rest']) for r in rest], [r['mouse'] for r in rest], 'running response', 'pupil correlation at rest')
    main = S['share'].get('RB24', next(iter(S['share'].values())))
    pc.title(ax_a, 'The axons rise and fall together, some more than others  (%s)' % pc.label(ex['name']))
    pc.title(ax_i, 'Responses across the field')
    sig = lambda s: s['p'] < 0.05 and s['r'] > 0
    pc.title(axb, 'One shared signal' if S['share_above'][0] >= 0.75 * S['share_above'][1] else 'Little shared', '%d of %d rec. above' % S['share_above'])
    pc.title(axc, 'Differences repeat' if sig(S['halves']) else 'No repeatable difference', 'r = %.2f (optics out: %.2f)' % (S['halves']['r'], S['halves_opt']['r']))
    if 'pairs' in S:
        pc.title(axd, 'Again later that day' if sig(S['pairs_opt']) else 'Partly optical', 'r = %.2f (optics out: %.2f)' % (S['pairs']['r'], S['pairs_opt']['r']))
    else:
        pc.title(axd, 'Not testable')
    pc.title(axe, 'Also seen at rest' if sig(S['rest']) else 'Not seen at rest', 'r = %.2f (optics out: %.2f)' % (S['rest']['r'], S['rest_opt']['r']))
    pc.mouse_legend(fig, 0.43, [m for m in MICE if m in S['share']])
    for ax, ch, dx in ((ax_a, 'a', 0.45), (axb, 'b', 0.42), (axc, 'c', 0.32), (axd, 'd', 0.32), (axe, 'e', 0.32)):
        pc.letter(fig, ax, ch, dx=dx, dy=0.04 if ch == 'a' else 0.2)
    pc.save(fig, 'Figure3_axons')
    write(res, pairs, S)
    print('common signal:', {m: (round(v['mean']), round(S['share_null'][m]['mean']), v['n']) for m, v in S['share'].items()}, 'above control', S['share_above'])
    for k in ('halves', 'pairs', 'rest', 'halves_opt', 'pairs_opt', 'rest_opt', 'optics_share'):
        if k in S: print(k, 'r %.2f p %.4f n %d groups %d positive %d' % (S[k]['r'], S[k]['p'], S[k]['n'], S[k]['k'], sum(v > 0 for v in S[k]['each'])))
    print('fibres %d, up %d, down in both halves %d (%d recordings)' % S['fibres'])


def main():
    if sys.argv[1:] == ['figure']: figure(*pickle.load(open(SAVED, 'rb'))); return
    res = [analyse(n) for n in bd.ensure()]
    pairs = [p for p in (matched_pair(a, b, print) for a, b in PAIRS) if p]
    pickle.dump((res, pairs), open(SAVED, 'wb'))
    figure(res, pairs)


if __name__ == '__main__':
    main()
