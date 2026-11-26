"""Is the axon rise at saccade onset a body-movement signal?   usage: python lc_saccade_body.py [--figure-only]
Needs cache/sacc_<session>.pkl (lc_saccade.py) and 2P_cache/body_motion/<session>.npz (lc_body_motion.py).  Clean unflagged recordings of figure C.

Tests, written down before the body data were looked at:
  A  does the body move at saccade onset?            video motion per region, 50 Hz, aligned to the onsets (baseline -3..-2 s)
  B  does removing body movement flatten the rise?   axon mean regressed on face, whisk, ball, pupil, brain shift (model 'behaviour') and the same plus body-region motion
                                                     and 30 motion-SVD components of the whole frame (model 'behaviour + body'), lags -2..+2 s, HELD-OUT predictions
                                                     (8 contiguous folds, 5 s purge); what is left is compared between saccades and their matched controls (same pairs as figure C)
  C  is the rise there when the body stays still?    saccades split by the peak whole-frame motion in -0.4..+0.8 s (thirds within each recording)
  D  calibration: can this regression remove axon changes at movement bursts WITHOUT a saccade?  If not, B means little.
Rise across onset = mean(+0.2..+0.6 s) - mean(-0.6..-0.2 s), as in lc_saccade_resid.py."""
import sys, os, pickle, traceback
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lc_common import *
import lc_saccade
import matched_behaviour as mb
import xs_common as xc
from stim_response import fit_ridge, predict
from lc_fig_C import pooled_flag, eff

BODY = r'C:\Users\rbondarenko\2P_cache\body_motion'
LAGS = np.round(np.arange(-2.0, 2.01, 0.2) / DT).astype(int)
TAU = np.arange(int(round(-4 / DT)), int(round(4 / DT)) + 1)
WIN50 = np.arange(-150, 151)                     # -3..+3 s at 50 Hz
REGION_LABEL = {'all': 'whole frame', 'ear': 'ear', 'back': 'neck / back', 'chest': 'chest / forelimb', 'headtop': 'head top', 'snout': 'snout', 'ball': 'ball surface'}


def names_pooled():
    out = []
    for n in usable():
        f = os.path.join(CACHE, 'sacc_%s.pkl' % n)
        if pooled_flag(n) and os.path.exists(f) and eff(pickle.load(open(f, 'rb')), 'all_post'): out.append(n)
    return out


def heldout(X, y, folds=8, purge=int(5 / DT)):
    ok = np.isfinite(X).all(1) & np.isfinite(y); idx = np.where(ok)[0]; n = len(idx); e = np.linspace(0, n, folds + 1).astype(int)
    out = np.full(len(y), np.nan)
    for f in range(folds):
        te = idx[e[f]:e[f + 1]]; tr = idx[np.r_[0:max(0, e[f] - purge), min(n, e[f + 1] + purge):n]]
        model = fit_ridge(X[tr], y[tr])
        out[te] = predict(model, X[te])
    return out


def r2(y, yhat):
    ok = np.isfinite(y) & np.isfinite(yhat); return float(1 - np.var(y[ok] - yhat[ok]) / np.var(y[ok]))


def lagged(cols):
    return np.concatenate([np.stack([np.roll(c, -l) for l in LAGS], 1) for c in cols], 1)


def traces(x, anchors, tau=TAU):
    ii = np.asarray(anchors, int)[:, None] + tau[None, :]; o = np.full(ii.shape, np.nan); v = (ii >= 0) & (ii < len(x)); o[v] = x[ii[v]]; return o


def pair_diff(x, focal, refs):
    return np.nanmean(traces(x, focal) - np.stack([np.nanmean(traces(x, r), 0) for r in refs], 0), 0)


def eta(x, anchors):
    return np.nanmean(traces(x, anchors), 0)


def run(name):
    R0 = pickle.load(open(os.path.join(CACHE, 'sacc_%s.pkl' % name), 'rb')); rr = R0['res']['all_post']; sd = R0['sd_P']
    focal = np.asarray(rr['focal_bins'], int); refs = rr['ref_bins']
    R = lc_saccade.RecS(name, par=dict(n_sur=100)); mb.get_contrasts(R); X = R.S.X; nb = R.nb
    check = float(np.nanmax(np.abs(pair_diff(R.P, focal, refs) - rr['traces']['P']['diff_mean'][(np.round(rr['tau'] / DT).astype(int) >= TAU[0]) & (np.round(rr['tau'] / DT).astype(int) <= TAU[-1])])))
    if check > 1e-4: raise ValueError('rebuilt axon trace differs from the matched run (max %.2g)' % check)
    Z = np.load(os.path.join(BODY, name + '.npz')); reg = Z['region'].astype(float); rnames = [str(s) for s in Z['names']]; svd = Z['svd'].astype(float)
    tc = np.asarray(X['tcam'], float)
    if len(tc) != len(reg) or len(svd) != nb: raise ValueError('body motion does not fit the recording (%d/%d samples, %d/%d bins)' % (len(reg), len(tc), len(svd), nb))
    if abs(int(Z['check_lag'])) > 2 or float(Z['check_r']) < 0.3: raise ValueError('body video alignment check failed (lag %d, r %.2f)' % (int(Z['check_lag']), float(Z['check_r'])))
    hpf = lambda v: v - xc.nsmooth(v, 30.0 / DT)
    zs_ = lambda v: (v - np.nanmean(v)) / np.nanstd(v)
    cam_bin = np.floor((tc - R.e0) / DT).astype(int); keep = (cam_bin >= 0) & (cam_bin < nb) & np.isfinite(reg).all(1)
    reg5 = np.full((nb, len(rnames)), np.nan)
    count = np.bincount(cam_bin[keep], minlength=nb)
    for c in range(len(rnames)):
        s = np.bincount(cam_bin[keep], weights=reg[keep, c], minlength=nb); reg5[count > 0, c] = s[count > 0] / count[count > 0]
    reg5z = [hpf(zs_(reg5[:, c])) for c in range(len(rnames))]
    base_names = [b for b in ('face', 'whisk', 'loco', 'pupil', 'shift') if b in R.beh]
    X0 = lagged([R.beh[b] for b in base_names])
    X1 = np.concatenate([X0, lagged(reg5z + [hpf(zs_(svd[:, k])) for k in range(svd.shape[1])])], 1).astype(np.float64)
    y = R.P
    p0, p1 = heldout(X0, y), heldout(X1, y)
    res = {'axon': y / sd, 'left_beh': (y - p0) / sd, 'left_body': (y - p1) / sd}
    out = dict(name=name, base=base_names, r2_beh=r2(y, p0), r2_body=r2(y, p1), tau=TAU * DT)
    out['pairs'] = {k: pair_diff(v, focal, refs) for k, v in res.items()}
    whole = reg5z[rnames.index('all')]
    out['pairs']['body'] = pair_diff(whole, focal, refs)

    # saccade onsets (all of them) and stimulus guard
    bad = np.asarray(X['PupilBad'], float) > 0; ae = np.asarray(X['PupilAzElRaw'], float)
    ts, thr = et.detect_saccades(tc, ae[0], ae[1], bad)
    allon = np.asarray(R.allon, int)

    def clear(b):                                     # no stimulus onset from 12 s before to 3 s after bin b
        return np.array([not np.any((allon > x - 12 / DT) & (allon < x + 3 / DT)) for x in np.atleast_1d(b)], bool)

    sbin = np.floor((ts - R.e0) / DT).astype(int); ok = (sbin >= 0) & (sbin < nb); sbin, ts_ = sbin[ok], ts[ok]
    free = clear(sbin); sbin, ts_ = sbin[free], ts_[free]

    # A: body motion around the onsets at 50 Hz (z of the whole recording, baseline -3..-2 s)
    ci = np.clip(np.searchsorted(tc, ts_), 0, len(tc) - 1); ci = ci[(ci + WIN50[0] >= 0) & (ci + WIN50[-1] < len(tc))]
    A = {}
    for c, rn in enumerate(rnames):
        v = zs_(reg[:, c]); W = v[ci[:, None] + WIN50[None, :]]; m = np.nanmean(W, 0); A[rn] = m - np.nanmean(m[:50])
    out['A'] = A; out['n_sacc_A'] = len(ci)

    # C: saccades of the matched pairs split by how much the whole frame moves around them
    raw_whole = zs_(reg5[:, rnames.index('all')])
    peak = np.nanmax(traces(raw_whole, focal, np.arange(int(round(-0.4 / DT)), int(round(0.8 / DT)) + 1)), 1)
    q1, q2 = np.nanpercentile(peak, [100 / 3, 200 / 3])
    C = {}
    for lab, m in (('still', peak <= q1), ('middle', (peak > q1) & (peak <= q2)), ('moving', peak > q2)):
        f, r_ = focal[m], [refs[i] for i in np.flatnonzero(m)]
        C[lab] = {k: pair_diff(v, f, r_) for k, v in res.items()}
        C[lab]['body_eta'] = eta(raw_whole, f); C[lab]['n'] = int(m.sum())
    out['C'] = C

    # D: bursts of whole-frame movement with no saccade within 2 s (and no stimulus): onset = crossing of the 75th percentile after >= 1 s below the median
    hi, med = np.nanpercentile(raw_whole, 75), np.nanmedian(raw_whole); q = int(round(1.0 / DT))
    on = [i for i in range(q, nb - 1) if raw_whole[i] > hi and np.all(raw_whole[i - q:i] < med + 0.5 * (hi - med)) and np.median(raw_whole[i - q:i]) < med]
    on = np.array(on, int)
    if len(on): on = on[np.r_[True, np.diff(on) > q]]
    on = on[clear(on)] if len(on) else on
    nosac = np.array([np.min(np.abs(sbin - o)) > 2 / DT for o in on], bool) if len(on) and len(sbin) else np.zeros(len(on), bool)
    burst = on[nosac]
    D = {'n_burst': int(len(burst)), 'n_sacc': int(len(sbin))}
    for lab, ev in (('burst', burst), ('saccade', sbin)):
        if len(ev) >= 10: D[lab] = dict({k: eta(v, ev) for k, v in res.items()}, body=eta(raw_whole, ev))
    out['D'] = D
    pickle.dump(out, open(os.path.join(BODY, name + '_sacc.pkl'), 'wb'))
    print('%s  R2 held-out: behaviour %.2f, + body %.2f | saccades %d (still third %d) | movement bursts without saccade %d' % (name[6:], out['r2_beh'], out['r2_body'], len(focal), C['still']['n'], len(burst)), flush=True)
    return out


def win(tau, y, a, b):
    m = (tau >= a - 1e-6) & (tau <= b + 1e-6); return float(np.nanmean(y[m]))


MEASURES = [('level before (-1.6..-0.2 s)', lambda t, y: win(t, y, -1.6, -0.2)), ('level after (+0.2..+1.6 s)', lambda t, y: win(t, y, 0.2, 1.6)),
            ('rise across onset', lambda t, y: win(t, y, 0.2, 0.6) - win(t, y, -0.6, -0.2)),
            ('onset-specific part', lambda t, y: (win(t, y, 0.2, 0.6) - win(t, y, -0.6, -0.2)) - (win(t, y, -0.6, -0.2) - win(t, y, -1.4, -1.0)))]


def line(label, vals, names):
    h = hboot(vals, names)
    print('   %-44s %+.3f [%+.3f, %+.3f]   positive %2d of %2d   %s' % (label, h['est'], h['lo'], h['hi'], h['k_pos'], h['n_sessions'], '  '.join('%s %+.3f' % (a, m[0]) for a, m in sorted(h['per_animal'].items()))))
    return h


def report(res):
    names = [o['name'] for o in res]; tau = res[0]['tau']
    print('\n%d recordings' % len(res))
    print('held-out R2 of the axon mean: behaviour median %.2f | + body median %.2f | gain median %+.3f, higher with body in %d' % (
        np.median([o['r2_beh'] for o in res]), np.median([o['r2_body'] for o in res]), np.median([o['r2_body'] - o['r2_beh'] for o in res]), sum(o['r2_body'] > o['r2_beh'] for o in res)))
    t50 = WIN50 / 50.0
    print('\nA. body motion at saccade onset (z, relative to -3..-2 s)')
    for rn in REGION_LABEL:
        line('%s: 0..+0.4 s' % REGION_LABEL[rn], [win(t50, o['A'][rn], 0.0, 0.4) for o in res], names)
        line('%s: -0.4..-0.1 s' % REGION_LABEL[rn], [win(t50, o['A'][rn], -0.4, -0.1) for o in res], names)
    print('\nB. saccade minus matched control (SD of axon mean)')
    for lab, fn in MEASURES:
        print(' ' + lab)
        for key, kl in (('axon', 'measured'), ('left_beh', 'left after behaviour (held-out)'), ('left_body', 'left after behaviour + body (held-out)')):
            line(kl, [fn(tau, o['pairs'][key]) for o in res], names)
        line('difference: body removes', [fn(tau, o['pairs']['left_beh']) - fn(tau, o['pairs']['left_body']) for o in res], names)
    print('\nC. rise across onset by how much the body moves around the saccade')
    fn = MEASURES[2][1]
    for s in ('still', 'middle', 'moving'):
        print(' %s third (median %d saccades per recording); whole-frame motion -0.2..+0.6 s: %+.2f z' % (s, np.median([o['C'][s]['n'] for o in res]), hboot([win(tau, o['C'][s]['body_eta'], -0.2, 0.6) for o in res], names)['est']))
        for key, kl in (('axon', 'measured'), ('left_body', 'left after behaviour + body')):
            line(kl, [fn(tau, o['C'][s][key]) for o in res], names)
    print('\nD. calibration: event-triggered averages without matched controls')
    for ev, el in (('burst', 'movement bursts without a saccade'), ('saccade', 'all saccades')):
        sub = [o for o in res if ev in o['D']]; nm = [o['name'] for o in sub]
        print(' %s (%d recordings, median %d events); whole-frame motion rise %+.2f z' % (el, len(sub), np.median([o['D']['n_burst' if ev == 'burst' else 'n_sacc'] for o in sub]), hboot([fn(tau, o['D'][ev]['body']) for o in sub], nm)['est']))
        for key, kl in (('axon', 'measured'), ('left_beh', 'left after behaviour'), ('left_body', 'left after behaviour + body')):
            line(kl + ': rise across onset', [fn(tau, o['D'][ev][key]) for o in sub], nm)


def pooled(res, get, n_boot=1500):
    names = [o['name'] for o in res]; X = np.array([get(o) for o in res])
    H = [hboot(X[:, i], names, n_boot=n_boot) for i in range(X.shape[1])]
    return np.array([h['est'] for h in H]), np.array([h['lo'] for h in H]), np.array([h['hi'] for h in H])


def figure(res):
    from matplotlib.gridspec import GridSpec
    tau = res[0]['tau']; t50 = WIN50 / 50.0
    fig = plt.figure(figsize=(W2, 140 * MM)); gs = GridSpec(3, 21, figure=fig, left=0.07, right=0.985, top=0.9, bottom=0.075, hspace=0.75, wspace=2.5)

    def band(ax, x, e, lo, hi, color, label=None, lw=1.2):
        ax.fill_between(x, lo, hi, color=color, alpha=0.15, lw=0); ax.plot(x, e, color=color, lw=lw, label=label)

    def frame(ax):
        ax.axvline(0, color=INK, lw=0.5, ls='--'); ax.axhline(0, color=MUTED, lw=0.4)

    first = None
    for j, rn in enumerate(REGION_LABEL):
        ax = fig.add_subplot(gs[0, 3 * j:3 * j + 3], sharey=first); first = first or ax
        band(ax, t50, *pooled(res, lambda o: o['A'][rn], n_boot=600), INK, lw=0.9); frame(ax); ax.set_title(REGION_LABEL[rn], fontsize=5.8, loc='left'); ax.set_xticks([-2, 0, 2])
        if j == 0: ax.set_ylabel('video motion (z)'); plabel(ax, 'a')
        else: plt.setp(ax.get_yticklabels(), visible=False)
    ax = fig.add_subplot(gs[1, 0:10]); plabel(ax, 'b')
    for key, col, lab in (('axon', C_SIG, 'measured'), ('left_beh', MUTED, 'behaviour + brain shift removed'), ('left_body', INK, 'body movement removed as well')):
        band(ax, tau, *pooled(res, lambda o: o['pairs'][key]), col, lab)
    frame(ax); ax.set_title('Axons, saccade minus matched control', fontsize=6.5, loc='left'); ax.set_ylabel('SD of axon mean'); ax.legend(frameon=False, fontsize=4.8, loc='upper left')
    ax2 = fig.add_subplot(gs[1, 11:21], sharey=ax); plabel(ax2, 'c')
    for s, col, ls in (('still', C_SIG, '-'), ('moving', MUTED, '-')):
        band(ax2, tau, *pooled(res, lambda o: o['C'][s]['left_body']), col, '%s third of saccades' % s)
    frame(ax2); ax2.set_title('Body-removed trace, saccades split by body movement', fontsize=6.5, loc='left'); ax2.legend(frameon=False, fontsize=4.8, loc='upper left')
    sub = [o for o in res if 'burst' in o['D']]
    ax3 = fig.add_subplot(gs[2, 0:10]); plabel(ax3, 'd')
    for key, col, lab in (('axon', C_SIG, 'measured'), ('left_beh', MUTED, 'behaviour + brain shift removed'), ('left_body', INK, 'body movement removed as well')):
        band(ax3, tau, *pooled(sub, lambda o: o['D']['burst'][key]), col, lab)
    frame(ax3); ax3.set_title('Calibration: movement bursts WITHOUT a saccade', fontsize=6.5, loc='left'); ax3.set_ylabel('SD of axon mean'); ax3.set_xlabel('time from burst onset (s)'); ax3.legend(frameon=False, fontsize=4.8, loc='upper left')
    ax4 = fig.add_subplot(gs[2, 11:21]); plabel(ax4, 'e')
    for ev, col, lab in (('burst', MUTED, 'movement bursts without a saccade'), ('saccade', INK, 'saccades')):
        band(ax4, tau, *pooled([o for o in res if ev in o['D']], lambda o: o['D'][ev]['body']), col, lab)
    frame(ax4); ax4.set_title('Whole-frame motion at those events', fontsize=6.5, loc='left'); ax4.set_ylabel('video motion (z)'); ax4.set_xlabel('time from onset (s)'); ax4.legend(frameon=False, fontsize=4.8, loc='upper left')
    fig.text(0.07, 0.965, 'Is the axon rise at saccade onset a body-movement signal?', fontsize=7, weight='bold', color=INK)
    fig.text(0.07, 0.012, '%d clean unflagged recordings, 3 mice; mean of the per-animal means, 95%% hierarchical bootstrap.  Video motion = frame-to-frame change of the body camera, eye masked.  a: 50 Hz, relative to -3..-2 s.' % len(res), fontsize=5.0, color=MUTED)
    savefig(fig, 'C3_saccade_body_movement')


def main():
    names = names_pooled(); res = []
    for n in names:
        f = os.path.join(BODY, n + '_sacc.pkl')
        try:
            res.append(pickle.load(open(f, 'rb')) if '--figure-only' in sys.argv else run(n))
        except Exception as e:
            print('FAILED', n, e); traceback.print_exc()
    report(res); figure(res)


if __name__ == '__main__':
    main()
