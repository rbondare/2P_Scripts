"""Run the pupil model test (rules: pupil_models.py).

usage:  python run_pupil_models.py --synthetic              checks on made-up axons with a known rule
        python run_pupil_models.py --check                  checks against earlier results on the real data
        python run_pupil_models.py <session> [<session>...] analyse these recordings (add --no-sim to skip step 4, --force to reload the data)
        python run_pupil_models.py --all                    every usable recording
        python run_pupil_models.py --valid                  the recordings marked pool = yes in the recordings database (notes.csv)
        python run_pupil_models.py --figures <session>...   redraw figures and tables from the saved results (also: --figures --valid)
Outputs axon analysis/plots/pupil_dilation/model_test/ (--valid: model_test_valid/): <recording>.png, summary.png, results.csv, README.md, cache/
"""
import os, sys, csv, pickle, time, traceback
os.environ.setdefault('OMP_NUM_THREADS', '2'); os.environ.setdefault('MKL_NUM_THREADS', '2')
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import binom

import pupil_models as pm
from pupil_models import pe, xc, rc, DT, AX

DB_NOTES = r'Z:\Group Members\Rima\Recordings_DB\notes.csv'


def set_out(folder):
    """output folder under plots/pupil_dilation (also called inside every worker process)"""
    global OUT, CDIR
    OUT = os.path.join(AX, 'plots', 'pupil_dilation', folder); CDIR = os.path.join(OUT, 'cache')


set_out('model_test')
MICE = ('RB22', 'RB23', 'RB24'); MCOL = dict(RB22='#2a78d6', RB23='#eb6834', RB24='#1baf7a')       # categorical slots 1-3
ORD = ('#86b6ef', '#2a78d6', '#104281')                                                            # ordered classes: one hue, light -> dark
INK, MUTED = '#0b0b0b', '#8a8984'
PILOT = ('AnimalRB22_261023_1314', 'AnimalRB23_261028_1714', 'AnimalRB24_261030_1744')
STEP1 = ('size', 'rate of change', 'dilation only', 'size + dilation', 'full')
SIM_TARGETS = (('start size', 2), ('duration', 1), ('duration', 2))
N_BOOT = 500
plt.rcParams.update({'font.family': 'Arial', 'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.titlesize': 8.5,
                     'axes.titleweight': 'bold', 'axes.titlelocation': 'left'})


def short(n): return n.replace('Animal', '')


def usable_names():
    import rec_data
    return rec_data.usable_sessions()


def valid_names():
    """recordings the experimenter marked pool = yes in the recordings database (hand-edited, so read at every run)"""
    with open(DB_NOTES, encoding='utf-8-sig') as fh:
        return sorted(r['session'] for r in csv.DictReader(fh) if r['pool'].strip().lower() == 'yes')


# ------------------------------------------------------------------ pupil traces of the other recordings (chance level)
def donors():
    os.makedirs(pm.CACHE, exist_ok=True); f = os.path.join(pm.CACHE, 'donors.pkl')
    if os.path.exists(f): return pickle.load(open(f, 'rb'))
    out = {}
    for n in usable_names():
        X = xc.load_xs(n); tr = pe.trace(X); edges, _ = xc.make_grid(np.asarray(X['tca'], float))
        out[n] = xc.bin_rows(tr['t'], tr['s'], edges)[0].astype(float)
        print('  pupil', short(n), flush=True)
    pickle.dump(out, open(f, 'wb'))
    return out


# ------------------------------------------------------------------ one recording
def side_run(D, rng, **kw):
    """step 1 and both splits under another setting (sensitivity or control)"""
    P = pm.Problem(D, **kw)
    return dict(step1={k: v['r2'] for k, v in P.step1().items()}, splits={s: P.split_gain(s, 5.0, N_BOOT, rng) for s in pm.SPLITS}, minutes=P.minutes)


def wide_window_step1(D, first_s=-5.0):
    """step 1 again with the pupil allowed from `first_s` before the axons (primary window: 1 s), to see that no signal is cut off by the window
    (the best lag of the rate of change usually sits at the -1 s edge)"""
    lags, nl = pm.LAGS, pm.NL
    try:
        pm.LAGS = np.arange(int(round(first_s / DT)), lags[-1] + 1); pm.NL = len(pm.LAGS)
        return pm.Problem(D).step1()
    finally:
        pm.LAGS, pm.NL = lags, nl


def analyse(name, sim=True, force=False):
    t0 = time.time(); D = pm.load(name, force=force); rng = np.random.default_rng(pm.seed(name))
    don = [(k, v) for k, v in donors().items() if k != name]
    P = pm.Problem(D)
    R = dict(name=name, minutes=P.minutes, total_minutes=len(D['t']) * DT / 60, n_sig=D['n_sig'])
    if P.minutes < 2.0 or len(P.folds.outer) < pm.N_OUT:                 # too little spontaneous time to fit anything
        R.update(included=False, why_not='under %d clean min' % pm.MIN_CLEAN_MIN, seconds=time.time() - t0)
        os.makedirs(CDIR, exist_ok=True); pickle.dump(R, open(os.path.join(CDIR, name + '.pkl'), 'wb'))
        return R
    R['n_dil'] = int(sum(pm.n_events_used(D, 5.0, pm.classes(D, 5.0, 'duration'), P.idx)))
    R['step1'] = P.step1()
    R['wide'] = wide_window_step1(D)
    R['face_r2'] =pm.reference_r2(P, D['face']) if D['face'] is not None else np.nan
    R['ceiling'] = pm.ceiling(D['roi'], P.idx, pm.HP_S, rng, P.mask)
    R['other'] = pm.other_recording_r2(P, don, rng)
    R['other95'] = float(np.percentile(R['other'], 95))
    full = R['step1']['full']['r2']
    why = []
    if P.minutes < pm.MIN_CLEAN_MIN: why.append('under %d clean min' % pm.MIN_CLEAN_MIN)
    if R['n_dil'] < pm.MIN_DIL: why.append('under %d dilations' % pm.MIN_DIL)
    if full < pm.MIN_R2: why.append('R2 under %.2f' % pm.MIN_R2)
    if full <= R['other95']: why.append('not above other recordings')
    R['included'] = not why; R['why_not'] = ', '.join(why)
    R['splits'] = {s: P.split_gain(s, 5.0, N_BOOT, rng) for s in pm.SPLITS}
    R['step3'] = pm.step3(D, don, rng)
    # held-out prediction for the example trace
    pred = np.full(len(P.y), np.nan); P.pooled()[0].ridge_cv(P.y, pred=pred)
    R['example'] = dict(t=D['t'] - D['t'][0], y=np.where(np.isin(np.arange(len(D['t'])), P.idx), P.y_full, np.nan), pupil=P.F['size'],
                        pred=np.full(len(D['t']), np.nan))
    R['example']['pred'][P.idx] = pred
    # duration split at other minimum rises
    R['delta'] = {d: P.split_gain('duration', d, N_BOOT, rng) for d in pm.DELTAS if d != 5.0}
    R['sens'] = {'no high-pass': side_run(D, rng, period_s=None), '30 s high-pass': side_run(D, rng, period_s=30.0)}
    R['ctrl'] = {}
    if D['rej'] is not None: R['ctrl']['rejected ROIs as signal'] = side_run(D, rng, y=D['rej'])
    if D['shift'] is not None: R['ctrl']['brain shift added'] = side_run(D, rng, extra=D['shift'])
    # pictures: observed axons and the held-out prediction of the one-rule model around the dilation starts
    pred_rule = np.full(len(P.y), np.nan); P.rule(5.0)[0].ridge_cv(P.y, pred=pred_rule)
    obs = np.full(len(D['t']), np.nan); obs[P.idx] = P.y
    prd = np.full(len(D['t']), np.nan); prd[P.idx] = pred_rule
    ev = D['events'][5.0]; sp, rel, A = pm.aligned(D, obs); B = pm.aligned(D, prd)[2]; R['align'] = {}
    for split in pm.SPLITS:
        lab = pm.classes(D, 5.0, split)[sp]; curves = []
        for c in range(3):
            m = lab == c
            if m.sum() < 5: curves.append(None); continue
            n = np.isfinite(A[m]).sum(0); ok = n >= 5
            mean = np.where(ok, np.nansum(A[m], 0) / np.maximum(n, 1), np.nan)
            sem = np.where(ok, np.sqrt(np.nansum((A[m] - mean) ** 2, 0) / np.maximum(n - 1, 1) / np.maximum(n, 1)), np.nan)
            pmean = np.where(ok, np.nansum(B[m], 0) / np.maximum(n, 1), np.nan)
            curves.append(dict(n=int(m.sum()), rise=float(ev['rise'][sp][m].mean()), mean=mean, sem=sem, pred=pmean))
        R['align'][split] = curves
    R['rel'] = rel
    R['grid'] = pm.size_grid(D, obs, prd)
    R['rho_pre_rise'] = float(np.corrcoef(ev['pre'][sp], ev['rise'][sp])[0, 1]) if len(sp) > 10 else np.nan
    R['sim'] = [pm.step4(P, s, c, rng=rng) for s, c in SIM_TARGETS] if sim else []
    R['seconds'] = time.time() - t0
    os.makedirs(CDIR, exist_ok=True); pickle.dump(R, open(os.path.join(CDIR, name + '.pkl'), 'wb'))
    return R


# ------------------------------------------------------------------ figure of one recording
def fig_recording(R):
    if 'step1' not in R: return
    nm = short(R['name'])
    fig = plt.figure(figsize=(15, 13.5)); gs = fig.add_gridspec(4, 6, height_ratios=[1, 1, 1, 0.75], hspace=0.62, wspace=0.75, left=0.06, right=0.98, top=0.915, bottom=0.05)
    # A step 1
    ax = fig.add_subplot(gs[0, :2]); v = [R['step1'][k]['r2'] for k in STEP1]
    ax.bar(range(len(STEP1)), v, width=0.66, color=['#2a78d6'] * 4 + ['#104281'])
    for i, x in enumerate(v): ax.text(i, max(x, 0) + 0.006, '%.2f' % x, ha='center', fontsize=7.5, color=INK)
    ax.axhline(R['other95'], color=MUTED, lw=1, ls='--', label='chance (other recordings, 95 %)')
    if np.isfinite(R['face_r2']): ax.axhline(R['face_r2'], color='#eb6834', lw=1.2, ls=':', label='face motion, for reference: %.2f' % R['face_r2'])
    ax.legend(frameon=False, fontsize=6.5, loc='upper left')
    ax.set_xticks(range(len(STEP1))); ax.set_xticklabels(['size', 'rate of\nchange', 'dilation\nonly', 'size +\ndilation', 'full\npooled'])
    ax.set_ylabel('held-out R$^2$'); ax.set_ylim(min(0, min(v)) - 0.02, max(v + [R['face_r2'] if np.isfinite(R['face_r2']) else 0, R['other95']]) * 1.4 + 0.02)
    lags = ', '.join('%s %+.1f/%g' % (k.replace(' of change', '').replace(' only', ''), R['step1'][k]['lag_s'][0], R['step1'][k]['smooth_s'][0]) for k in STEP1[:3])
    ax.set_title('Step 1: which pupil signal?\nnoise ceiling %.2f | lag/smoothing (s): %s' % (R['ceiling'], lags), fontsize=8)
    # B step 2
    for j, split in enumerate(pm.SPLITS):
        s = R['splits'][split]; ax = fig.add_subplot(gs[0, 2 + j * 2: 4 + j * 2]); base = s['r2_rule']
        if base > 0:
            ax.hist(100 * s['null'] / base, bins=30, color='#c3c2b7', label='if one rule were true')
            ax.axvline(100 * s['rel'], color='#104281', lw=2.2, label='observed'); ax.axvline(10, color='#e34948', lw=1, ls='--', label='10 % line')
        ax.set_xlabel('gain over the one-rule model (%% of its R$^2$ %.2f)' % base); ax.set_ylabel('simulations')
        ax.set_title('Step 2: split by %s\ngain %+.1f %%, p %.3f | dilations %s' % (split, 100 * s['rel'], s['p'], ' / '.join(map(str, s['n_events']))), fontsize=8)
        if j == 0: ax.legend(frameon=False, fontsize=6.5)
    # D, E observed vs one-rule prediction around the dilation starts
    rel = R['rel']
    for j, split in enumerate(pm.SPLITS):
        ax = fig.add_subplot(gs[1, j * 2: j * 2 + 2])
        for c, cur in enumerate(R['align'][split]):
            if cur is None: continue
            ax.fill_between(rel, cur['mean'] - cur['sem'], cur['mean'] + cur['sem'], color=ORD[c], alpha=0.2, lw=0)
            ax.plot(rel, cur['mean'], color=ORD[c], lw=1.8, label='%s (n %d)' % (pm.SPLITS[split][c], cur['n']))
            ax.plot(rel, cur['pred'], color=ORD[c], lw=1.4, ls='--')
        ax.axvline(0, color=INK, lw=0.7, ls=':'); ax.axhline(0, color=MUTED, lw=0.6); ax.set_xlim(-3, 15 if split == 'duration' else 8)
        ax.set_xlabel('time from dilation start (s)'); ax.set_ylabel('axons, dF/F (high-passed)'); ax.legend(frameon=False, fontsize=6.5)
        ax.set_title('Around dilation starts, by %s: axons (solid) vs the\none-rule prediction (dashed); apart = types differ (descriptive)' % split, fontsize=8)
    # F grid
    ax = fig.add_subplot(gs[1, 4:]); vo, vp, num = R['grid']; diff = vo - vp
    lim = max(np.nanmax(np.abs(diff)), 0.02) if np.isfinite(diff).any() else 0.02
    im = ax.imshow(diff, cmap='RdBu_r', vmin=-lim, vmax=lim)
    for i in range(3):
        for j in range(3):
            if num[i, j]: ax.text(j, i, ('seen %+.2f\nrule %+.2f\n' % (vo[i, j], vp[i, j]) if np.isfinite(vo[i, j]) else '') + 'n %d' % num[i, j], ha='center', va='center', fontsize=6.5,
                                  color=INK if not np.isfinite(diff[i, j]) or abs(diff[i, j]) < 0.6 * lim else 'white')
    ax.set_xticks(range(3)); ax.set_xticklabels(['small', 'middle', 'big']); ax.set_yticks(range(3)); ax.set_yticklabels(['small', 'middle', 'big'])
    ax.set_xlabel('pupil size at the peak'); ax.set_ylabel('pupil size at the start'); fig.colorbar(im, ax=ax, fraction=0.046, label='seen minus one-rule prediction (dF/F)')
    ax.set_title('"From size to size": axons -1..+1.5 s\ncolour = what one rule does not explain', fontsize=8)
    # C step 3
    ax = fig.add_subplot(gs[2, :2]); S3 = R['step3']
    ax.bar(range(len(S3)), [s['coh'] for s in S3], width=0.62, color='#2a78d6')
    for i, s in enumerate(S3):
        ax.plot([i - 0.38, i + 0.38], [s['null95']] * 2, color=INK, lw=1.4)
        ax.text(i, max(s['coh'], s['null95']) + 0.02, '%+.0f°' % s['phase_deg'], ha='center', fontsize=7)
    ax.set_xticks(range(len(S3))); ax.set_xticklabels(['%g-%g Hz\n(%.0f-%.0f s)' % (a, b, 1 / b, 1 / a) for a, b in pm.BANDS], fontsize=7)
    ax.set_ylim(0, 1.05); ax.set_ylabel('coherence axons-pupil')
    ax.set_title('Step 3: timescales (black line = chance 95 %)\nlabels: phase by which axons LEAD the pupil (middle sub-band)', fontsize=8)
    # G step 4
    ax = fig.add_subplot(gs[2, 2:4])
    if R['sim']:
        for k, s in enumerate(R['sim']):
            m = sorted(s['res']); x = [100 * s['res'][q]['rel'] for q in m]; y = [s['res'][q]['found'] for q in m]
            col = ['#2a78d6', '#eb6834', '#1baf7a'][k]
            ax.plot(x, y, '-o', color=col, ms=5, lw=1.6, label='%s: %s stronger' % (s['split'], s['target']))
            for q, xx, yy in zip(m, x, y):
                if q in (m[0], m[-1]): ax.annotate('x%g' % q, (xx, yy), textcoords='offset points', xytext=(4, -9 + 7 * k), fontsize=6, color=col)
        ax.axhline(0.8, color=MUTED, lw=0.8, ls='--'); ax.axhline(0.05, color=MUTED, lw=0.8, ls=':'); ax.axvline(10, color='#e34948', lw=1, ls='--')
        ax.legend(frameon=False, fontsize=6.5, loc='center right'); ax.set_ylim(-0.03, 1.05)
    ax.set_xlabel('gain produced by the injected difference (%)'); ax.set_ylabel('share of simulations found')
    ax.set_title('Step 4: could a difference be seen?\nx1 = one rule (false alarms, should be ~0.05)', fontsize=8)
    # H table
    ax = fig.add_subplot(gs[2, 4:]); ax.axis('off')
    rows = [('setting', 'full R$^2$', 'start gain', 'duration gain')]
    def f(sp): return '%+.1f %% (p %.2f)' % (100 * sp['rel'], sp['p']) if np.isfinite(sp['rel']) else 'R2 <= 0'
    rows.append(('primary', '%.2f' % R['step1']['full']['r2'], f(R['splits']['start size']), f(R['splits']['duration'])))
    for k, v in list(R['sens'].items()) + list(R['ctrl'].items()):
        rows.append((k, '%.2f' % v['step1']['full'], f(v['splits']['start size']), f(v['splits']['duration'])))
    for d, v in R['delta'].items(): rows.append(('min rise %g %%' % d, '%.2f' % v['r2_rule'], '-', f(v)))
    for i, r in enumerate(rows):
        for x, txt in zip((0.0, 0.42, 0.56, 0.80), r): ax.text(x, 1 - i * 0.105, txt, fontsize=7, va='top', transform=ax.transAxes, fontweight='bold' if i < 2 else 'normal')
    ax.set_title('Same test under other settings and controls', fontsize=8)
    # I example
    E = R['example']; fin = np.where(np.isfinite(E['pred']))[0]
    span = int(240 / DT); counts = np.convolve(np.isfinite(E['pred']).astype(float), np.ones(span), 'valid'); a = int(np.argmax(counts)); sl = slice(a, a + span)
    sub = gs[3, :].subgridspec(2, 1, hspace=0.12)
    ax = fig.add_subplot(sub[0]); ax.plot(E['t'][sl], E['pupil'][sl], color=INK, lw=1); ax.set_ylabel('pupil\n(high-passed, %)', fontsize=7); ax.tick_params(labelbottom=False)
    ax.set_title('Example 4 min: pupil, axons and the held-out prediction of the full pooled model (gaps = not spontaneous)', fontsize=8)
    ax2 = fig.add_subplot(sub[1], sharex=ax); ax2.plot(E['t'][sl], E['y'][sl], color=INK, lw=1, label='axons'); ax2.plot(E['t'][sl], E['pred'][sl], color='#eb6834', lw=1.4, label='predicted from the pupil')
    ax2.set_ylabel('dF/F', fontsize=7); ax2.set_xlabel('time in the recording (s)'); ax2.legend(frameon=False, fontsize=6.5, ncol=2, loc='upper right')
    fig.suptitle('%s | %.0f of %.0f min spontaneous and usable | %d dilations | %d signal-like ROIs | %s' % (
        nm, R['minutes'], R['total_minutes'], R['n_dil'], R['n_sig'], 'counts for the split question' if R['included'] else 'does NOT count: ' + R['why_not']), fontsize=10.5, y=0.975)
    os.makedirs(OUT, exist_ok=True); fig.savefig(os.path.join(OUT, nm + '.png'), dpi=130); plt.close(fig)


# ------------------------------------------------------------------ tables and verdict
def found_at_10(R, split):
    """share of simulations found for a class difference worth a 10 % gain (every simulated target of the split), interpolated between the multipliers;
    if even the largest injection gives less than 10 % gain, the share found there (a lower bound)"""
    out = []
    for s in R.get('sim', []):
        if s['split'] != split: continue
        x = np.array([100 * s['res'][q]['rel'] for q in sorted(s['res'])]); y = np.array([s['res'][q]['found'] for q in sorted(s['res'])])
        o = np.argsort(x)
        out.append(float(np.interp(10, x[o], y[o])) if x.max() >= 10 else float(y[o][-1]))
    return out


def write_tables(Rs):
    cols = ['recording', 'mouse', 'included', 'why_not', 'clean_min', 'dilations', 'ceiling'] + ['r2_' + k for k in STEP1] + ['r2_face', 'r2_other95']
    cols += ['%s_%s' % (s.replace(' ', '_'), k) for s in pm.SPLITS for k in ('gain_pct', 'p', 'n0', 'n1', 'n2')]
    cols += ['coh_%g_%g' % b for b in pm.BANDS] + ['phase_%g_%g' % b for b in pm.BANDS]
    with open(os.path.join(OUT, 'results.csv'), 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=cols); w.writeheader()
        for R in Rs:
            if 'step1' not in R:
                w.writerow(dict(recording=short(R['name']), mouse=pm.mouse(R['name']), included=0, why_not=R['why_not'], clean_min=round(R['minutes'], 1))); continue
            row = dict(recording=short(R['name']), mouse=pm.mouse(R['name']), included=int(R['included']), why_not=R['why_not'], clean_min=round(R['minutes'], 1), dilations=R['n_dil'],
                       ceiling=round(R['ceiling'], 3), r2_face=round(R['face_r2'], 3), r2_other95=round(R['other95'], 3))
            for k in STEP1: row['r2_' + k] = round(R['step1'][k]['r2'], 3)
            for s in pm.SPLITS:
                sp = R['splits'][s]; q = s.replace(' ', '_')
                row[q + '_gain_pct'] = round(100 * sp['rel'], 2); row[q + '_p'] = round(sp['p'], 4)
                for c in range(3): row['%s_n%d' % (q, c)] = sp['n_events'][c]
            for b, s in zip(pm.BANDS, R['step3']): row['coh_%g_%g' % b] = round(s['coh'], 3); row['phase_%g_%g' % b] = round(s['phase_deg'], 1)
            w.writerow(row)


def verdicts(Rs):
    out = {}
    inc = [R for R in Rs if R['included']]
    for split in pm.SPLITS:
        rel = {m: [R['splits'][split]['rel'] for R in inc if pm.mouse(R['name']) == m] for m in MICE}
        med = {m: float(np.median(v)) if v else np.nan for m, v in rel.items()}
        k = sum(R['splits'][split]['p'] < 0.05 for R in inc); n = len(inc)
        pbin = float(binom.sf(k - 1, n, 0.05)) if n else np.nan
        det = [v for R in inc for v in found_at_10(R, split) if np.isfinite(v)]
        by_rec = {short(R['name']): float(np.mean(found_at_10(R, split))) for R in inc if found_at_10(R, split)}
        split_ok = n > 0 and all(np.isfinite(med[m]) and med[m] >= 0.10 for m in MICE) and pbin < 0.05
        power = float(np.median(det)) if det else np.nan
        out[split] = dict(n=n, med=med, k=k, pbin=pbin, power=power, by_rec=by_rec, verdict='split' if split_ok else 'pool' if np.isfinite(power) and power >= 0.8 else 'cannot tell')
    return out


READING = """## How to read the pages

- **R2** = share of the axon signal's variation predicted in data the model was not fitted to. 0 = nothing, 1 = everything.
- **Step 1** compares one pupil value each (its lag and smoothing chosen on training data) with the full model (all lags).
- **Step 2** gain = how much better the model with one dilation response per class predicts than the model with one response for all dilations.
  Negative gains are normal when there is no difference (the extra settings cost a little on unseen data). The grey histogram shows the gains to expect if one rule were true.
- **Step 3** coherence = how tightly axons and pupil move together at each timescale; phase = by how much of a cycle the axons lead
  (near 0 = follow size, near 90 or more = follow change; compare with the grey lines of the summary figure).
- **Step 4** = a known difference is added to simulated data: how often the step-2 test finds it (x2 = one class drives twice as much axon activity per unit of pupil rise).

## Changes from the agreed plan (the first six were made before any real split result was looked at)

- The comparison model also gets one response for all detected dilations, so the gain measures differences between classes only.
- Each class gets its own presence, rise-since-start and rate response (1 s steps), not just a rate filter: the axons turned out to follow pupil size.
- Single-value predictors choose smoothing as well as lag (the rate of change of single 0.2 s samples is noisy).
- The high-pass baseline is computed from spontaneous samples only.
- Chance level of step 2: simulations of the one-rule model instead of shifted class labels (shifted labels gave 10-16 % false alarms in synthetic data; the simulations give 3-7 %, mean 4 %).
- Step 3: coherence in narrow sub-bands (a full spectrum needs longer uninterrupted stretches than the spontaneous periods give).
- After the pilot: if even the largest injected difference gives under 10 % gain, its detection share counts as a lower bound for 10 % (before, it was left out).
- After the results of the curated recordings: added the check with the pupil from 5 s before the axons (the best lag of the rate of change sat at the 1 s edge of the window)."""


def signal_table(inc):
    """step 1 across the recordings that count, per mouse"""
    def med(sel, k): return np.median([R['step1'][k]['r2'] for R in sel])

    def beats(sel, a, b): return '%d of %d' % (sum(R['step1'][a]['r2'] > R['step1'][b]['r2'] for R in sel), len(sel))

    L = ['## Which pupil signal predicts the axons? (recordings that count, median R2 per mouse)', '',
         '| mouse | recordings | size | rate of change | dilation only | size+dil | full | size beats rate | size beats dilation only | size+dil beats size | axons ahead of pupil size (s) |',
         '|---|---|---|---|---|---|---|---|---|---|---|']
    for m, sel in [(m, [R for R in inc if pm.mouse(R['name']) == m]) for m in MICE] + [('all', inc)]:
        if not sel: L.append('| %s | 0 | - | - | - | - | - | - | - | - | - |' % m); continue
        L.append('| %s | %d | %s | %s | %s | %s | %.1f |' % (m, len(sel), ' | '.join('%.3f' % med(sel, k) for k in STEP1), beats(sel, 'size', 'rate of change'),
                                                          beats(sel, 'size', 'dilation only'), beats(sel, 'size + dilation', 'size'),
                                                          np.median([R['step1']['size']['lag_s'][0] for R in sel])))
    return L


def settings_table(inc):
    """the same tests under other settings and controls, across the recordings that count"""
    def r2(s1, k): return s1[k]['r2'] if isinstance(s1[k], dict) else s1[k]

    def signals(get):
        s1 = [x for x in map(get, inc) if x is not None]
        if not s1: return '- | -'
        return '%.2f / %.2f | %d of %d' % (np.median([r2(x, 'size') for x in s1]), np.median([r2(x, 'rate of change') for x in s1]),
                                           sum(r2(x, 'size') > r2(x, 'rate of change') for x in s1), len(s1))

    def split(get):
        sp = [x for x in map(get, inc) if x is not None and x['r2_rule'] >= pm.MIN_R2]            # a relative gain means nothing when almost nothing is predicted
        if not sp: return '- | -'
        return '%d of %d | %d of %d' % (sum(x['rel'] >= 0.10 for x in sp), len(sp), sum(x['p'] < 0.05 for x in sp), len(sp))

    def other(key): return lambda R: (R['sens'].get(key) or R['ctrl'].get(key))

    rows = [('**agreed settings**', lambda R: R['step1'], lambda R, s: R['splits'][s]),
            ('pupil from 5 s before the axons', lambda R: R.get('wide'), None)]
    for key in ('no high-pass', '30 s high-pass', 'brain shift added', 'rejected ROIs as signal'):
        f = other(key)
        rows.append((key, lambda R, f=f: f(R)['step1'] if f(R) else None, lambda R, s, f=f: f(R)['splits'][s] if f(R) else None))
    for d in (3.0, 10.0):
        rows.append(('dilations of at least %g %% rise' % d, None, lambda R, s, d=d: R['delta'][d] if s == 'duration' else None))
    L = ['## Same tests under other settings and controls (recordings that count)', '',
         '| setting | median R2 size / rate | size beats rate | start size: gain >= 10 % | start size: above chance | duration: gain >= 10 % | duration: above chance |',
         '|---|---|---|---|---|---|---|']
    for name, s1, sp in rows:
        L.append('| %s | %s | %s | %s |' % (name, signals(s1) if s1 else '- | -', split(lambda R: sp(R, 'start size')) if sp else '- | -',
                                           split(lambda R: sp(R, 'duration')) if sp else '- | -'))
    L += ['', 'Split columns count only recordings whose one-rule model reaches R2 %.2f under that setting.' % pm.MIN_R2]
    return L


def write_readme(Rs, complete, curated=False):
    V = verdicts(Rs); inc = [R for R in Rs if R['included']]
    scope = 'Recordings marked pool = yes in the database (notes.csv)' if curated else 'ALL usable recordings' if complete else '**PILOT, no verdict yet**'
    L = ['# Pupil model test: can dilations be pooled?', '',
         '%s: %d recordings analysed, %d count (>= %d clean min, >= %d dilations, full-model R2 >= %.2f and above other recordings).' % (
             scope, len(Rs), len(inc), pm.MIN_CLEAN_MIN, pm.MIN_DIL, pm.MIN_R2), '',
         'Rules and definitions: `pupil_dilation/pupil_models.py`.', '']
    none = [m for m in MICE if not any(pm.mouse(R['name']) == m for R in inc)]
    if none: L += ['**No recording of %s counts**: the verdicts below rest on the other mice only, and "split", which needs all three, could not have been reached.' % ', '.join(none), '']
    L += signal_table(inc) + ['', '## Every recording', '',
         '| recording | counts | clean min | dilations | R2 size | R2 rate | R2 dilation only | R2 size+dil | R2 full | start-size gain (p) | duration gain (p) |',
         '|---|---|---|---|---|---|---|---|---|---|---|']
    for R in Rs:
        if 'step1' not in R:
            L.append('| %s | no: %s | %.0f |  |  |  |  |  |  |  |  |' % (short(R['name']), R['why_not'], R['minutes'])); continue
        L.append('| %s | %s | %.0f | %d | %s | %+.1f %% (%.3f) | %+.1f %% (%.3f) |' % (
            short(R['name']), 'yes' if R['included'] else 'no: ' + R['why_not'], R['minutes'], R['n_dil'], ' | '.join('%.3f' % R['step1'][k]['r2'] for k in STEP1),
            100 * R['splits']['start size']['rel'], R['splits']['start size']['p'], 100 * R['splits']['duration']['rel'], R['splits']['duration']['p']))
    L += ['', '## Verdict per split' + ('' if complete else ' (shown for the code check only: needs all recordings)'), '',
          '| split | recordings | median gain RB22 / RB23 / RB24 | recordings with gain >= 10 % | recordings above chance (binomial p) | detection of a 10 % gain | verdict |',
          '|---|---|---|---|---|---|---|']
    for s, v in V.items():
        L.append('| %s | %d | %s | %d | %d (%.3f) | %s | %s |' % (s, v['n'], ' / '.join('%.1f %%' % (100 * v['med'][m]) if np.isfinite(v['med'][m]) else '-' for m in MICE),
                                                    sum(R['splits'][s]['rel'] >= 0.10 for R in inc), v['k'], v['pbin'],
                                                    '%.0f %%' % (100 * v['power']) if np.isfinite(v['power']) else 'not simulated', v['verdict'] if complete else '-'))
    L += ['', 'Detection of a 10 % gain per recording: ' + ' | '.join('%s: %s' % (s, ', '.join('%s %.0f %%' % (k, 100 * q) for k, q in v['by_rec'].items())) for s, v in V.items())]
    if inc and all('sens' in R for R in inc): L += [''] + settings_table(inc)
    L += ['', READING]
    open(os.path.join(OUT, 'README.md'), 'w', encoding='utf-8').write('\n'.join(L) + '\n')


def summary(Rs):
    Rs = sorted([R for R in Rs if 'step1' in R], key=lambda R: R['name']); x = np.arange(len(Rs)); names = [short(R['name']) for R in Rs]
    w = max(9.0, 0.42 * len(Rs) + 4)
    fig = plt.figure(figsize=(w, 12.5)); gs = fig.add_gridspec(4, 4, height_ratios=[1.2, 1, 1, 1.05], hspace=0.85, wspace=0.45, left=0.075, right=0.975, top=0.95, bottom=0.055)
    ax = fig.add_subplot(gs[0, :])
    marks = (('size', 'o'), ('rate of change', 's'), ('dilation only', '^'), ('size + dilation', 'D'), ('full', '*'))
    cols = ('#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#0b0b0b')
    for k, ((nm, mk), col) in enumerate(zip(marks, cols)):
        ax.scatter(x + (k - 2) * 0.13, [R['step1'][nm]['r2'] for R in Rs], marker=mk, s=34 if mk != '*' else 60, color=col, label=nm if nm != 'full' else 'full pooled', lw=0)
    for i, R in enumerate(Rs): ax.plot([i - 0.38, i + 0.38], [R['other95']] * 2, color=MUTED, lw=1.2)
    ax.axhline(0, color=MUTED, lw=0.6); ax.set_ylabel('held-out R$^2$'); ax.legend(frameon=False, ncol=5, fontsize=7, loc='lower left', bbox_to_anchor=(0, 1.0))
    ax.set_title('Which pupil signal predicts the axons? (grey bar = chance: pupil of other recordings, 95 %; faded name = does not count)', pad=22)
    for row, split in ((1, 'start size'), (2, 'duration')):
        ax = fig.add_subplot(gs[row, :])
        for i, R in enumerate(Rs):
            s = R['splits'][split]; col = MCOL[pm.mouse(R['name'])]
            if not np.isfinite(s['rel']): continue
            hi = 100 * s['null95'] / s['r2_rule']
            ax.plot([i - 0.3, i + 0.3], [hi, hi], color=MUTED, lw=1.4)
            ax.scatter(i, 100 * s['rel'], s=46, color=col if s['p'] < 0.05 else 'white', edgecolor=col, lw=1.4, alpha=1 if R['included'] else 0.35)
        ax.axhline(10, color='#e34948', lw=1, ls='--'); ax.axhline(0, color=MUTED, lw=0.6); ax.set_ylabel('gain (% of one-rule R$^2$)')
        ax.set_title('Does splitting by %s help? (red = 10 %% line; grey = 95 %% of gains if one rule were true; filled = above chance)' % split)
        vals = [100 * R['splits'][split]['rel'] for R in Rs if R['included']]
        ax.set_ylim(min(-8, min(vals, default=0) - 3), max(22, max(vals, default=0) * 1.25))
    for ax in fig.axes:
        ax.set_xlim(-0.6, len(Rs) - 0.4); ax.set_xticks(x); ax.set_xticklabels(names, rotation=90 if len(Rs) > 6 else 0, fontsize=7)
        for t, R in zip(ax.get_xticklabels(), Rs): t.set_color(INK if R['included'] else '#b0afa9')
    # coherence per band and aligned curves per mouse
    ax = fig.add_subplot(gs[3, :2])
    for m in MICE:
        sel = [R for R in Rs if pm.mouse(R['name']) == m and R['included']]
        if not sel: continue
        ax.plot(range(len(pm.BANDS)), np.median([[s['coh'] for s in R['step3']] for R in sel], 0), '-o', color=MCOL[m], lw=1.8, label='%s (%d)' % (m, len(sel)))
    ax.set_xticks(range(len(pm.BANDS))); ax.set_xticklabels(['%g-%g Hz' % b for b in pm.BANDS], fontsize=7); ax.set_ylim(0, 1); ax.set_ylabel('coherence')
    ax.legend(frameon=False, fontsize=7); ax.set_title('Timescales: median coherence per mouse')
    ax = fig.add_subplot(gs[3, 2:])
    for m in MICE:
        sel = [R for R in Rs if pm.mouse(R['name']) == m and R['included']]
        if not sel: continue
        ph = np.array([[s['phase_deg'] for s in R['step3']] for R in sel])
        mean = np.degrees(np.angle(np.exp(1j * np.radians(ph)).mean(0)))
        ax.plot([s['f'] for s in sel[0]['step3']], mean, 'o', color=MCOL[m], ms=7)
    ff = np.geomspace(0.01, 1.0, 400)
    lead = float(np.median([R['step1']['size']['lag_s'][0] for R in Rs if R['included']])) if any(R['included'] for R in Rs) else 0.6
    for off, ls, lab in ((0, '--', 'follows SIZE, %.1f s ahead of it' % lead), (90, ':', 'follows CHANGE, %.1f s ahead of it' % lead)):
        w = (off + 360 * ff * lead + 180) % 360 - 180
        w[np.r_[False, np.abs(np.diff(w)) > 180]] = np.nan
        ax.plot(ff, w, color=MUTED, ls=ls, lw=1.2, label=lab)
    ax.set_xscale('log'); ax.set_xlim(0.01, 1.0); ax.set_ylim(-180, 190); ax.set_yticks([-180, -90, 0, 90, 180]); ax.set_xlabel('frequency (Hz)'); ax.set_ylabel('axon lead (degrees)')
    ax.legend(frameon=False, fontsize=7, loc='lower left'); ax.set_title('Size or change? phase per timescale (lead = step-1 size lag)')
    fig.savefig(os.path.join(OUT, 'summary.png'), dpi=130); plt.close(fig)


# ------------------------------------------------------------------ checks on made-up data
def synthetic(name='AnimalRB24_261030_1744', noise_from='AnimalRB24_261105_1423', n_sim=80):
    """real pupil and real clean periods, made-up axons with a known rule; noise = the axon trace of ANOTHER recording (realistic autocorrelation)"""
    D = pm.load(name); N = pm.load(noise_from); rng = np.random.default_rng(1)
    n = len(D['t']); noise = np.nan_to_num(pm.hp(np.resize(N['y'], n))); noise /= noise.std()
    lag = 5                                                                      # axons lead the pupil by 1 s

    def ahead(x): return np.nan_to_num(np.r_[x[lag:], np.zeros(lag)])

    def make(signal, r2, e): return signal / np.std(signal) * np.sqrt(r2) + e * np.sqrt(1 - r2)

    def other_noise(): return np.roll(noise, rng.integers(n))

    print('1) which signal wins (true R2 about 0.30, pupil follows the axons by 1.0 s), 5 noise draws each')
    F = pm.pupil_features(D['p'], None, D['clean'] & np.isfinite(D['p']))
    for rule in ('rate', 'size', 'dil'):
        truth = {'rate': 'rate of change', 'size': 'size', 'dil': 'dilation only'}[rule]; wins = []; r2 = []; lags = []
        for k in range(5):
            P = pm.Problem(D, y=make(ahead(F[rule]), 0.3, other_noise()), period_s=None); s1 = P.step1()
            best = max(STEP1[:3], key=lambda q: s1[q]['r2']); wins.append(best == truth); r2.append([s1[q]['r2'] for q in STEP1]); lags.append(s1[truth]['lag_s'][0])
        print('   truth %-15s found %d of 5 | mean R2: %s | lag %+.1f s' % (truth, sum(wins), ', '.join('%s %.3f' % (q, v) for q, v in zip(STEP1, np.mean(r2, 0))), np.median(lags)))
    P = pm.Problem(D); F = P.F; mults = (1.0, 2.0, 3.0)
    for truth in ('rate', 'size'):                                        # one rule following the pupil's rate of change, or its size
        base = ahead(F['dil'] if truth == 'rate' else F['size'])
        for split, target in (('start size', 2), ('duration', 1)):
            lab = pm.classes(D, 5.0, split); ebin = pm.event_bins(D, 5.0)
            _, rise_c, rate_c = pm.event_series(F, ebin, lab, target)
            extra = ahead(rate_c if truth == 'rate' else rise_c)          # x m = that class drives m times more per unit of rate / of rise
            mod = P.split_design(lab, 5.0); des = P.rule(5.0)[0]
            print('2) axons follow pupil %s | split by %s (class "%s" gets the extra; dilations per class %s)' % (truth, split, pm.SPLITS[split][target], pm.n_events_used(D, 5.0, lab, P.idx)), flush=True)
            for m in mults:
                n_m = n_sim * (2 if m == 1 else 1)
                Y = np.stack([pm.hp((base + (m - 1) * extra) / base.std() * np.sqrt(0.3) + other_noise() * np.sqrt(0.7), pm.HP_S, P.mask)[P.idx] for _ in range(n_m)], 1)
                g = pm.gains(des, mod, Y); r1 = des.ridge_cv_many(des.y_stats(Y))[0]
                p = np.array([(1 + (pm.null_gains(P, mod, 5.0, Y[:, k], 99, rng) >= g[k]).sum()) / 100 for k in range(n_m)])
                print('   x%g: found (p <= 0.05) in %3.0f %% of %d | median gain %+.1f %% of R2 | median p %.2f | one-rule R2 %.3f' % (
                    m, 100 * np.mean(p <= 0.05), n_m, 100 * np.median(g / r1), np.median(p), np.median(r1)), flush=True)
    print('SYNTHETIC_DONE')


# ------------------------------------------------------------------ checks against earlier results
def data_checks():
    print('1) pupil-axon r of shift_null (area, 1..30 s band, pupil +1.2 s); expected 0.64 / 0.39 / 0.34')
    for nm in (PILOT[2], PILOT[0], PILOT[1]):
        S = rc.Sess(nm, with_rejected=False, verbose=False)
        raw = np.asarray(S.beh['pupil'], float); f = xc.bandpass(raw); f[~np.isfinite(raw)] = np.nan
        k = int(round(1.2 / DT)); x = np.r_[f[k:], np.full(k, np.nan)]
        y = np.nanmean(xc.bandpass(S.dff[S.sig].astype(float)), 0)
        m = np.isfinite(x) & np.isfinite(y)
        print('   %-18s r = %.3f' % (short(nm), np.corrcoef(x[m], y[m])[0, 1]))
    print('2) prototype counts, RB23_261021_1747; expected 177 dilations, 40 spontaneous')
    X = xc.load_xs('AnimalRB23_261021_1747'); tr = pe.trace(X); ev = pe.label(pe.detect(tr), X, tr)
    print('   %d dilations, %d spontaneous' % (len(ev), sum(e['cls'] == 'spontaneous' for e in ev)))
    print('3) clean_mask against the labels of pupil_events (every dilation of every usable recording)')
    bad = tot = 0
    for nm in usable_names():
        X = xc.load_xs(nm); tr = pe.trace(X); ev = pe.label(pe.detect(tr), X, tr)
        ok = pm.clean_mask(X, np.array([e['t'] for e in ev])); lab = np.array([e['cls'] == 'spontaneous' for e in ev])
        bad += int((ok != lab).sum()); tot += len(ev)
    print('   %d of %d dilations disagree' % (bad, tot))
    print('CHECKS_DONE')


def run_one(args):
    name, sim, force, folder = args
    set_out(folder)
    R = analyse(name, sim=sim, force=force); fig_recording(R)
    return name, '%.0f s | full R2 %.3f | start %+.1f %% p %.3f | duration %+.1f %% p %.3f' % (R['seconds'], R['step1']['full']['r2'],
        100 * R['splits']['start size']['rel'], R['splits']['start size']['p'], 100 * R['splits']['duration']['rel'], R['splits']['duration']['p'])


if __name__ == '__main__':
    import concurrent.futures as cf
    args = [a for a in sys.argv[1:] if not a.startswith('--')]; flags = {a for a in sys.argv[1:] if a.startswith('--')}
    if '--synthetic' in flags: synthetic(); sys.exit()
    if '--check' in flags: data_checks(); sys.exit()
    curated = '--valid' in flags; complete = curated or '--all' in flags
    folder = 'model_test_valid' if curated else 'model_test'; set_out(folder)
    names = valid_names() if curated else usable_names() if complete else (args or list(PILOT))
    print('%d recordings -> %s' % (len(names), OUT), flush=True)
    failed = []
    if '--figures' not in flags:
        donors()
        jobs = [(n, '--no-sim' not in flags, '--force' in flags, folder) for n in names]
        with cf.ProcessPoolExecutor(max_workers=int(os.environ.get('NW', 3))) as ex:
            fut = {ex.submit(run_one, j): j[0] for j in jobs}
            for f in cf.as_completed(fut):
                try: print(short(f.result()[0]), f.result()[1], flush=True)
                except Exception as e: failed.append(fut[f]); print('FAILED', short(fut[f]), type(e).__name__, e, flush=True); traceback.print_exc()
    Rs = [pickle.load(open(os.path.join(CDIR, n + '.pkl'), 'rb')) for n in names if os.path.exists(os.path.join(CDIR, n + '.pkl'))]
    if '--figures' in flags:
        for R in Rs: fig_recording(R)
    if Rs: summary(Rs); write_tables(Rs); write_readme(Rs, complete and not failed and len(Rs) == len(names), curated)
    print('PUPIL_MODELS_DONE' if not failed else 'PUPIL_MODELS_FAILED %s' % failed)
