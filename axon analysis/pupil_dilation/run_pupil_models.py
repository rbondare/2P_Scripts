"""Run the pupil model test (rules: pupil_models.py).

usage:  python run_pupil_models.py --synthetic              checks on made-up axons with a known rule
        python run_pupil_models.py --check                  checks against earlier results on the real data
        python run_pupil_models.py <session> [<session>...] analyse these recordings (add --no-sim to skip step 4, --force to reload the data)
        python run_pupil_models.py --all                    every usable recording
        python run_pupil_models.py --figures <session>...   redraw figures and tables from the saved results
Outputs axon analysis/plots/pupil_dilation/model_test/: <recording>.png, summary.png, results.csv, README.md, cache/
"""
import os, sys, csv, pickle, time, traceback
os.environ.setdefault('OMP_NUM_THREADS', '2'); os.environ.setdefault('MKL_NUM_THREADS', '2')
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import binom

import pupil_models as pm
from pupil_models import pe, xc, rc, DT, AX

OUT = os.path.join(AX, 'plots', 'pupil_dilation', 'model_test'); CDIR = os.path.join(OUT, 'cache')
MICE = ('RB22', 'RB23', 'RB24'); MCOL = dict(RB22='#2a78d6', RB23='#eb6834', RB24='#1baf7a')       # categorical slots 1-3
ORD = ('#86b6ef', '#2a78d6', '#104281')                                                            # ordered classes: one hue, light -> dark
INK, MUTED = '#0b0b0b', '#8a8984'
PILOT = ('AnimalRB22_261023_1314', 'AnimalRB23_261028_1714', 'AnimalRB24_261030_1744')
STEP1 = ('size', 'rate of change', 'dilation only', 'size + dilation', 'full')
SIM_TARGETS = (('start size', 2), ('duration', 1), ('duration', 2))
N_SHUFFLE, N_SHUFFLE_SIDE = 500, 200
plt.rcParams.update({'font.family': 'Arial', 'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.titlesize': 8.5,
                     'axes.titleweight': 'bold', 'axes.titlelocation': 'left'})


def short(n): return n.replace('Animal', '')


def usable_names():
    import rec_data
    return rec_data.usable_sessions()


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
    return dict(step1={k: v['r2'] for k, v in P.step1().items()}, splits={s: P.split_gain(s, 5.0, N_SHUFFLE_SIDE, rng) for s in pm.SPLITS}, minutes=P.minutes)


def analyse(name, sim=True, force=False):
    t0 = time.time(); D = pm.load(name, force=force); rng = np.random.default_rng(pm.seed(name))
    don = [(k, v) for k, v in donors().items() if k != name]
    P = pm.Problem(D)
    R = dict(name=name, minutes=P.minutes, total_minutes=len(D['t']) * DT / 60, n_sig=D['n_sig'])
    R['n_dil'] = int(sum(pm.n_events_used(D, 5.0, pm.classes(D, 5.0, 'duration'), P.idx)))
    R['step1'] = P.step1()
    R['face_r2'] = pm.reference_r2(P, D['face']) if D['face'] is not None else np.nan
    R['ceiling'] = pm.ceiling(D['roi'], P.idx, pm.HP_S, rng)
    R['other'] = pm.other_recording_r2(P, don, rng)
    R['other95'] = float(np.percentile(R['other'], 95))
    full = R['step1']['full']['r2']
    why = []
    if P.minutes < pm.MIN_CLEAN_MIN: why.append('under %d clean min' % pm.MIN_CLEAN_MIN)
    if R['n_dil'] < pm.MIN_DIL: why.append('under %d dilations' % pm.MIN_DIL)
    if full < pm.MIN_R2: why.append('R2 under %.2f' % pm.MIN_R2)
    if full <= R['other95']: why.append('not above other recordings')
    R['included'] = not why; R['why_not'] = ', '.join(why)
    R['splits'] = {s: P.split_gain(s, 5.0, N_SHUFFLE, rng) for s in pm.SPLITS}
    R['step3'] = pm.step3(D, don, rng)
    # held-out prediction for the example trace
    pred = np.full(len(P.y), np.nan); P.pooled()[0].ridge_cv(P.y, pred=pred)
    R['example'] = dict(t=D['t'] - D['t'][0], y=np.where(np.isin(np.arange(len(D['t'])), P.idx), P.y_full, np.nan), pupil=P.F['size'],
                        pred=np.full(len(D['t']), np.nan))
    R['example']['pred'][P.idx] = pred
    # duration split at other minimum rises
    R['delta'] = {d: P.split_gain('duration', d, N_SHUFFLE_SIDE, rng) for d in pm.DELTAS if d != 5.0}
    R['sens'] = {'no high-pass': side_run(D, rng, period_s=None), '30 s high-pass': side_run(D, rng, period_s=30.0)}
    R['ctrl'] = {}
    if D['rej'] is not None: R['ctrl']['rejected ROIs as signal'] = side_run(D, rng, y=D['rej'])
    if D['shift'] is not None: R['ctrl']['brain shift added'] = side_run(D, rng, extra=D['shift'])
    # pictures
    sp, rel, A = pm.aligned_axon(D)
    ev = D['events'][5.0]; R['align'] = {}
    for split in pm.SPLITS:
        lab = pm.classes(D, 5.0, split)[sp]; curves = []
        for c in range(3):
            m = lab == c
            if m.sum() < 5: curves.append(None); continue
            n = np.isfinite(A[m]).sum(0); mean = np.where(n >= 5, np.nansum(A[m], 0) / np.maximum(n, 1), np.nan)
            sd = np.where(n >= 5, np.sqrt(np.nansum((A[m] - mean) ** 2, 0) / np.maximum(n - 1, 1)), np.nan)
            k = 10 / ev['rise'][sp][m].mean()
            curves.append(dict(n=int(m.sum()), rise=float(ev['rise'][sp][m].mean()), mean=mean * k, sem=sd / np.sqrt(np.maximum(n, 1)) * k))
        R['align'][split] = curves
    R['rel'] = rel
    R['grid'] = pm.size_grid(D)
    R['rho_pre_rise'] = float(np.corrcoef(ev['pre'][sp], ev['rise'][sp])[0, 1]) if len(sp) > 10 else np.nan
    R['sim'] = [pm.step4(P, s, c, rng=rng) for s, c in SIM_TARGETS] if sim else []
    R['seconds'] = time.time() - t0
    os.makedirs(CDIR, exist_ok=True); pickle.dump(R, open(os.path.join(CDIR, name + '.pkl'), 'wb'))
    return R


# ------------------------------------------------------------------ figure of one recording
def fig_recording(R):
    nm = short(R['name'])
    fig = plt.figure(figsize=(15, 13.5)); gs = fig.add_gridspec(4, 6, height_ratios=[1, 1, 1, 0.75], hspace=0.62, wspace=0.75, left=0.06, right=0.98, top=0.915, bottom=0.05)
    # A step 1
    ax = fig.add_subplot(gs[0, :2]); v = [R['step1'][k]['r2'] for k in STEP1]
    ax.bar(range(len(STEP1)), v, width=0.66, color=['#2a78d6'] * 4 + ['#104281'])
    for i, x in enumerate(v): ax.text(i, max(x, 0) + 0.006, '%.2f' % x, ha='center', fontsize=7.5, color=INK)
    ax.axhline(R['other95'], color=MUTED, lw=1, ls='--'); ax.text(4.45, R['other95'], 'other recordings, 95 %', fontsize=6.5, color=MUTED, ha='right', va='bottom')
    if np.isfinite(R['face_r2']): ax.axhline(R['face_r2'], color='#eb6834', lw=1.2, ls=':'); ax.text(-0.45, R['face_r2'], 'face motion (reference) %.2f' % R['face_r2'], fontsize=6.5, color=INK, va='bottom')
    ax.set_xticks(range(len(STEP1))); ax.set_xticklabels(['size', 'rate of\nchange', 'dilation\nonly', 'size +\ndilation', 'full\npooled'])
    ax.set_ylabel('held-out R$^2$'); ax.set_ylim(min(0, min(v)) - 0.02, max(v + [R['face_r2'] if np.isfinite(R['face_r2']) else 0, R['other95']]) * 1.25 + 0.02)
    lags = ', '.join('%s %+.1f s' % (k.replace(' of change', ''), R['step1'][k]['lag_s'][0]) for k in STEP1[:3])
    ax.set_title('Step 1: which pupil signal?\nnoise ceiling %.2f | pupil lag: %s' % (R['ceiling'], lags), fontsize=8)
    # B step 2
    for j, split in enumerate(pm.SPLITS):
        s = R['splits'][split]; ax = fig.add_subplot(gs[0, 2 + j * 2: 4 + j * 2]); base = s['r2_pooled']
        if base > 0:
            ax.hist(100 * s['null'] / base, bins=30, color='#c3c2b7', label='shifted labels')
            ax.axvline(100 * s['rel'], color='#104281', lw=2.2, label='real labels'); ax.axvline(10, color='#e34948', lw=1, ls='--', label='10 % line')
        ax.set_xlabel('gain over the pooled model (% of its R$^2$)'); ax.set_ylabel('shuffles')
        ax.set_title('Step 2: split by %s\ngain %+.1f %%, p %.3f | dilations %s' % (split, 100 * s['rel'], s['p'], ' / '.join(map(str, s['n_events']))), fontsize=8)
        if j == 0: ax.legend(frameon=False, fontsize=6.5)
    # D, E aligned traces
    rel = R['rel']
    for j, split in enumerate(pm.SPLITS):
        ax = fig.add_subplot(gs[1, j * 2: j * 2 + 2])
        for c, cur in enumerate(R['align'][split]):
            if cur is None: continue
            ax.fill_between(rel, cur['mean'] - cur['sem'], cur['mean'] + cur['sem'], color=ORD[c], alpha=0.22, lw=0)
            ax.plot(rel, cur['mean'], color=ORD[c], lw=1.8, label='%s (n %d, rise %.0f %%)' % (pm.SPLITS[split][c], cur['n'], cur['rise']))
        ax.axvline(0, color=INK, lw=0.7, ls='--'); ax.axhline(0, color=MUTED, lw=0.6); ax.set_xlim(-3, 15 if split == 'duration' else 8)
        ax.set_xlabel('time from dilation start (s)'); ax.set_ylabel('axon dF/F per 10 % rise'); ax.legend(frameon=False, fontsize=6.5)
        ax.set_title('Axons per unit of pupil rise, by %s\noverlapping curves = one rule (descriptive)' % split, fontsize=8)
    # F grid
    ax = fig.add_subplot(gs[1, 4:]); val, num = R['grid']; lim = np.nanmax(np.abs(val)) if np.isfinite(val).any() else 1
    im = ax.imshow(val, cmap='RdBu_r', vmin=-lim, vmax=lim)
    for i in range(3):
        for j in range(3):
            if num[i, j]: ax.text(j, i, ('%.3f\n' % val[i, j] if np.isfinite(val[i, j]) else '') + 'n %d' % num[i, j], ha='center', va='center', fontsize=7, color=INK if not np.isfinite(val[i, j]) or abs(val[i, j]) < 0.6 * lim else 'white')
    ax.set_xticks(range(3)); ax.set_xticklabels(['small', 'middle', 'big']); ax.set_yticks(range(3)); ax.set_yticklabels(['small', 'middle', 'big'])
    ax.set_xlabel('size at the peak'); ax.set_ylabel('size at the start'); fig.colorbar(im, ax=ax, fraction=0.046, label='dF/F per 10 % rise')
    ax.set_title('"From size to size": response -1..+1.5 s\ndescriptive; blank = under 5 events', fontsize=8)
    # C step 3
    ax = fig.add_subplot(gs[2, :2]); S3 = R['step3']
    ax.bar(range(len(S3)), [s['coh'] for s in S3], width=0.62, color='#2a78d6')
    for i, s in enumerate(S3):
        ax.plot([i - 0.38, i + 0.38], [s['null95']] * 2, color=INK, lw=1.4)
        ax.text(i, max(s['coh'], s['null95']) + 0.02, '%+.0f°\n%+.1f s' % (s['phase_deg'], s['lead_s']), ha='center', fontsize=7)
    ax.set_xticks(range(len(S3))); ax.set_xticklabels(['%g-%g Hz\n(%.0f-%.0f s)' % (a, b, 1 / b, 1 / a) for a, b in pm.BANDS], fontsize=7)
    ax.set_ylim(0, 1.05); ax.set_ylabel('coherence axons-pupil')
    ax.set_title('Step 3: timescales (black = chance 95 %)\nlabels: phase and time by which axons LEAD the pupil', fontsize=8)
    # G step 4
    ax = fig.add_subplot(gs[2, 2:4])
    if R['sim']:
        for k, s in enumerate(R['sim']):
            m = sorted(s['res']); x = [100 * s['res'][q]['rel'] for q in m]; y = [s['res'][q]['found'] for q in m]
            col = ['#2a78d6', '#eb6834', '#1baf7a'][k]
            ax.plot(x, y, '-o', color=col, ms=5, lw=1.6, label='%s: %s' % (s['split'], s['target']))
            for q, xx, yy in zip(m, x, y): ax.annotate('x%g' % q, (xx, yy), textcoords='offset points', xytext=(3, 3 + 8 * k), fontsize=6, color=col)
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
    for d, v in R['delta'].items(): rows.append(('min rise %g %%' % d, '%.2f' % v['r2_pooled'], '-', f(v)))
    for i, r in enumerate(rows):
        for x, txt in zip((0.0, 0.42, 0.56, 0.80), r): ax.text(x, 1 - i * 0.105, txt, fontsize=7, va='top', transform=ax.transAxes, fontweight='bold' if i < 2 else 'normal')
    ax.set_title('Same test under other settings and controls', fontsize=8)
    # I example
    E = R['example']; fin = np.where(np.isfinite(E['pred']))[0]
    span = int(240 / DT); counts = np.convolve(np.isfinite(E['pred']).astype(float), np.ones(span), 'valid'); a = int(np.argmax(counts)); sl = slice(a, a + span)
    sub = gs[3, :].subgridspec(2, 1, hspace=0.12)
    ax = fig.add_subplot(sub[0]); ax.plot(E['t'][sl], E['pupil'][sl], color=INK, lw=1); ax.set_ylabel('pupil\n(high-passed, %)', fontsize=7); ax.set_xticklabels([])
    ax.set_title('Example 4 min: pupil, axons and the held-out prediction of the full pooled model (gaps = not spontaneous)', fontsize=8)
    ax2 = fig.add_subplot(sub[1], sharex=ax); ax2.plot(E['t'][sl], E['y'][sl], color=INK, lw=1, label='axons'); ax2.plot(E['t'][sl], E['pred'][sl], color='#eb6834', lw=1.4, label='predicted from the pupil')
    ax2.set_ylabel('dF/F', fontsize=7); ax2.set_xlabel('time in the recording (s)'); ax2.legend(frameon=False, fontsize=6.5, ncol=2, loc='upper right')
    fig.suptitle('%s | %.0f of %.0f min spontaneous and usable | %d dilations | %d signal-like ROIs | %s' % (
        nm, R['minutes'], R['total_minutes'], R['n_dil'], R['n_sig'], 'counts for the split question' if R['included'] else 'does NOT count: ' + R['why_not']), fontsize=10.5, y=0.975)
    os.makedirs(OUT, exist_ok=True); fig.savefig(os.path.join(OUT, nm + '.png'), dpi=130); plt.close(fig)


# ------------------------------------------------------------------ tables and verdict
def found_at_10(R, split):
    """detection rate of a class difference worth a 10 % gain, interpolated from the simulations of one recording (best-populated target of the split)"""
    out = []
    for s in R['sim']:
        if s['split'] != split: continue
        m = sorted(s['res']); x = np.array([100 * s['res'][q]['rel'] for q in m]); y = np.array([s['res'][q]['found'] for q in m])
        o = np.argsort(x); out.append(float(np.interp(10, x[o], y[o])) if x.max() >= 10 else np.nan)
    return out


def write_tables(Rs):
    cols = ['recording', 'mouse', 'included', 'why_not', 'clean_min', 'dilations', 'ceiling'] + ['r2_' + k for k in STEP1] + ['r2_face', 'r2_other95']
    cols += ['%s_%s' % (s.replace(' ', '_'), k) for s in pm.SPLITS for k in ('gain_pct', 'p', 'n0', 'n1', 'n2')]
    cols += ['coh_%g_%g' % b for b in pm.BANDS] + ['phase_%g_%g' % b for b in pm.BANDS]
    with open(os.path.join(OUT, 'results.csv'), 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=cols); w.writeheader()
        for R in Rs:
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
        split_ok = n > 0 and all(np.isfinite(med[m]) and med[m] >= 0.10 for m in MICE) and pbin < 0.05
        power = float(np.median(det)) if det else np.nan
        out[split] = dict(n=n, med=med, k=k, pbin=pbin, power=power, verdict='split' if split_ok else 'pool' if np.isfinite(power) and power >= 0.8 else 'cannot tell')
    return out


def write_readme(Rs, complete):
    V = verdicts(Rs); inc = [R for R in Rs if R['included']]
    L = ['# Pupil model test: can dilations be pooled?', '',
         '%s: %d recordings analysed, %d count (>= %d clean min, >= %d dilations, full-model R2 >= %.2f and above other recordings).' % (
             'ALL usable recordings' if complete else '**PILOT, no verdict yet**', len(Rs), len(inc), pm.MIN_CLEAN_MIN, pm.MIN_DIL, pm.MIN_R2), '',
         'Rules and definitions: `pupil_dilation/pupil_models.py` (fixed before looking at results).', '',
         '| recording | counts | clean min | dilations | R2 size | R2 rate | R2 dilation only | R2 size+dil | R2 full | start-size gain (p) | duration gain (p) |',
         '|---|---|---|---|---|---|---|---|---|---|---|']
    for R in Rs:
        L.append('| %s | %s | %.0f | %d | %s | %+.1f %% (%.3f) | %+.1f %% (%.3f) |' % (
            short(R['name']), 'yes' if R['included'] else 'no: ' + R['why_not'], R['minutes'], R['n_dil'], ' | '.join('%.3f' % R['step1'][k]['r2'] for k in STEP1),
            100 * R['splits']['start size']['rel'], R['splits']['start size']['p'], 100 * R['splits']['duration']['rel'], R['splits']['duration']['p']))
    L += ['', '## Verdict per split' + ('' if complete else ' (shown for the code check only: needs all recordings)'), '',
          '| split | recordings | median gain RB22 / RB23 / RB24 | above label chance (binomial p) | detection of a 10 % gain | verdict |', '|---|---|---|---|---|---|']
    for s, v in V.items():
        L.append('| %s | %d | %s | %d (%.3f) | %s | %s |' % (s, v['n'], ' / '.join('%.1f %%' % (100 * v['med'][m]) if np.isfinite(v['med'][m]) else '-' for m in MICE), v['k'], v['pbin'],
                                                    '%.0f %%' % (100 * v['power']) if np.isfinite(v['power']) else 'not reached by x2', v['verdict'] if complete else '-'))
    open(os.path.join(OUT, 'README.md'), 'w', encoding='utf-8').write('\n'.join(L) + '\n')


def summary(Rs):
    Rs = sorted(Rs, key=lambda R: R['name']); x = np.arange(len(Rs)); names = [short(R['name']) for R in Rs]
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
            hi = 100 * s['null95'] / s['r2_pooled']
            ax.plot([i - 0.3, i + 0.3], [hi, hi], color=MUTED, lw=1.4)
            ax.scatter(i, 100 * s['rel'], s=46, color=col if s['p'] < 0.05 else 'white', edgecolor=col, lw=1.4, alpha=1 if R['included'] else 0.35)
        ax.axhline(10, color='#e34948', lw=1, ls='--'); ax.axhline(0, color=MUTED, lw=0.6); ax.set_ylabel('gain (% of pooled R$^2$)')
        ax.set_title('Does splitting by %s help? (red = 10 %% line; grey = shifted labels 95 %%; filled = above chance)' % split)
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
        ax.plot(range(len(pm.BANDS)), mean, '-o', color=MCOL[m], lw=1.8)
    fc = np.array([np.sqrt(a * b) for a, b in pm.BANDS])
    ax.plot(range(len(pm.BANDS)), np.minimum(360 * fc * 1.0, 180), color=MUTED, ls='--', lw=1, label='follows SIZE, 1 s earlier')
    ax.plot(range(len(pm.BANDS)), np.minimum(90 + 360 * fc * 1.0, 180), color=MUTED, ls=':', lw=1.3, label='follows CHANGE, 1 s earlier')
    ax.set_xticks(range(len(pm.BANDS))); ax.set_xticklabels(['%g-%g Hz' % b for b in pm.BANDS], fontsize=7); ax.set_ylim(-180, 190); ax.set_ylabel('axon lead (degrees)')
    ax.legend(frameon=False, fontsize=7); ax.set_title('Size or change? phase per timescale')
    fig.savefig(os.path.join(OUT, 'summary.png'), dpi=130); plt.close(fig)


# ------------------------------------------------------------------ checks on made-up data
def synthetic(name='AnimalRB24_261030_1744', noise_from='AnimalRB24_261105_1423'):
    """real pupil and real clean periods, made-up axons with a known rule; noise = the axon trace of ANOTHER recording (realistic autocorrelation)"""
    D = pm.load(name); N = pm.load(noise_from); rng = np.random.default_rng(1)
    n = len(D['t']); noise = pm.hp(np.resize(N['y'], n)); noise = np.nan_to_num(noise) / np.nanstd(noise)
    F = pm.pupil_features(D['p']); lag = 5                                        # axons lead the pupil by 1 s
    def ahead(x): return np.nan_to_num(np.r_[x[lag:], np.zeros(lag)])

    def make(signal, r2, roll=None):
        s = signal / np.std(signal); e = np.roll(noise, rng.integers(n) if roll is None else roll)
        return s * np.sqrt(r2) + e * np.sqrt(1 - r2)

    print('1) which signal wins (true R2 about 0.30, pupil follows the axons by 1.0 s)')
    for rule, sig in (('rate of change', ahead(F['rate'])), ('size', ahead(F['size'])), ('dilation only', ahead(F['dil']))):
        P = pm.Problem(D, y=make(sig, 0.3), period_s=None)
        P.y_full = make(sig, 0.3, roll=1234); P.y = P.y_full[P.idx]; P._pooled = None
        s1 = P.step1()
        best = max(STEP1[:3], key=lambda k: s1[k]['r2'])
        print('   truth %-15s -> best single %-15s %s | lag %+.1f s | %s' % (rule, best, ' '.join('%s %.3f' % (k, s1[k]['r2']) for k in STEP1), s1[best]['lag_s'][0], 'OK' if best == rule else 'WRONG'))
    base = ahead(F['dil'])
    for split, target in (('start size', 2), ('duration', 1)):
        print('2) split by %s: one rule for all (false alarms) and one class x2 (detection)' % split)
        lab = pm.classes(D, 5.0, split); ebin = pm.event_bins(D, 5.0)
        member = np.where(ebin >= 0, lab[np.maximum(ebin, 0)] == target, False)
        P = pm.Problem(D)
        models = [P.split_design(s, 5.0) for s in [lab] + pm.shifted_labels(lab, 99, rng)]
        des = pm.Design(P.pooled_X(), P.folds)
        for mult in (1.0, 2.0, 3.0):
            found = []; rel = []; ps = []
            for k in range(40):
                sig = base + (mult - 1) * ahead(F['dil'] * member)
                y = (base / np.std(base) + (sig - base) / np.std(base)) * np.sqrt(0.3) + np.roll(noise, rng.integers(n)) * np.sqrt(0.7)
                y = pm.hp(y)[P.idx]
                b = des.ridge_cv(y)[0]; g = np.array([m.ridge_cv(y)[0] for m in models]) - b
                p = (1 + (g[1:] >= g[0]).sum()) / len(g); ps.append(p); found.append(p <= 0.05); rel.append(g[0] / b)
            print('   x%g: found in %2.0f %% of 40 | median gain %+.1f %% of R2 | median p %.2f' % (mult, 100 * np.mean(found), 100 * np.median(rel), np.median(ps)))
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
    name, sim, force = args
    R = analyse(name, sim=sim, force=force); fig_recording(R)
    return name, '%.0f s | full R2 %.3f | start %+.1f %% p %.3f | duration %+.1f %% p %.3f' % (R['seconds'], R['step1']['full']['r2'],
        100 * R['splits']['start size']['rel'], R['splits']['start size']['p'], 100 * R['splits']['duration']['rel'], R['splits']['duration']['p'])


if __name__ == '__main__':
    import concurrent.futures as cf
    args = [a for a in sys.argv[1:] if not a.startswith('--')]; flags = {a for a in sys.argv[1:] if a.startswith('--')}
    if '--synthetic' in flags: synthetic(); sys.exit()
    if '--check' in flags: data_checks(); sys.exit()
    complete = '--all' in flags
    names = usable_names() if complete else (args or list(PILOT))
    failed = []
    if '--figures' not in flags:
        donors()
        jobs = [(n, '--no-sim' not in flags, '--force' in flags) for n in names]
        with cf.ProcessPoolExecutor(max_workers=int(os.environ.get('NW', 3))) as ex:
            fut = {ex.submit(run_one, j): j[0] for j in jobs}
            for f in cf.as_completed(fut):
                try: print(short(f.result()[0]), f.result()[1], flush=True)
                except Exception as e: failed.append(fut[f]); print('FAILED', short(fut[f]), type(e).__name__, e, flush=True); traceback.print_exc()
    Rs = [pickle.load(open(os.path.join(CDIR, n + '.pkl'), 'rb')) for n in names if os.path.exists(os.path.join(CDIR, n + '.pkl'))]
    if '--figures' in flags:
        for R in Rs: fig_recording(R)
    if Rs: summary(Rs); write_tables(Rs); write_readme(Rs, complete and not failed)
    print('PUPIL_MODELS_DONE' if not failed else 'PUPIL_MODELS_FAILED %s' % failed)
