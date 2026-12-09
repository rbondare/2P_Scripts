"""No spout vs spout: is the axon activity different, and does behaviour alone account for it?  (axon analysis/spout_vs_passive)

    miniforge3/python.exe -B compare.py            all contrasts -> results/*.csv + results/compare.pkl  (a few minutes)

QUESTION  From 2026-10-30 the mice were water restricted and had a passive context (square, no spout) and an engaged one (lick task, spout).
          Is the shared fluctuation of the LC axons different, and is the difference the same behaviour doing it (running, face movement, whisking, pupil)?
MEASURE   per 10 s window c_w = mean covariance between different fibres (measures.py).  A group's activity = sqrt of its weighted mean of c_w ("shared SD, % of
          brightness"), each RECORDING weighted equally (a 100-min task recording does not outvote a 20-min one).  Ratio = no-spout / task.
CONTRASTS 1. SAME DAY (primary): the days that hold both a no-spout and a spout recording of RB24 and enough usable windows.  Day-to-day differences among task recordings are as large
             as the context effect, so a pooled comparison across days would mostly measure the day.
          2. Regime (secondary): early (<= 11-05, the face is sometimes quiet) and late (>= 11-06, the mouse nearly always moves), all days of the regime.
BEHAVIOUR ADJUSTMENT (both fitted on the SPOUT windows only, applied to the NO-SPOUT windows: "what would the spout recordings show with the no-spout behaviour?")
          A matched   four states: rest (run < 10 %, face moving < 50 %), face only (run < 10 %, moving >= 50 %), mixed (10-90 % running), running (>= 90 %).  Direct
                      standardisation to the no-spout state mix over the states both groups have (>= 4 windows each).
          B regression  c_w ~ run + moving + whisk + pupil on the spout windows; predicted for the no-spout windows whose behaviour lies inside the range (1st-99th percentile) of the
                      spout windows, so nothing is extrapolated.
          Both report the SHARE of no-spout windows they could be applied to (support).  Recordings without behaviour (1408, camera frames lost) enter the raw comparison only.
UNCERTAINTY  2000 draws: fibres of every recording redrawn with replacement, windows redrawn in blocks of 120 s within each recording.  This is the uncertainty of what happened in the
          recordings we have; it does NOT cover recording-to-recording differences (one or two recordings per cell, one mouse).  The leave-one-recording-out range is given next to it.

READING RULE (written before any ratio was computed)
  - "different" = the 95 % interval of the raw ratio excludes 1.
  - "behaviour explains it" = raw ratio different, adjusted ratio's interval includes 1 AND support >= 50 % of the no-spout windows.
  - "behaviour does not explain it" = adjusted ratio's interval excludes 1 on the same side as the raw ratio, support >= 50 %.
  - support < 50 %: "not testable": the behaviour of the two contexts does not overlap enough.
  - a day / regime with no usable window on one side (< MIN_WIN windows per recording) is not computed.
Z: is only read.
"""
import os, sys, csv, pickle, itertools
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); AX = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import measures as M, groups

OUT = os.path.join(HERE, 'results'); os.makedirs(OUT, exist_ok=True)
N_BOOT, BLOCK_S, MIN_WIN, MIN_STRATUM, SUPPORT_MIN = 2000, 120.0, 10, 4, 0.5
STATES = ['rest', 'face only', 'mixed', 'running']
BEH = ['run', 'moving', 'whisk', 'pupil']


# ------------------------------------------------------------------------------------------------ data
class Rec:
    def __init__(self, t, cond, variant='all'):
        self.name, self.cond, self.regime, self.date = t['name'], cond, M.regime(t['name']), groups.date(t['name'])
        self.C = np.asarray(t['C']); self.nf = t['n_fib']; self.nw = len(self.C); self.t0 = t['t0']; self.variant = variant
        self.sel = np.ones((self.nw, self.nf)) if variant == 'all' else np.asarray(t['sel_top'], float)
        self.beh = {k: np.asarray(t[k], float) for k in BEH}
        self.has_beh = bool(np.isfinite(self.beh['run']).any() and np.isfinite(self.beh['moving']).any() and np.isfinite(self.beh['pupil']).any())
        self.has_whisk = bool(np.isfinite(self.beh['whisk']).any())
        self.block = (self.t0 // BLOCK_S).astype(int)
        self.state = self._state()
        self.c0 = self.pairmean(np.ones(self.nf))

    def _state(self):
        r, m = self.beh['run'], self.beh['moving']
        s = np.full(self.nw, -1)
        s[(r < 0.1) & (m < 0.5)] = 0; s[(r < 0.1) & (m >= 0.5)] = 1; s[(r >= 0.1) & (r < 0.9)] = 2; s[r >= 0.9] = 3
        return s

    def pairmean(self, mult):
        """mean covariance over pairs of different fibres, per window; mult = how often each fibre is drawn; fibres outside the window's set count 0"""
        ms = self.sel * mult[None, :]
        quad = np.einsum('wi,wij,wj->w', ms, self.C, ms) - np.einsum('wi,wii->w', ms ** 2, self.C)
        return quad / np.maximum(ms.sum(1) ** 2 - (ms ** 2).sum(1), 1e-12)

    def draw(self, rng):
        """one bootstrap draw -> (c per window with resampled fibres, count per window from resampled blocks)"""
        mult = np.bincount(rng.integers(0, self.nf, self.nf), minlength=self.nf).astype(float)
        have = np.unique(self.block); pick = rng.choice(have, len(have))
        count = np.bincount(pick, minlength=self.block.max() + 1)[self.block].astype(float)
        return self.pairmean(mult), count


def load_recs(win_s=10.0, mode='free', variant='all'):
    T = M.all_tables(win_s, mode); cond = {r['name']: r['cond'] for r in groups.table()}
    recs = {}
    for n, t in T.items():
        if len(t.get('c', [])) or len(t.get('act', [])):
            if len(t['act']) >= MIN_WIN: recs[n] = Rec(t, cond[n], variant)
    return recs


# ------------------------------------------------------------------------------------------------ statistics (one draw or the data)
def group_cov(units, sel=None):
    """weighted mean of c over windows; units = [(rec, c, count)], every recording weight 1.  sel(rec) -> boolean mask of windows to use"""
    num = den = 0.0
    for rec, c, count in units:
        m = np.ones(rec.nw, bool) if sel is None else sel(rec)
        w = count * m
        if w.sum() <= 0: continue
        num += (w * c).sum() / w.sum(); den += 1
    return num / den if den else np.nan


def sq(x): return np.sign(x) * np.sqrt(abs(x)) if np.isfinite(x) else np.nan


def stats(K, N):
    """K, N = lists of (rec, c, count).  -> dict of raw, matched, regression values (covariances) and supports"""
    out = dict(raw_K=group_cov(K), raw_N=group_cov(N))
    K = [u for u in K if u[0].has_beh]; N = [u for u in N if u[0].has_beh]            # recordings without behaviour (1408) enter the raw ratio only
    out.update(rawb_K=group_cov(K), rawb_N=group_cov(N))                              # raw ratio on the same recordings the adjustments use
    # A matched: states both groups have
    cnt = lambda U, s: sum(((rec.state == s) * count).sum() / max(count.sum(), 1) for rec, c, count in U)       # recording-weighted share of windows (sum over recordings)
    nK = [sum(((rec.state == s) * count).sum() for rec, c, count in K) for s in range(4)]
    nN = [sum(((rec.state == s) * count).sum() for rec, c, count in N) for s in range(4)]
    ok = [s for s in range(4) if nK[s] >= MIN_STRATUM and nN[s] >= MIN_STRATUM and all(r.has_beh for r, _, _ in K + N)]
    if ok:
        wN = np.array([sum(((rec.state == s) * count / max(count.sum(), 1)).sum() for rec, c, count in N) for s in ok]); wN = wN / wN.sum()
        kv = np.array([group_cov(K, lambda r, s=s: r.state == s) for s in ok]); nv = np.array([group_cov(N, lambda r, s=s: r.state == s) for s in ok])
        out['match_K'] = float((wN * kv).sum()); out['match_N'] = float((wN * nv).sum())
        tot = sum(((rec.state >= 0) * count / max(count.sum(), 1)).sum() for rec, c, count in N)
        out['match_support'] = float(sum(((np.isin(rec.state, ok)) * count / max(count.sum(), 1)).sum() for rec, c, count in N) / tot) if tot > 0 else np.nan
        out['match_states'] = ok
    else: out.update(match_K=np.nan, match_N=np.nan, match_support=0.0, match_states=[])
    # B regression on K, predict N inside K's range
    cols = [k for k in BEH if all(r.has_whisk or k != 'whisk' for r, _, _ in K + N)]
    if all(r.has_beh for r, _, _ in K + N) and len(cols) >= 3:
        rows, ys, ws = [], [], []
        for rec, c, count in K:
            m = np.all([np.isfinite(rec.beh[k]) for k in cols], 0) & (count > 0)
            if m.sum() == 0: continue
            rows.append(np.stack([rec.beh[k][m] for k in cols], 1)); ys.append(c[m]); ws.append(count[m] / count[m].sum())
        if rows:
            Xk = np.vstack(rows); yk = np.concatenate(ys); wk = np.concatenate(ws)
            lo, hi = np.percentile(Xk, 1, 0), np.percentile(Xk, 99, 0)
            if len(yk) >= 3 * (len(cols) + 1):
                A = np.c_[np.ones(len(Xk)), Xk]; sw = np.sqrt(wk)
                beta = np.linalg.lstsq(A * sw[:, None], yk * sw, rcond=None)[0]
                num_p = num_o = den = 0.0; inside_w = tot_w = 0.0
                for rec, c, count in N:
                    m = np.all([np.isfinite(rec.beh[k]) for k in cols], 0) & (count > 0)
                    if m.sum() == 0: continue
                    Xn = np.stack([rec.beh[k][m] for k in cols], 1); w = count[m] / count[m].sum()
                    ins = np.all((Xn >= lo) & (Xn <= hi), 1)
                    tot_w += 1.0; inside_w += (w * ins).sum()
                    if (w * ins).sum() <= 0: continue
                    pred = np.c_[np.ones(len(Xn)), Xn] @ beta
                    num_p += (w * ins * pred).sum() / (w * ins).sum(); num_o += (w * ins * c[m]).sum() / (w * ins).sum(); den += 1
                out['reg_K'] = num_p / den if den else np.nan; out['reg_N'] = num_o / den if den else np.nan
                out['reg_support'] = inside_w / tot_w if tot_w else 0.0
            else: out.update(reg_K=np.nan, reg_N=np.nan, reg_support=0.0)
        else: out.update(reg_K=np.nan, reg_N=np.nan, reg_support=0.0)
    else: out.update(reg_K=np.nan, reg_N=np.nan, reg_support=0.0)
    return out


def ratio(a, b):
    return sq(a) / sq(b) if np.isfinite(a) and np.isfinite(b) and b > 0 and a > 0 else np.nan


def contrast(K_recs, N_recs, n_boot=N_BOOT, seed=0):
    """raw, matched and regression ratio (no spout / spout) with 95 % intervals"""
    rng = np.random.default_rng(seed)
    unit = lambda R: [(r, r.c0, np.ones(r.nw)) for r in R]
    d = stats(unit(K_recs), unit(N_recs))
    keys = ('raw', 'rawb', 'match', 'reg'); B = {k: [] for k in keys}
    for _ in range(n_boot):
        K = [(r,) + r.draw(rng) for r in K_recs]; N = [(r,) + r.draw(rng) for r in N_recs]
        s = stats(K, N)
        B['raw'].append(ratio(s['raw_N'], s['raw_K'])); B['rawb'].append(ratio(s['rawb_N'], s['rawb_K'])); B['match'].append(ratio(s['match_N'], s['match_K'])); B['reg'].append(ratio(s['reg_N'], s['reg_K']))
    res = dict(K=[r.name for r in K_recs], N=[r.name for r in N_recs], K_b=[r.name for r in K_recs if r.has_beh], N_b=[r.name for r in N_recs if r.has_beh], n_win_K=int(sum(r.nw for r in K_recs)), n_win_N=int(sum(r.nw for r in N_recs)),
               act_K=sq(d['raw_K']), act_N=sq(d['raw_N']), support_match=d['match_support'], support_reg=d['reg_support'], states=[STATES[s] for s in d['match_states']])
    for k, (a, b) in dict(raw=('raw_N', 'raw_K'), rawb=('rawb_N', 'rawb_K'), match=('match_N', 'match_K'), reg=('reg_N', 'reg_K')).items():
        res[k] = ratio(d[a], d[b]); v = np.array(B[k], float)
        res[k + '_lo'], res[k + '_hi'] = (np.nanpercentile(v, [2.5, 97.5]) if np.isfinite(v).sum() > 0.5 * n_boot else (np.nan, np.nan))
        res[k + '_nboot_ok'] = int(np.isfinite(v).sum())
    # leave one recording out (raw)
    loo = []
    for r in K_recs + N_recs:
        K2 = [x for x in K_recs if x is not r]; N2 = [x for x in N_recs if x is not r]
        if K2 and N2: loo.append(ratio(group_cov(unit(N2)), group_cov(unit(K2))))
    res['raw_loo'] = (float(np.nanmin(loo)), float(np.nanmax(loo))) if loo else (np.nan, np.nan)
    return res


def verdict(r):
    lo, hi, v = r['raw_lo'], r['raw_hi'], r['raw']
    if not np.isfinite(v): return 'not computed'
    out = ['raw ratio %.2f [%.2f, %.2f]: %s' % (v, lo, hi, 'different' if not (lo <= 1 <= hi) else 'no difference shown')]
    same_set = r['K_b'] == r['K'] and r['N_b'] == r['N']
    vb, lob, hib = (v, lo, hi) if same_set else (r['rawb'], r['rawb_lo'], r['rawb_hi'])
    if not same_set and np.isfinite(vb):
        out.append('raw ratio on the recordings with behaviour (%s): %.2f [%.2f, %.2f]' % (' '.join(n[11:] for n in r['K_b'] + r['N_b']), vb, lob, hib))
    different = np.isfinite(vb) and not (lob <= 1 <= hib)
    for k, name in (('match', 'matched states'), ('reg', 'regression')):
        sup = r['support_' + k]
        if not np.isfinite(r[k]) or sup < SUPPORT_MIN: out.append('%s: not testable (support %.0f %%)' % (name, 100 * sup)); continue
        inc = r[k + '_lo'] <= 1 <= r[k + '_hi']
        same_side = different and not inc and ((r[k + '_lo'] > 1) == (lob > 1))
        word = ('behaviour explains it' if inc and different else 'no difference after adjustment' if inc else 'behaviour does NOT explain it' if same_side else 'opposite side after adjustment')
        out.append('%s %.2f [%.2f, %.2f], support %.0f %%: %s' % (name, r[k], r[k + '_lo'], r[k + '_hi'], 100 * sup, word))
    return '; '.join(out)


# ------------------------------------------------------------------------------------------------ the contrasts
def no_spout(R): return [r for r in R if r.cond in ('passive', 'visual')]
def spout(R): return [r for r in R if r.cond == 'task']


def build_contrasts(recs):
    allr = list(recs.values()); out = []
    days = sorted({r.date for r in allr})
    for d in days:
        K = spout([r for r in allr if r.date == d]); N = no_spout([r for r in allr if r.date == d])
        if K and N: out.append(('same day', '20%s-%s-%s' % (d[:2], d[2:4], d[4:]), K, N))
    for reg in ('early', 'late'):
        K = spout([r for r in allr if r.regime == reg]); N = no_spout([r for r in allr if r.regime == reg])
        if K and N: out.append(('regime', reg, K, N))
    # square-only: passive square against task (same visual stimulus)
    for reg in ('early', 'late'):
        K = spout([r for r in allr if r.regime == reg]); N = [r for r in allr if r.regime == reg and r.cond == 'passive']
        if K and N: out.append(('passive square only', reg, K, N))
    return out


SETTINGS = [   # (key, fibre set, time, recordings, what it is)
    ('top8_free', 'top', 'free', ('task', 'passive', 'visual'), 'PRIMARY: best 8 fibres, stimulus-free time, all no-spout recordings'),
    ('all_free', 'all', 'free', ('task', 'passive', 'visual'), 'every fibre, stimulus-free time'),
    ('top8_alltime', 'top', 'all', ('task', 'passive'), 'best 8 fibres, all usable time incl. squares / rewards / licks (task + passive square only)'),
    ('all_alltime', 'all', 'all', ('task', 'passive'), 'every fibre, all usable time (task + passive square only)'),
]


def run_setting(key, variant, mode, conds, desc, n_boot=N_BOOT, verbose=True):
    recs = {n: r for n, r in load_recs(10.0, mode, variant).items() if r.cond in conds}
    res = []
    if verbose: print('\n' + '=' * 110 + '\n%s  (%s)\n' % (key, desc) + '=' * 110)
    for kind, label, K, N in build_contrasts(recs):
        r = contrast(K, N, n_boot=n_boot); r.update(kind=kind, label=label, setting=key); res.append(r)
        if verbose:
            print('\n[%s] %s   spout: %s | no spout: %s' % (kind, label, ' '.join(n[11:] for n in r['K']), ' '.join(n[11:] for n in r['N'])))
            print('   windows %d / %d, activity %.2f vs %.2f %%   leave-one-recording-out raw ratio %.2f - %.2f' % (r['n_win_K'], r['n_win_N'], r['act_K'], r['act_N'], *r['raw_loo']))
            print('   ' + verdict(r), flush=True)
    return recs, res


def write_csv(res, path):
    with open(path, 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f); w.writerow(['setting', 'kind', 'label', 'spout_recordings', 'no_spout_recordings', 'windows_spout', 'windows_no_spout', 'activity_spout_pct', 'activity_no_spout_pct',
                                       'raw_ratio', 'raw_lo', 'raw_hi', 'raw_loo_min', 'raw_loo_max', 'raw_with_behaviour_ratio', 'rawb_lo', 'rawb_hi', 'match_ratio', 'match_lo', 'match_hi', 'match_support', 'match_states',
                                       'reg_ratio', 'reg_lo', 'reg_hi', 'reg_support', 'verdict'])
        for r in res:
            w.writerow([r['setting'], r['kind'], r['label'], ' '.join(n[6:] for n in r['K']), ' '.join(n[6:] for n in r['N']), r['n_win_K'], r['n_win_N'], '%.3f' % r['act_K'], '%.3f' % r['act_N'],
                        *['%.3f' % r[k] for k in ('raw', 'raw_lo', 'raw_hi')], '%.3f' % r['raw_loo'][0], '%.3f' % r['raw_loo'][1], *['%.3f' % r[k] for k in ('rawb', 'rawb_lo', 'rawb_hi')], *['%.3f' % r[k] for k in ('match', 'match_lo', 'match_hi', 'support_match')],
                        '/'.join(r['states']), *['%.3f' % r[k] for k in ('reg', 'reg_lo', 'reg_hi', 'support_reg')], verdict(r)])


if __name__ == '__main__':
    allres = []
    for key, variant, mode, conds, desc in SETTINGS:
        recs, res = run_setting(key, variant, mode, conds, desc); allres += res
        if key == 'top8_free':
            print('\nrecordings with >= %d windows: %d' % (MIN_WIN, len(recs)))
            for n, r in recs.items(): print('  %-18s %-8s %-6s %4d windows  %2d fibres  behaviour %s' % (n[6:], r.cond, r.regime, r.nw, r.nf, 'yes' if r.has_beh else 'NO'))
    pickle.dump(allres, open(os.path.join(OUT, 'compare.pkl'), 'wb'))
    write_csv(allres, os.path.join(OUT, 'contrasts.csv'))
    print('\nwritten', os.path.join(OUT, 'contrasts.csv'))
