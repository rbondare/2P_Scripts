"""Is the population response clearer when only the better ROIs are averaged?  (axon analysis/roi_selection)

    matlab -batch export_roi_selection                      first: traces and events of every pool = yes recording
    miniforge3\\envs\\suite2p_venv\\python.exe roi_selection_test.py

ROI sets
    all       every accepted ROI
    signal    the V4 'signal-like' rule (the current default)
    top50     the best half by cross-frame SNR (brightness_qc/rank_signal.py)
    top25     the best quarter
Select and measure on different data: the recording is cut into alternating minutes.  An event in an odd minute is averaged over the ROIs chosen from the
even minutes, and the reverse.  The same holds for 'signal'.
Per recording and event:  response = mean (response window - baseline window) of the population dF/F, V4 windows;
                          detectability z = (response - mean of shifted onsets) / SD of shifted onsets (1000 shifts, V4 recipes).
Random control: 200 random ROI sets of the same size as top50 / top25, scored in the same way.
Output in axon analysis\\plots\\roi_selection\\ : roi_selection.png / .pdf, roi_selection.csv, roi_selection_recordings.csv
Reads the notes.csv pool column and 2P_cache\\roi_selection; changes nothing in V4 or on Z:.
"""
import os, sys, csv
import numpy as np
import h5py

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'brightness_qc'))
import rank_signal as rk

import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

CACHE = r'C:\Users\rbondarenko\2P_cache\roi_selection'
NOTES = r'Z:\Group Members\Rima\Recordings_DB\notes.csv'
OUT = os.path.join(os.path.dirname(HERE), 'plots', 'roi_selection')
N_SHIFT, N_RAND, MIN_SIG, MIN_EVENTS = 1000, 200, 3, 3
SETS = ['all', 'signal', 'top50', 'top25']
LABEL = {'all': 'all accepted', 'signal': 'signal-like (now)', 'top50': 'top 50 %', 'top25': 'top 25 %'}
SETCOL = {'all': '#9a9a96', 'signal': '#1b1b1a', 'top50': '#6da7e8', 'top25': '#1552a0'}
MOUSE = {'RB22': '#c2571a', 'RB23': '#2f8f5b', 'RB24': '#2a78d6'}
# event: title, window shown, baseline, response, kind of null, expected to respond
EVENTS = {'flash': ('Flash', (-2, 6), (-1, 0), (0, 2), 'block', True),
          'loom_expand': ('Expanding loom', (-3, 10), (-2, 0), (0, 4), 'block', True),
          'pupil': ('Pupil dilation', (-3, 5), (-3, -2), (0, 2), 'common', True),
          'start': ('Movement / licking start', (-3, 8), (-3, -1), (0, 2), 'common', True),
          'bar': ('Moving bar', (-2, 8), (-1, 0), (0.5, 4), 'block', False),
          'square': ('Task square', (-5, 12), (-3, -0.5), (0, 3), 'block', False)}
LICK = ((-3, 8), (-3, -0.5), (0, 3))          # licking starts of the task recordings (V4 lick windows)


# ------------------------------------------------------------------------------------------------ reading
def load(session):
    f = os.path.join(CACHE, session + '.mat')
    with h5py.File(f, 'r') as h:
        s = lambda k: ''.join(chr(c) for c in h[k][()].ravel())
        a = lambda k: np.atleast_1d(np.array(h[k][()], float).squeeze()) if 'MATLAB_empty' not in h[k].attrs else np.zeros(0)
        n = h['sig'].size
        E = dict(session=session, short=s('short'), mouse=session.replace('Animal', '').split('_')[0], is_task=bool(a('is_task')[0]), fs=a('fs')[0], tca=a('tca'),
                 e0=a('e0')[0], dt=a('dt')[0], hp_s=a('hp_s')[0], sig=a('sig') > 0, ev_t=a('ev_t'), ev_blk=a('ev_blk'), ev_kind=s('ev_kind').split(','),
                 shift=a('shift'), bleb=a('bleb_pop'))
        fix = lambda x: x.T if x.shape[1] == n else x                       # MATLAB stores column-major
        E['dff'] = fix(np.array(h['dff'], float))
        E['fc'] = fix(np.array(h['fc'], float))
        E['sig_part'] = np.array(h['sig_part'], bool).reshape(2, n).T
        sp = np.array(h['spans'], float); E['spans'] = sp.T if sp.shape[0] == 2 else sp
    E['ev_kind'] = np.array(E['ev_kind'][:len(E['ev_t'])])
    return E


def pool_sessions():
    with open(NOTES, newline='', encoding='utf-8-sig', errors='replace') as f:
        return sorted(r['session'] for r in csv.DictReader(f) if (r.get('pool') or '').strip().lower() == 'yes')


# ------------------------------------------------------------------------------------------------ ROI sets
def quality(E):
    """cross-frame SNR of every ROI from the even and from the odd minutes: [ROI x 2]"""
    q = np.zeros((len(E['fc']), 2))
    for i, x in enumerate(E['fc']):
        e = rk.roi_events(x, E['fs'])
        for p in (0, 1): q[i, p] = np.nan_to_num(rk.height(rk.mean_shape(e, 'held', p), e['t']))
    return q


def weights(mask):
    return mask / mask.sum()


def top(q, frac):
    k = max(MIN_SIG, int(np.ceil(frac * len(q))))
    m = np.zeros(len(q), bool); m[np.argsort(-q, kind='stable')[:k]] = True
    return m


def roi_sets(E, q):
    """name -> [ROI x 2] weights; column p is used for events in minutes of parity p and comes from the OTHER minutes"""
    n = len(q); out = {}
    for name in SETS:
        W = np.zeros((n, 2))
        for p in (0, 1):
            o = 1 - p
            if name == 'all': m = np.ones(n, bool)
            elif name == 'signal':
                m = E['sig_part'][:, o]
                if m.sum() < MIN_SIG: m = np.ones(n, bool)
            else: m = top(q[:, o], 0.5 if name == 'top50' else 0.25)
            W[:, p] = weights(m)
        out[name] = W
    return out


# ------------------------------------------------------------------------------------------------ responses
def gauss_hp(X, sigma):
    """X minus its NaN-aware Gaussian smooth (v4_num nsmooth)"""
    from scipy.ndimage import gaussian_filter1d
    g = lambda a: gaussian_filter1d(a, sigma, axis=1, mode='nearest', truncate=4.0)
    f = np.isfinite(X); num, den = g(np.where(f, X, 0.0)), g(f.astype(float))
    return X - np.where(den >= 0.05, num / np.maximum(den, 1e-12), np.nan)


def window_means(cs, cn, e0, dt, on, w):
    """per-ROI mean over [on + w0, on + w1] from the cumulative sum (as v4_stim shift_test): (len(on), nROI), NaN outside the recording"""
    nb = cs.shape[0] - 1
    i1 = np.floor((on + w[0] - e0) / dt).astype(int); i2 = np.floor((on + w[1] - e0) / dt).astype(int) + 1
    good = (i1 >= 0) & (i2 <= nb) & (i2 > i1)
    i1, i2 = np.clip(i1, 0, nb), np.clip(i2, 0, nb)
    c = cn[i2] - cn[i1]
    m = np.where(c > 0, (cs[i2] - cs[i1]) / np.maximum(c, 1), np.nan)
    m[~good] = np.nan
    return m


def take(X, idx, ks):
    """X (ROI x time) at idx + ks: (events, lags, ROI), NaN outside"""
    ii = idx[:, None] + ks[None, :]
    ok = (ii >= 0) & (ii < X.shape[1])
    V = X.T[np.clip(ii, 0, X.shape[1] - 1)]
    V[~ok] = np.nan
    return V


def one_event(E, key, rng):
    """-> dict with, for each fold p, the per-ROI sum over events of the response for the real (row 0) and the shifted onsets, and the event-locked traces"""
    title, win, base, resp, null, _ = EVENTS[key]
    if key == 'start' and E['is_task']: win, base, resp = LICK
    m = E['ev_kind'] == key
    on, blk = E['ev_t'][m], E['ev_blk'][m]
    dt, e0, nb = E['dt'], E['e0'], E['dff'].shape[1]
    stim = null == 'block'
    X = gauss_hp(E['dff'], E['hp_s'] / dt) if stim else E['dff']                 # stimuli: 30 s high-pass, as v4_stim
    ks = np.arange(int(round(win[0] / dt)), int(round(win[1] / dt)) + 1); lags = ks * dt
    bm = (lags >= base[0] - 1e-6) & (lags <= base[1] + 1e-6); rm = (lags >= resp[0] - 1e-6) & (lags <= resp[1] + 1e-6)
    idx = np.floor((on - e0) / dt).astype(int)
    keep = (idx >= 0) & (idx < nb)
    on, blk, idx = on[keep], blk[keep], idx[keep]
    if len(on) < MIN_EVENTS: return None
    V = take(X, idx, ks)
    keep = (np.isfinite(V[:, :, 0]).mean(1) >= 0.8) & np.isfinite(V[:, bm, 0]).any(1)
    on, blk, idx, V = on[keep], blk[keep], idx[keep], V[keep]
    if len(on) < MIN_EVENTS: return None
    fold = (np.floor((on - E['tca'][0]) / 60).astype(int)) % 2
    nroi = len(X)
    S = np.zeros((2, N_SHIFT + 1, nroi)); N = np.zeros((2, N_SHIFT + 1))

    if stim:
        f = np.isfinite(X.T)
        cs = np.vstack([np.zeros(nroi), np.cumsum(np.where(f, X.T, 0), 0)]); cn = np.vstack([np.zeros(nroi), np.cumsum(f, 0)])
        spans = E['spans'][blk.astype(int) - 1]
        dur = spans[:, 1] - spans[:, 0]
        u, g = np.unique(blk, return_inverse=True)
        def amps(o): return window_means(cs, cn, e0, dt, o, resp) - window_means(cs, cn, e0, dt, o, base)
        def onsets(j):
            if j == 0: return on
            d = (0.2 + 0.6 * rng.random(len(u)))[g] * dur
            return spans[:, 0] + np.mod(on - spans[:, 0] + d, dur)
        resp_of = lambda j: amps(onsets(j))
    else:
        s0 = int(round(60 / dt))
        if nb <= 2 * s0 + 1: s0 = nb // 4
        sh = np.r_[0, rng.integers(s0, nb - s0 + 1, N_SHIFT)]
        def resp_of(j):
            W = take(X, np.mod(idx + sh[j], nb), ks)
            with np.errstate(invalid='ignore'):
                return nanmean0(W[:, rm]) - nanmean0(W[:, bm])
    for j in range(N_SHIFT + 1):
        A = resp_of(j)                                                           # events x ROI
        ok = np.isfinite(A[:, 0])
        for p in (0, 1):
            sel = ok & (fold == p)
            S[p, j] = A[sel].sum(0); N[p, j] = sel.sum()
    traces = [np.nansum((V - np.nanmean(V[:, bm], 1, keepdims=True))[fold == p], 0) for p in (0, 1)]   # lags x ROI, summed over events
    return dict(S=S, n=N.sum(0), traces=traces, n_events=len(on), lags=lags)


def nanmean0(W):
    """NaN-aware mean over axis 1 without the all-NaN warning"""
    f = np.isfinite(W); c = f.sum(1)
    return np.where(c > 0, np.where(f, W, 0).sum(1) / np.maximum(c, 1), np.nan)


def score(R, W):
    """R from one_event, W [ROI x 2] or [ROI x 2 x draws] -> response, z (arrays over draws)"""
    if W.ndim == 2: W = W[:, :, None]
    tot = sum(R['S'][p] @ W[:, p] for p in (0, 1)) / R['n'][:, None]             # (1 + shifts) x draws
    obs, nul = tot[0], tot[1:]
    nul = nul[np.isfinite(nul[:, 0])]
    return obs, (obs - nul.mean(0)) / nul.std(0, ddof=1), obs - nul.mean(0)


def random_sets(n, W, rng):
    out = np.zeros((n, 2, N_RAND))
    for p in (0, 1):
        k = int((W[:, p] > 0).sum())
        for d in range(N_RAND):
            out[rng.permutation(n)[:k], p, d] = 1.0 / k
    return out


def motion_r(E, sets):
    """|r| of each set's population trace with the brain shift and with the control blebs (30 s high-pass), None where not available"""
    dt = E['dt']; X = gauss_hp(E['dff'], E['hp_s'] / dt)
    fold = (np.floor((E['e0'] + dt * (np.arange(X.shape[1]) + 0.5) - E['tca'][0]) / 60).astype(int)) % 2
    out = {}
    for name, W in sets.items():
        Xz = np.where(np.isfinite(X), X, 0.0)
        pop = np.where(fold == 0, W[:, 0] @ Xz, W[:, 1] @ Xz)
        pop[~np.isfinite(X).all(0)] = np.nan
        r = {}
        for what in ('shift', 'bleb'):
            y = E[what]
            if len(y) != len(pop): r[what] = np.nan; continue
            ok = np.isfinite(y) & np.isfinite(pop)
            y = gauss_hp(np.where(ok, y, np.nanmedian(y))[None], E['hp_s'] / dt)[0]
            r[what] = float(np.corrcoef(pop[ok], y[ok])[0, 1])
        out[name] = r
    return out


# ------------------------------------------------------------------------------------------------ run
def run():
    os.makedirs(OUT, exist_ok=True)
    rows, rec, traces = [], [], {}
    for session in pool_sessions():
        E = load(session)
        rng = np.random.default_rng(3)
        q = quality(E); sets = roi_sets(E, q); mot = motion_r(E, sets)
        agree = np.mean([np.mean((sets['signal'][:, p] > 0) == E['sig']) for p in (0, 1)])
        for name in SETS:
            rec.append(dict(session=E['short'], mouse=E['mouse'], roi_set=name, n_roi=int(len(q)), n_used=float(np.mean((sets[name] > 0).sum(0))),
                            r_brain_shift=mot[name]['shift'], r_blebs=mot[name]['bleb'], signal_rule_agrees_with_V4=agree))
        for key in EVENTS:
            R = one_event(E, key, rng)
            if R is None: continue
            rnd = {k: score(R, random_sets(len(q), sets[k], rng))[1] for k in ('top50', 'top25')}
            lick = key == 'start' and E['is_task']
            for name in SETS:
                obs, z, above = score(R, sets[name])
                beats = float(np.mean(rnd[name] < z[0])) if name in rnd else np.nan
                rows.append(dict(session=E['short'], mouse=E['mouse'], event=key, roi_set=name, n_events=R['n_events'], response=float(obs[0]),
                                 response_minus_chance=float(above[0]), z=float(z[0]), share_of_random_sets_below=beats, licking=lick))
                tr = sum(R['traces'][p] @ sets[name][:, p] for p in (0, 1)) / R['n_events']
                lags = np.round(R['lags'], 3)
                common = np.round(np.arange(int(round(EVENTS[key][1][0] / E['dt'])), int(round(EVENTS[key][1][1] / E['dt'])) + 1) * E['dt'], 3)
                full = np.full(len(common), np.nan)
                _, i, j = np.intersect1d(common, lags, return_indices=True); full[i] = tr[j]
                traces.setdefault((key, name), []).append((common, full))
        print('%-22s %3d ROIs  used: %s' % (E['short'], len(q), '  '.join('%s %.0f' % (n, (sets[n] > 0).sum(0).mean()) for n in SETS)), flush=True)
    for fn, data in (('roi_selection.csv', rows), ('roi_selection_recordings.csv', rec)):
        with open(os.path.join(OUT, fn), 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(data[0])); w.writeheader(); w.writerows(data)
    summary(rows, rec)
    figure(rows, traces)


def table(rows):
    T = {}
    for r in rows: T.setdefault((r['event'], r['session']), {})[r['roi_set']] = r
    return T


def summary(rows, rec):
    T = table(rows)
    print('\nevent                     rec  | mean response dF/F (all, signal, top50, top25)  | median z                  | top50 / top25 beat 95% of random')
    for key in EVENTS:
        K = [v for (e, s), v in T.items() if e == key]
        if not K: continue
        print('%-25s %3d  | %s | %s | %d, %d' % (EVENTS[key][0], len(K), ' '.join('%+.3f' % np.mean([v[n]['response'] for v in K]) for n in SETS),
              ' '.join('%+.2f' % np.median([v[n]['z'] for v in K]) for n in SETS),
              sum(v['top50']['share_of_random_sets_below'] >= 0.95 for v in K), sum(v['top25']['share_of_random_sets_below'] >= 0.95 for v in K)))
    for expect in (True, False):
        K = [(s, v) for (e, s), v in T.items() if EVENTS[e][5] == expect]
        print('\n%s events (%d recording x event)' % ('expected-response' if expect else 'control (bar, square)', len(K)))
        for name in SETS:
            d = np.array([v[name]['z'] - v['signal']['z'] for s, v in K])
            per_rec = {}
            for (s, v), x in zip(K, d): per_rec.setdefault(s, []).append(x)
            pr = np.array([np.median(x) for x in per_rec.values()])
            print('   %-18s median z %+.2f | minus signal-like %+.2f | better in %d/%d pairs, %d/%d recordings | z > 2 in %d' % (
                LABEL[name], np.median([v[name]['z'] for s, v in K]), np.median(d), (d > 0).sum(), len(d), (pr > 0).sum(), len(pr), sum(v[name]['z'] > 2 for s, v in K)))
    print('\nmotion (median over recordings of r with the population trace)')
    for name in SETS:
        R = [r for r in rec if r['roi_set'] == name]
        for what in ('r_brain_shift', 'r_blebs'):
            x = np.array([r[what] for r in R], float); x = x[np.isfinite(x)]
            print('   %-18s %-14s %+.3f  median |r| %.3f  (%d recordings)' % (LABEL[name], what, np.median(x), np.median(np.abs(x)), len(x)))
    print('cross-fitted signal-like set agrees with the V4 set on %.0f %% of ROIs (mean over recordings)' % (100 * np.mean([r['signal_rule_agrees_with_V4'] for r in rec])))


def figure(rows, traces):
    T = table(rows)
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False})
    fig = plt.figure(figsize=(15, 13.5))
    gs = fig.add_gridspec(3, 3, height_ratios=[1, 1, 1.45], hspace=0.55, wspace=0.28, left=0.06, right=0.98, top=0.915, bottom=0.075)
    for i, key in enumerate(EVENTS):
        ax = fig.add_subplot(gs[i // 3, i % 3])
        title, win, base, resp, _, expect = EVENTS[key]
        K = [v for (e, s), v in T.items() if e == key]
        ax.axvline(0, color='#c9c9c4', lw=0.8); ax.axhline(0, color='#c9c9c4', lw=0.8)
        for name in SETS:
            if (key, name) not in traces: continue
            t = traces[(key, name)][0][0]
            M = np.array([x for _, x in traces[(key, name)]])
            ax.plot(t, nanmean0(M.T), color=SETCOL[name], lw=1.7, label=LABEL[name])
        m = {n: np.mean([v[n]['response'] for v in K]) for n in SETS}
        if expect and m['signal'] > 0:
            head = 'top 25 %% response is %.1f x signal-like, all is %.1f x' % (m['top25'] / m['signal'], m['all'] / m['signal'])
        else:
            n_pos = {n: sum(v[n]['z'] > 2 for v in K) for n in SETS}
            head = 'control: z > 2 in %d / %d / %d / %d of %d' % (*[n_pos[n] for n in SETS], len(K))
        ax.set_title('%s (%d rec.)\n%s' % (title, len(K), head), fontsize=10.5, loc='left')
        ax.set_xlabel('s from onset')
        if i % 3 == 0: ax.set_ylabel('population dF/F')
        if i == 0: ax.legend(frameon=False, fontsize=9)
    for i, name in enumerate(['all', 'top50', 'top25']):
        ax = fig.add_subplot(gs[2, i])
        x = np.array([v['signal']['z'] for v in T.values()]); y = np.array([v[name]['z'] for v in T.values()])
        lo, hi = np.floor(min(x.min(), y.min())) - 0.5, np.ceil(max(x.max(), y.max())) + 0.5
        ax.plot([lo, hi], [lo, hi], color='#9a9a96', lw=0.9)
        ax.axvline(2, color='#d8d8d3', lw=0.8, ls=':'); ax.axhline(2, color='#d8d8d3', lw=0.8, ls=':')
        for (e, s), v in T.items():
            c = MOUSE[s.split()[0].split('_')[0]]
            ax.plot(v['signal']['z'], v[name]['z'], 'o', ms=5.5, mfc=c if EVENTS[e][5] else 'none', mec=c, mew=1.1, alpha=0.8)
        d = np.array([v[name]['z'] - v['signal']['z'] for (e, s), v in T.items() if EVENTS[e][5]])
        head = 'Is %s clearer than signal-like?\n%d of %d pairs higher, median change %+.2f' % (LABEL[name], (d > 0).sum(), len(d), np.median(d))
        if name != 'all':
            K = [v for (e, s), v in T.items() if EVENTS[e][5]]
            head += '\nbeats 95 %% of random same-size sets: %d of %d' % (sum(v[name]['share_of_random_sets_below'] >= 0.95 for v in K), len(K))
        ax.set_title(head, fontsize=10.5, loc='left')
        ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_aspect('equal')
        ax.set_xlabel('z, signal-like (now)'); ax.set_ylabel('z, %s' % LABEL[name])
    for mouse, c in MOUSE.items(): fig.axes[-3].plot([], [], 'o', color=c, label=mouse)
    fig.axes[-3].plot([], [], 'o', mfc='none', mec='#555', label='control (bar, square)')
    fig.axes[-3].legend(frameon=False, fontsize=9, loc='upper left')
    fig.suptitle('Does averaging only the better ROIs help?  %d pool = yes recordings; ROIs chosen on other minutes than the events measured'
                 % len({s for _, s in T}), x=0.06, ha='left', fontsize=13)
    fig.text(0.06, 0.012, 'Traces: mean over recordings of each recording\'s event average (baseline subtracted).  z = (response - mean of shifted onsets) / their SD.  '
             '\nScatter: one dot per recording x event; above the line = clearer than the current rule; counts in the scatter titles use the expected-response events only.', fontsize=8.5, color='#555')
    for ext in ('png', 'pdf'): fig.savefig(os.path.join(OUT, 'roi_selection.' + ext), dpi=140)
    plt.close(fig)
    print('\nwritten', os.path.join(OUT, 'roi_selection.png'))


if __name__ == '__main__':
    run()
