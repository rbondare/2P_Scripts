"""Why do brief pauses not lower the axon signal on 11-06 and 11-11?  (axon analysis/state_by_field)

    miniforge3\\python.exe -B pauses_look.py            (after within.py)
For every brief pause (within.pauses: >= 4 s running, then >= 2 s not) four things, those two dates against all other days:
  was it a real pause?   ball speed (independent of the video that found the pause), paw motion, how long it lasted
  did the face stop?     face motion
  did the pupil shrink?  pupil area (read 1 s later than the others: the pupil is slow)
  did the axons drop?    the within.py measure
and, per recording: did the axons follow the pupil / face AT ALL that day?  (correlation of 1 s bins with slow drift removed, against circular shifts)
READING (written before running): pauses as real on those days but face and pupil unchanged = the mouse stayed aroused through them.  Pupil shrinks but the
axons do not = the axons had come apart from the mouse.  Axons unrelated to pupil and face all day = no usable link that day (state or imaging).
ADDED AFTER THE FIRST RUN, because two things could produce the same picture: pauses on those dates are much shorter (so: the same numbers for short pauses
of 2-5 s only), and a mouse that hardly ever stops offers little to correlate with (so: the correlations again from running seconds only, on every day).
Output  plots/state_by_field/pauses/  pauses.png  pauses.csv  results.txt.   Z: is only read.
"""
import os, sys, csv, pickle
import numpy as np
from scipy import ndimage as ndi
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sbf
import running as RUN
import within as W
import ball_check as BC
import brightness_qc as bq

OUT = os.path.join(sbf.OUT, 'pauses'); os.makedirs(OUT, exist_ok=True)
SAVED = os.path.join(sbf.CACHE, 'pauses_look.pkl')
ODD = ('261106', '261111')
G = np.arange(-6.0, 8.0, 0.2) + 0.1
BEH_POST = {'paw': W.P_POST, 'ball': W.P_POST, 'face': W.P_POST, 'pupil': (1.5, 4.0)}
LAGS = np.arange(-2, 4)                      # s, positive = pupil / face after the axons


def odd(name): return name.split('_')[1] in ODD


def event_matrix(sig, tc, t_ev, window, percent=False):
    """events x G: change from the P_PRE window (percent of it if asked), and the step in `window`; NaN where more than a third of the samples are missing"""
    rows = np.full((len(t_ev), len(G)), np.nan); step = np.full(len(t_ev), np.nan)
    for e, t in enumerate(t_ev):
        b = sig[np.searchsorted(tc, t + W.P_PRE[0]):np.searchsorted(tc, t + W.P_PRE[1])]
        a = sig[np.searchsorted(tc, t + window[0]):np.searchsorted(tc, t + window[1])]
        if len(b) < 10 or np.mean(np.isfinite(b)) < 0.67: continue
        base = np.nanmean(b); scale = 100.0 / base if percent else 1.0
        e_ = np.searchsorted(tc, t + np.r_[G - 0.1, G[-1] + 0.1])
        for k in range(len(G)):
            v = sig[e_[k]:e_[k + 1]]
            if len(v) and np.isfinite(v).any(): rows[e, k] = (np.nanmean(v) - base) * scale
        if len(a) and np.mean(np.isfinite(a)) >= 0.67: step[e] = (np.nanmean(a) - base) * scale
    return rows, step


def link(x, y, rng, n=500):
    """best correlation over LAGS of two 1-s series, and the 97.5 % point of the same after circular shifts of >= 60 s"""
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 200: return np.nan, np.nan, np.nan
    x = np.where(ok, x - x[ok].mean(), 0.0); y = np.where(ok, y - y[ok].mean(), 0.0)
    x /= np.sqrt((x ** 2).sum()) + 1e-12; y /= np.sqrt((y ** 2).sum()) + 1e-12
    r = lambda a: np.array([np.dot(a, np.roll(y, -k)) for k in LAGS])
    got = r(x); best = int(np.argmax(np.abs(got)))
    null = [np.max(np.abs(r(np.roll(x, int(rng.integers(60, len(x) - 60)))))) for _ in range(n)]
    return float(got[best]), float(np.percentile(null, 95)), float(LAGS[best])


def slow_removed(v, step=1.0):
    ok = np.isfinite(v)
    if ok.sum() < 200: return np.full(len(v), np.nan)
    f = np.where(ok, v, np.interp(np.arange(len(v)), np.flatnonzero(ok), v[ok]))
    return np.where(ok, f - bq.running_pct(f, 1.0 / step, 150.0, 50), np.nan)


def bins(sig, tc, n):
    e = np.searchsorted(tc, np.arange(n + 1, dtype=float)); out = np.full(n, np.nan)
    for i in range(n):
        v = sig[e[i]:e[i + 1]]
        if len(v) and np.isfinite(v).mean() > 0.5: out[i] = np.nanmean(v)
    return out


def analyse(name, rng):
    t0 = float(np.atleast_1d(sbf.xs_vars(name, ['tca'])['tca'])[0]); B = RUN.behaviour(name, t0)
    if RUN.excluded(name, B): return None
    R = W.load(name)
    if R['nf'] < W.MIN_FIB: return None
    tc = B['tc']; fps = 1.0 / np.median(np.diff(tc)); run = B['run']
    X = sbf.xs_vars(name, ['FacePadME', 'PupilArea', 'PupilBad'])
    face = np.log(np.maximum(np.asarray(X['FacePadME'], float), 1e-6)); face = ndi.gaussian_filter1d(np.nan_to_num(face, nan=np.nanmedian(face)), 0.2 * fps)
    pup = np.asarray(X.get('PupilArea', []), float); bad = np.asarray(X.get('PupilBad', []), float)
    pup = np.where((bad > 0) | (pup <= 0), np.nan, pup) if pup.size == tc.size and bad.size == tc.size else np.full(tc.size, np.nan)
    sp, cov = BC.ball_speed(name, tc, t0, fps)
    ball = None
    if sp is not None and cov.sum() > 60 * fps: ball = np.where(cov, sp / (np.percentile(sp[cov], 90) + 1e-9), np.nan)
    out = dict(name=name, run_pct=100 * float(run.mean()))
    t_ev = W.pauses(B, R['bad5'], R['t'][-1], run); out['n'] = len(t_ev)
    if len(t_ev) >= W.MIN_EV:
        ends = []
        for t in t_ev:
            i = np.searchsorted(tc, t); j = i + int(np.argmax(run[i:])) if run[i:].any() else len(tc) - 1
            ends.append(tc[j] - t)
        out['length'] = float(np.median(ends))
        short = t_ev[np.array(ends) <= 5.0]; out['n_short'] = len(short)
        if len(short) >= W.MIN_EV:
            for key, sig, pct in (('ball', ball, False), ('face', face, False), ('pupil', pup, True)):
                if sig is None: continue
                _, step = event_matrix(sig, tc, short, BEH_POST[key], pct)
                if np.isfinite(step).sum() >= W.MIN_EV: out['short_' + key] = float(np.nanmean(step))
            out['short_axon'] = float(np.nanmean(W.corrected(R, short, rng, window=W.P_POST, pre=W.P_PRE, n=300)[0]))
        for key, sig, pct in (('paw', B['paw'], False), ('ball', ball, False), ('face', face, False), ('pupil', pup, True)):
            if sig is None: continue
            M, step = event_matrix(sig, tc, t_ev, BEH_POST[key], pct)
            if np.isfinite(step).sum() >= W.MIN_EV: out[key] = float(np.nanmean(step)); out[key + '_course'] = np.nanmean(M, 0)
        St, null, drift = W.corrected(R, t_ev, rng, window=W.P_POST, pre=W.P_PRE, n=300)
        out['axon'] = float(np.nanmean(St))
        c = np.nanmean(W.around(R, t_ev, pre=W.P_PRE), (0, 1)) - drift * (W.TGRID - np.mean(W.P_PRE)) / (np.mean(W.P_POST) - np.mean(W.P_PRE))
        out['axon_course'] = c
    # did the axons follow anything that day?
    n = int(min(tc[-1], R['t'][-1])); axon = bins(np.nanmean(R['X'], 0), R['t'], n)
    w5 = np.minimum((np.arange(n) // 300).astype(int), len(R['bad5']) - 1); axon = np.where(R['bad5'][w5], np.nan, axon)
    inrun = ndi.binary_erosion(bins(run.astype(float), tc, n) >= 0.999, iterations=5)          # running seconds, >= 5 s from any stop
    out['run_seconds'] = int(inrun.sum())
    for key, sig in (('pupil', pup), ('face', face)):
        y = slow_removed(bins(sig, tc, n))
        out['r_' + key], out['r_%s_null' % key], out['r_%s_lag' % key] = link(axon, y, rng)
        out['rr_' + key], out['rr_%s_null' % key], _ = link(np.where(inrun, axon, np.nan), np.where(inrun, y, np.nan), rng)
    return out


def group_mean(res, names, key):
    M = [res[n][key + '_course'] for n in names if key + '_course' in res[n]]
    if not M: return None, None, 0
    M = np.array(M); return np.nanmean(M, 0), M, len(M)


def figure(res, path):
    names = sorted(res, key=lambda n: n.split('_')[-2:])
    A = [n for n in names if not odd(n) and res[n]['n'] >= W.MIN_EV]; Bn = [n for n in names if odd(n) and res[n]['n'] >= W.MIN_EV]
    cols = {'other': '#2f6f9f', 'odd': '#c9871a'}
    fig = plt.figure(figsize=(17, 11))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.25], left=0.055, right=0.99, top=0.84, bottom=0.07, hspace=0.55)
    top = gs[0].subgridspec(1, 4, wspace=0.27)

    def head(ax, title, sub_):
        ax.set_title(title, fontsize=11, fontweight='bold', loc='left', pad=21)
        ax.annotate(sub_, xy=(0, 1), xycoords='axes fraction', xytext=(0, 6), textcoords='offset points', fontsize=8.5, color='#666666')

    def mean_of(group, key): return float(np.mean([res[n][key] for n in group if key in res[n]]))

    part = lambda key: abs(mean_of(Bn, key)) / max(abs(mean_of(A, key)), 1e-9)          # their change as a share of the other days'
    answer = lambda key, same, less, none: same if part(key) >= 0.75 else less if part(key) >= 0.3 else none
    panels = [('ball', 'ball speed (1 = fast running)', answer('ball', 'Real pauses: the ball slowed as much', 'The ball slowed less', 'The ball hardly slowed')),
              ('face', 'face motion, change (ln)', answer('face', 'The face stopped as much', 'The face slowed only about half as much', 'The face hardly slowed')),
              ('pupil', 'pupil area, change (%)', answer('pupil', 'The pupil shrank as much', 'The pupil shrank less', 'The pupil barely shrank')),
              ('axon', 'axon signal, change (% brightness)', answer('axon', 'The axons dropped as much', 'The axons dropped less', 'The axons did not drop'))]
    for i, (key, ylab, title) in enumerate(panels):
        ax = fig.add_subplot(top[i]); x = W.TGRID if key == 'axon' else G
        for group, col, lab in ((A, cols['other'], 'other days'), (Bn, cols['odd'], '11-06 and 11-11')):
            mean, M, k = group_mean(res, group, key)
            if mean is None: continue
            se = np.nanstd(M, 0, ddof=1) / np.sqrt(k) if k > 1 else 0 * mean
            ax.fill_between(x, mean - se, mean + se, color=col, alpha=0.18, lw=0); ax.plot(x, mean, color=col, lw=2.2, label='%s (%d)' % (lab, k))
        ax.axvline(0, color='#666666', lw=0.8); ax.axhline(0, color='#bbbbbb', lw=0.8); ax.set_xlim(-6, 8); ax.set_ylabel(ylab, fontsize=8.5, color='#666666')
        ax.set_xlabel('seconds from the start of the pause', fontsize=8.5, color='#666666'); ax.tick_params(labelsize=8, colors='#666666'); [ax.spines[q].set_visible(False) for q in ('top', 'right')]
        unit = {'ball': '', 'face': '', 'pupil': ' %', 'axon': ' %'}[key]
        head(ax, title, 'change: other days %+.2f%s,  11-06 / 11-11 %+.2f%s' % (mean_of(A, key), unit, mean_of(Bn, key), unit))
        if i == 0:
            ax.legend(loc='lower left', fontsize=8, frameon=False)
            ax.annotate('pause length: %.1f s other days, %.1f s on 11-06 / 11-11' % (mean_of(A, 'length'), mean_of(Bn, 'length')), xy=(0.02, 0.96), xycoords='axes fraction', fontsize=8, color='#666666', va='top')
    bot = gs[1].subgridspec(1, 2, wspace=0.12)
    first = None
    for i, key in enumerate(('pupil', 'face')):
        ax = fig.add_subplot(bot[i], sharey=first); first = first or ax
        for k, n in enumerate(names):
            col = cols['odd'] if odd(n) else cols['other']
            if np.isfinite(res[n]['r_' + key]): ax.plot(k, res[n]['r_' + key], '_', ms=13, color='#888888', mew=2.0, zorder=2)
            r, null = res[n]['rr_' + key], res[n]['rr_%s_null' % key]
            if not np.isfinite(r): ax.annotate('too little', xy=(k, -0.25), ha='center', fontsize=7, color='#999999', rotation=90); continue
            ax.fill_between([k - 0.38, k + 0.38], -null, null, color='#dddddd', lw=0, zorder=0)
            ax.plot(k, r, 'o', ms=8, color=col, mfc=col if abs(r) > null else 'white', mew=1.5, zorder=3)
        ax.axhline(0, color='#191919', lw=0.8); ax.set_xticks(range(len(names))); ax.set_xticklabels([sbf.label(n) for n in names], rotation=90, fontsize=8)
        ax.tick_params(labelsize=8, colors='#666666'); [ax.spines[q].set_visible(False) for q in ('top', 'right')]
        above = lambda group: sum(abs(res[n]['rr_' + key]) > res[n]['rr_%s_null' % key] for n in group if np.isfinite(res[n]['rr_' + key]))
        have = lambda group: sum(np.isfinite(res[n]['rr_' + key]) for n in group)
        d6 = [n for n in names if n.split('_')[1] == '261106']; d11 = [n for n in names if n.split('_')[1] == '261111']; o = [n for n in names if not odd(n)]
        head(ax, 'While running, do the axons still follow the %s?' % key, 'above chance: %d of %d other days, %d of %d on 11-06, %d of %d on 11-11     dash = whole recording' % (above(o), have(o), above(d6), have(d6), above(d11), have(d11)))
        if i == 0: ax.set_ylabel('correlation with the axons (1 s bins, slow drift removed)', fontsize=8.5, color='#666666')
    fig.suptitle('RB24: why does a short pause not lower the axons on 11-06 and 11-11?', fontsize=14, fontweight='bold', x=0.012, ha='left', y=0.965)
    fig.text(0.012, 0.912, 'Top: averages around every brief pause (at least 4 s of running, then at least 2 s without), mean of recordings +- s.e.m.   Bottom: one dot per recording, running seconds only (grey = chance, filled = above it).', fontsize=9.5, color='#666666')
    fig.savefig(path, dpi=110); plt.close(fig); print('written', path)


def main():
    lines = []

    def log(s): print(s, flush=True); lines.append(s)

    res = {}
    for name in RUN.recordings():
        rng = np.random.default_rng(int(name[-4:]) + 1)
        d = analyse(name, rng)
        if d is None: continue
        res[name] = d
        f = lambda k, s='%+.2f': s % d[k] if k in d and np.isfinite(d[k]) else '-'
        log('  %s  pauses %3d length %s s | paw %s ball %s face %s pupil %s %% axon %s | r axon-pupil %s (chance %s, lag %s)  axon-face %s (chance %s)' % (
            sbf.label(name), d['n'], f('length', '%.1f'), f('paw'), f('ball'), f('face'), f('pupil', '%+.1f'), f('axon', '%+.1f'), f('r_pupil'), f('r_pupil_null', '%.2f'), f('r_pupil_lag', '%.0f'), f('r_face'), f('r_face_null', '%.2f')))
    for label_, group in (('other days', [n for n in res if not odd(n)]), ('11-06 / 11-11', [n for n in res if odd(n)])):
        have = [n for n in group if res[n]['n'] >= W.MIN_EV]
        log('  %-14s %2d recordings with pauses: ' % (label_, len(have)) + '  '.join('%s %+.2f' % (k, np.mean([res[n][k] for n in have if k in res[n]])) for k in ('length', 'paw', 'ball', 'face', 'pupil', 'axon')))
        log('  %-14s median r with pupil %+.2f, with face %+.2f' % ('', np.nanmedian([res[n]['r_pupil'] for n in group]), np.nanmedian([res[n]['r_face'] for n in group])))
    log(''); log('SHORT PAUSES ONLY (2-5 s), mean over recordings:')
    for label_, group in (('other days', [n for n in res if not odd(n)]), ('11-06 / 11-11', [n for n in res if odd(n)])):
        have = [n for n in group if 'short_axon' in res[n]]
        log('  %-14s %2d recordings: ' % (label_, len(have)) + '  '.join('%s %+.2f' % (k, np.mean([res[n]['short_' + k] for n in have if 'short_' + k in res[n]])) for k in ('ball', 'face', 'pupil', 'axon')))
        for n in have: log('       %s  %2d short pauses  face %+.2f  pupil %s %%  axon %+.1f' % (sbf.label(n), res[n]['n_short'], res[n].get('short_face', np.nan), '%+.1f' % res[n]['short_pupil'] if 'short_pupil' in res[n] else '-', res[n]['short_axon']))
    log(''); log('RUNNING SECONDS ONLY: correlation of the axons with pupil / face')
    for n in sorted(res, key=lambda n: n.split('_')[-2:]):
        d = res[n]
        log('  %s  %5d s  pupil %s (chance %s)  face %s (chance %s)' % (sbf.label(n), d['run_seconds'], *['%+.2f' % d[k] if np.isfinite(d[k]) else '-' for k in ('rr_pupil', 'rr_pupil_null', 'rr_face', 'rr_face_null')]))
    for label_, group in (('other days', [n for n in res if not odd(n)]), ('11-06 / 11-11', [n for n in res if odd(n)])):
        log('  %-14s median pupil %+.2f  face %+.2f' % (label_, np.nanmedian([res[n]['rr_pupil'] for n in group]), np.nanmedian([res[n]['rr_face'] for n in group])))
    with open(os.path.join(OUT, 'pauses.csv'), 'w', newline='') as f_:
        w = csv.writer(f_); keys = ['n', 'run_pct', 'length', 'paw', 'ball', 'face', 'pupil', 'axon', 'r_pupil', 'r_pupil_null', 'r_face', 'r_face_null', 'n_short', 'short_face', 'short_pupil', 'short_axon', 'run_seconds', 'rr_pupil', 'rr_pupil_null', 'rr_face', 'rr_face_null']
        w.writerow(['recording'] + keys)
        for n, d in res.items(): w.writerow([sbf.label(n)] + ['%.3f' % d[k] if k in d and np.isfinite(d[k]) else '' for k in keys])
    open(os.path.join(OUT, 'results.txt'), 'w').write('\n'.join(lines) + '\n')
    pickle.dump(res, open(SAVED, 'wb'))
    figure(res, os.path.join(OUT, 'pauses.png'))


if __name__ == '__main__':
    if sys.argv[1:] == ['figure']: figure(pickle.load(open(SAVED, 'rb')), os.path.join(OUT, 'pauses.png'))
    else: main()
