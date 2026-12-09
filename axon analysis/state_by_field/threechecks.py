"""Why do some recordings differ?  The same three questions for every recording, then the facts beside them  (RB24, RB22)

    miniforge3\\python.exe -B threechecks.py
STATE (behaviour only)   one trace per recording: the first principal component of running, face motion and pupil size (pupil taken 1 s later), 1 s bins,
                         slow drift (150 s) removed, signed so that running counts positive.
CHECK 1  could a link have been seen?   (a) the mean axon signal is real: two random halves of the fibres agree (Spearman-Brown >= 0.5), and
                                        (b) the recording is long / irregular enough: what circular shifts give by chance is at most 0.25
CHECK 2  did the state vary?            time not running, pupil variability, face-motion variability: at least two of the three reach half of the median
                                        recording of that mouse
CHECK 3  did the axons follow it?       best correlation of the mean axon trace with the state (lags -2..+3 s), against circular shifts of >= 60 s
VERDICT  check 1 fails -> "can't tell: signal or length";  else follows (above chance, r >= 0.3), follows weakly (above chance, r < 0.3);  not above chance:
         "does not follow" if the state varied, "can't tell: state hardly varied" if it did not.
These rules were written after the running and pause results were known (11-06 in particular), so they are not a blind test of 11-06; they are applied the same
way to every recording.  Facts beside the checks are descriptive: most change with the date, so they cannot be separated from each other.
Output  plots/state_by_field/three_checks/  three_checks.png  checks.csv  results.txt.   Z: is only read.
"""
import os, sys, csv, glob, pickle
import numpy as np
from scipy import ndimage as ndi
from scipy.stats import rankdata
import h5py
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sbf
import sets as SS
import running as RUN
import within as W
import fibres as FB
import pauses_look as PL

OUT = os.path.join(sbf.OUT, 'three_checks'); os.makedirs(OUT, exist_ok=True)
SAVED = os.path.join(sbf.CACHE, 'three_checks.pkl')
MICE = ('RB24', 'RB22')
REL_MIN, CHANCE_MAX, VARY_SHARE, STRONG = 0.5, 0.25, 0.5, 0.3
LAGS = np.arange(-2, 4)
STIM_ROOT = r'Z:\Group Members\Rima\Stimulus_Axons'


# ------------------------------------------------------------------------------------------------ one recording
def rewards_of(name):
    """rewards earned in the lick-task files of a session: hit rate x trials (0 without a spout)"""
    total, hit, trials = 0.0, [], 0
    for p in sorted(glob.glob(os.path.join(STIM_ROOT, name.split('_')[0], name, 'stim_*training*.mat'))):
        try:
            with h5py.File(p, 'r') as f:
                if float(np.array(f['RewardMode']).ravel()[0]) != 1 or f['lickData'].ndim != 2: continue
                P = float(np.array(f['P']).ravel()[0]); n = int(f['lickData'].shape[0])
                total += P / 100.0 * n; trials += n; hit.append((P, n))
        except (OSError, KeyError): continue
    return total, (sum(p * n for p, n in hit) / trials if trials else np.nan)


def facts(name):
    r = SS.sessions_table()[name]
    f = lambda k: float(r[k]) if r.get(k, '') not in ('', None) else np.nan
    date, time = name.split('_')[1], name.split('_')[2]
    own, hit = rewards_of(name)
    root = os.path.join(STIM_ROOT, name.split('_')[0])
    same_day = [s for s in (os.listdir(root) if os.path.isdir(root) else []) if len(s.split('_')) == 3 and s.split('_')[1] == date and s.split('_')[2] < time]
    earlier = float(sum(rewards_of(s)[0] for s in same_day))
    minutes = f('minutes')
    return dict(noise=f('noise_pct'), photons=f('roi_photons'), motion=f('motion_px'), depth=f('fastz_pos'), minutes=minutes, rois=f('n_roi_accepted'),
                licks=(f('n_lick_entries') / minutes if minutes else np.nan) if r.get('spout') == 'yes' else 0.0, hit=hit, rewards=own, earlier=earlier,
                hour=int(time[:2]) + int(time[2:]) / 60.0, day=float((np.datetime64('20%s-%s-%s' % (date[:2], date[2:4], date[4:])) - np.datetime64('2026-10-17')) / np.timedelta64(1, 'D')),
                task={'lick task': 'lick', 'passive square': 'square', 'open-loop visual': 'visual', 'open-loop visual + corridor': 'visual', 'spontaneous': 'spont'}.get(r.get('task_type', ''), r.get('task_type', '')[:6]))


def analyse(name, rng):
    B = FB.usable(name)
    if B is None: return None
    R = W.load(name)
    if R['nf'] < W.MIN_FIB: return None
    tc = B['tc']; n = int(min(tc[-1], R['t'][-1]))
    X = sbf.xs_vars(name, ['FacePadME', 'PupilArea', 'PupilBad'])
    face = np.log(np.maximum(np.asarray(X['FacePadME'], float), 1e-6))
    pup = np.asarray(X.get('PupilArea', []), float); bad = np.asarray(X.get('PupilBad', []), float)
    pup = np.where((bad > 0) | (pup <= 0), np.nan, pup) if pup.size == tc.size and bad.size == tc.size else np.full(tc.size, np.nan)
    run1 = PL.bins(B['run'].astype(float), tc, n); p1 = PL.bins(pup, tc, n); f1 = PL.bins(face, tc, n)
    good = ~R['bad5'][np.minimum((np.arange(n) // 300).astype(int), len(R['bad5']) - 1)]
    parts = [PL.slow_removed(run1), PL.slow_removed(f1), PL.slow_removed(np.r_[p1[1:], np.nan])]
    have = [p for p in parts if np.isfinite(p).sum() > 200]
    M = np.array(have); ok = np.isfinite(M).all(0) & good
    Z = np.where(ok, (M - M[:, ok].mean(1, keepdims=True)) / (M[:, ok].std(1, keepdims=True) + 1e-12), 0.0)
    u, s, vt = np.linalg.svd(Z[:, ok], full_matrices=False)
    pc = u[:, 0] if u[0, 0] >= 0 else -u[:, 0]
    state = np.where(ok, pc @ Z, np.nan)
    F = np.array([PL.bins(x, R['t'], n) for x in R['X']]); axon = np.where(good, F.mean(0), np.nan)
    # check 1: is the mean signal real, and what does chance give
    rs = []
    fin = np.isfinite(F).all(0) & good
    for _ in range(100):
        i = rng.permutation(len(F)); a, b = F[i[:len(F) // 2]][:, fin].mean(0), F[i[len(F) // 2:]][:, fin].mean(0)
        rs.append(np.corrcoef(a, b)[0, 1])
    half = float(np.median(rs)); rel = 2 * half / (1 + half) if half > 0 else 0.0
    r, chance, lag = PL.link(axon, state, rng, n=1000)
    pup_sd = float(100 * np.nanstd(np.where(good, parts[2], np.nan)) / np.nanmedian(p1)) if np.isfinite(parts[2]).sum() > 200 else np.nan
    out = dict(name=name, mouse=RUN.mouse(name), pool=RUN.pool(name), rel=rel, r=r, chance=chance, lag=lag, loading=[float(v) for v in pc],
               notrun=float(100 * np.nanmean(1 - run1[good])), pup_sd=pup_sd, face_sd=float(np.nanstd(np.where(good, parts[1], np.nan))), run_pct=float(100 * np.nanmean(run1[good])))
    out.update(facts(name))
    out['plane'] = float(1 - np.mean(R['bad5']))
    return out


def verdicts(res):
    for m in MICE:
        group = [d for d in res.values() if d['mouse'] == m]
        med = {k: np.nanmedian([d[k] for d in group]) for k in ('notrun', 'pup_sd', 'face_sd')}
        for d in group:
            d['vary_n'] = int(sum(d[k] >= VARY_SHARE * med[k] for k in med if np.isfinite(d[k]))); d['varied'] = d['vary_n'] >= 2
            d['check1'] = d['rel'] >= REL_MIN and d['chance'] <= CHANCE_MAX
            above = d['r'] > d['chance']
            if not d['check1']: d['verdict'] = "can't tell: signal or length"
            elif above: d['verdict'] = 'follows' if d['r'] >= STRONG else 'follows weakly'
            else: d['verdict'] = 'does not follow' if d['varied'] else "can't tell: state hardly varied"


FACTS = [('noise', 'frame noise (% of brightness)'), ('photons', 'photons per axon pixel'), ('motion', 'brain movement (px)'), ('depth', 'imaging depth setting'), ('rois', 'number of ROIs'),
         ('minutes', 'recording length'), ('run_pct', 'time running'), ('pup_sd', 'pupil variability'), ('face_sd', 'face variability'), ('licks', 'licks per minute'),
         ('rewards', 'rewards in this recording'), ('earlier', 'rewards earlier that day'), ('hour', 'time of day'), ('day', 'date (days since 10-17)')]


def ranking(res, rng, mouse='RB24', n_perm=5000):
    """Spearman correlation of every fact with the strength of the link, over the recordings in which it could be seen"""
    sel = [d for d in res.values() if d['mouse'] == mouse and d['check1']]
    out = []
    for key, label_ in FACTS:
        v = np.array([d[key] for d in sel], float); y = np.array([d['r'] for d in sel], float); day = np.array([d['day'] for d in sel], float)
        ok = np.isfinite(v)
        if ok.sum() < 8 or np.ptp(v[ok]) == 0: continue
        rv, ry, rd = rankdata(v[ok]), rankdata(y[ok]), rankdata(day[ok])
        r = float(np.corrcoef(rv, ry)[0, 1])
        null = np.array([np.corrcoef(rv, rng.permutation(ry))[0, 1] for _ in range(n_perm)])
        out.append(dict(key=key, label=label_, r=r, p=float((np.sum(np.abs(null) >= abs(r)) + 1) / (n_perm + 1)), with_date=float(np.corrcoef(rv, rd)[0, 1]), n=int(ok.sum())))
    return sorted(out, key=lambda d: -abs(d['r']))


# ------------------------------------------------------------------------------------------------ figure
INK, INK2, GRID_C = '#191919', '#666666', '#dddddd'
VC = {'follows': '#1d7a4c', 'follows weakly': '#8aae3c', 'does not follow': '#c0392b', "can't tell: state hardly varied": '#999999', "can't tell: signal or length": '#bbbbbb'}
COLS = [('noise', 'noise\n%', '%.0f'), ('photons', 'photons', '%.2f'), ('motion', 'motion\npx', '%.1f'), ('depth', 'depth', '%.0f'), ('run_pct', 'running\n%', '%.0f'), ('pup_sd', 'pupil\nvar %', '%.0f'),
        ('task', 'task', '%s'), ('licks', 'licks\n/min', '%.0f'), ('rewards', 'rewards\nhere', '%.0f'), ('earlier', 'rewards\nbefore', '%.0f'), ('hour', 'time', '%s')]


def figure(res, rank, path):
    names = [n for m in MICE for n in sorted((k for k, d in res.items() if d['mouse'] == m), key=lambda s: s.split('_')[-2:])]
    nrow = len(names) + 1
    H = 0.3 * nrow + 6.6
    fig = plt.figure(figsize=(17.5, H))
    ax = fig.add_axes([0.005, 5.0 / H, 0.99, 0.3 * (nrow + 3.0) / H]); ax.set_xlim(0, 100); ax.set_ylim(nrow + 0.2, -2.8); ax.axis('off')
    xr, x1, x2, x3, xv = 0.3, 13.2, 21.4, 29.2, 37.2
    xf = np.linspace(53.5, 97.5, len(COLS))
    for x, text in ((xr, 'recording'), (x1, '1  could we see it?\n    signal real (0-1)'), (x2, '2  did the state\n    vary?'), (x3, '3  axons follow?\n    r (chance)'), (xv, 'verdict')):
        ax.text(x, -1.2, text, fontsize=8.5, fontweight='bold', color=INK, va='center')
    for x, (_, text, _) in zip(xf, COLS): ax.text(x, -1.2, text, fontsize=8, color=INK2, va='center', ha='center')
    ax.text(xf[0] - 2, -2.35, 'imaging', fontsize=9, fontweight='bold', color=INK2); ax.text(xf[4] - 2, -2.35, 'behaviour, task and reward', fontsize=9, fontweight='bold', color=INK2)
    y = 0.0; last = None
    for n in names:
        d = res[n]
        if last and d['mouse'] != last: ax.plot([0, 100], [y - 0.1] * 2, color=INK2, lw=0.8); y += 0.8
        last = d['mouse']
        ax.text(xr, y, '%s  %s%s' % (d['mouse'], sbf.label(n), '' if d['pool'] == 'yes' else '  (not pool)'), fontsize=8.5, va='center', color=INK if d['pool'] == 'yes' else INK2)
        ax.plot(x1 + 0.6, y, 'o', ms=8, mec=INK, mfc=INK if d['check1'] else 'white'); ax.text(x1 + 1.6, y, '%.2f' % d['rel'], fontsize=8, va='center', color=INK2)
        ax.plot(x2 + 0.6, y, 'o', ms=8, mec=INK, mfc=INK if d['varied'] else 'white'); ax.text(x2 + 1.6, y, '%d of 3' % d['vary_n'], fontsize=8, va='center', color=INK2)
        ax.text(x3, y, '%+.2f (%.2f)' % (d['r'], d['chance']), fontsize=8.5, va='center', color=INK, fontweight='bold' if d['r'] > d['chance'] else 'normal')
        ax.add_patch(plt.Rectangle((xv - 0.3, y - 0.4), 13.6, 0.8, color=VC[d['verdict']], lw=0))
        ax.text(xv, y, d['verdict'], fontsize=8.3, va='center', color='white' if d['verdict'] in ('follows', 'does not follow') else INK)
        for x, (key, _, fmt) in zip(xf, COLS):
            v = d[key]
            if key == 'hour': text = '%02d:%02d' % (int(v), round((v - int(v)) * 60))
            elif key == 'task': text = v
            elif not np.isfinite(v): text = '-'
            else: text = fmt % v
            if key not in ('task', 'hour') and np.isfinite(v):
                col = [res[q][key] for q in names if res[q]['mouse'] == d['mouse'] and np.isfinite(res[q][key])]
                rank_ = (np.sum(np.array(col) < v) + 0.5 * np.sum(np.array(col) == v)) / len(col)
                ax.add_patch(plt.Rectangle((x - 1.8, y - 0.42), 3.6, 0.84, color=plt.cm.Blues(0.05 + 0.45 * rank_), lw=0, zorder=0))
            ax.text(x, y, text, fontsize=8, va='center', ha='center', color=INK)
        y += 1.0
    counts = {v: sum(d['verdict'] == v for d in res.values()) for v in VC}
    fig.text(0.008, 1 - 0.28 / H, 'Which recordings follow the mouse\'s state, and where can we not tell?', fontsize=14, fontweight='bold', color=INK)
    fig.text(0.008, 1 - 0.45 / H, '   '.join('%d %s' % (c, v) for v, c in counts.items() if c) + '.     Filled dot = check passed.  Blue shading = high within that mouse.', fontsize=9.5, color=INK2)
    fig.text(0.008, 1 - 0.68 / H, 'Added afterwards (loom_probe.py): on the afternoon of 11-06 the axons still answered the looming disc (+2.6 %, p < 0.001), so the imaging did pick up their activity there.', fontsize=9.5, color=INK2)

    bx = fig.add_axes([0.22, 0.55 / H, 0.36, 3.5 / H])
    yy = np.arange(len(rank))
    bx.barh(yy, [d['r'] for d in rank], color=['#2f6f9f' if d['p'] < 0.05 else '#c9d8e3' for d in rank], height=0.7)
    for k, d in enumerate(rank):
        bx.text(1.02, k, 'p = %.3f%s' % (d['p'], '   also drifts with date' if abs(d['with_date']) >= 0.5 and d['key'] != 'day' else ''), fontsize=8, va='center', color=INK2, transform=bx.get_yaxis_transform())
    bx.set_yticks(yy); bx.set_yticklabels([d['label'] for d in rank], fontsize=8.5); bx.set_ylim(len(rank) - 0.4, -0.6); bx.set_xlim(-1, 1); bx.axvline(0, color=INK, lw=0.8)
    bx.set_xlabel('rank correlation with how closely the axons follow the state', fontsize=8.5, color=INK2); bx.tick_params(labelsize=8, colors=INK2); [bx.spines[q].set_visible(False) for q in ('top', 'right')]
    n_used = rank[0]['n'] if rank else 0
    fig.text(0.008, 4.55 / H, 'What goes with a weak link?  (RB24, %d recordings in which it could be seen)' % n_used, fontsize=12, fontweight='bold', color=INK)
    fig.text(0.008, 4.28 / H, 'Dark = unlikely to be chance for one test; %d facts were tried, so read p near 0.05 as weak.  Facts that drift with date cannot be separated from each other.' % len(rank), fontsize=9, color=INK2)
    fig.savefig(path, dpi=110); plt.close(fig); print('written', path)


def main():
    lines = []

    def log(s): print(s, flush=True); lines.append(s)

    res = {}
    for m in MICE:
        for name in RUN.recordings(m):
            d = analyse(name, np.random.default_rng(int(name[-4:]) + 5))
            if d is not None: res[name] = d; print('  done', m, sbf.label(name), flush=True)
    verdicts(res)
    for n, d in res.items():
        log('  %s %s pool %-3s | 1: signal %.2f chance %.2f %-4s | 2: not running %3.0f %%  pupil %5.1f %%  face %.2f -> %-6s | 3: r %+.2f (lag %+.0f) | %s' % (
            d['mouse'], sbf.label(n), d['pool'] or '-', d['rel'], d['chance'], 'ok' if d['check1'] else 'FAIL', d['notrun'], d['pup_sd'], d['face_sd'], 'varied' if d['varied'] else 'little', d['r'], d['lag'], d['verdict']))
    rank = ranking(res, np.random.default_rng(8))
    log(''); log('FACTS AGAINST THE LINK (RB24, rank correlation; also its correlation with date)')
    for d in rank: log('  %-30s r %+.2f  p %.3f  with date %+.2f  (n %d)' % (d['label'], d['r'], d['p'], d['with_date'], d['n']))
    with open(os.path.join(OUT, 'checks.csv'), 'w', newline='') as f:
        keys = ['mouse', 'pool', 'verdict', 'rel', 'chance', 'r', 'lag', 'notrun', 'pup_sd', 'face_sd', 'noise', 'photons', 'motion', 'depth', 'rois', 'minutes', 'run_pct', 'task', 'licks', 'hit', 'rewards', 'earlier', 'hour', 'day', 'plane']
        w = csv.writer(f); w.writerow(['recording'] + keys)
        for n, d in res.items(): w.writerow([sbf.label(n)] + [('%.3f' % d[k] if isinstance(d[k], float) else d[k]) for k in keys])
    open(os.path.join(OUT, 'results.txt'), 'w').write('\n'.join(lines) + '\n')
    pickle.dump((res, rank), open(SAVED, 'wb'))
    figure(res, rank, os.path.join(OUT, 'three_checks.png'))


if __name__ == '__main__':
    if sys.argv[1:] == ['figure']: figure(*pickle.load(open(SAVED, 'rb')), os.path.join(OUT, 'three_checks.png'))
    else: main()
