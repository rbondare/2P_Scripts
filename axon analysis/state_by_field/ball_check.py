"""How good is "running from the paws in the video"?  Compared with the ball wherever it was logged, and the axon result redone with the ball.

    miniforge3\\python.exe -B ball_check.py            (needs paw_motion.py all; within.py's functions)
Ball speed = raw readings (about 66 Hz) summed per camera frame, forward and side smoothed 0.5 s like the paw motion, then the length of that vector.
Ball running = above 30 mm/s (also reported for 10 and 50), cleaned of bouts and gaps under 1 s like the video rule.  Every recording with >= 60 s of ball is
compared, including logs the older pipeline rejects (it rejects any recording that seems to run more than 70 % of the time).  The ball is not ground truth:
its speeds differ several-fold between days and one of its two sensors is weak; agreement is what can be shown.
Output  plots/state_by_field/ball_check/  ball_check.png  agreement.csv  results.txt.   Z: is only read.
"""
import os, sys, csv, pickle
import numpy as np
from scipy import ndimage as ndi
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sbf
import running as RUN
import paw_motion
import within as W
import sets as SS

OUT = os.path.join(sbf.OUT, 'ball_check'); os.makedirs(OUT, exist_ok=True)
SAVED = os.path.join(sbf.CACHE, 'ball_check.pkl')
MIN_COV_S = 60.0
THR = (10.0, 30.0, 50.0)
EV_T = np.arange(-6.0, 8.0, 0.1)
EXAMPLES = [('AnimalRB24_261105_1423', 'start'), ('AnimalRB24_261023_1538', 'start'), ('AnimalRB24_261106_1317', 'pause')]


def ball_speed(name, tc, t0, fps):
    """-> speed (mm/s) per camera frame and the frames that the ball log covers (tc = camera times from the first imaging frame)"""
    X = sbf.xs_vars(name, ['loco_t', 'loco_fwd', 'loco_side'])
    lt = np.atleast_1d(np.asarray(X.get('loco_t', []), float)) - t0
    if lt.size < 100: return None, None
    fw, sd = np.asarray(X['loco_fwd'], float), np.asarray(X['loco_side'], float)
    ok = np.isfinite(lt) & np.isfinite(fw) & np.isfinite(sd); lt, fw, sd = lt[ok], fw[ok], sd[ok]
    edges = np.r_[tc - 0.5 / fps, tc[-1] + 0.5 / fps]
    i = np.searchsorted(edges, lt) - 1; ok = (i >= 0) & (i < len(tc))
    n = np.bincount(i[ok], minlength=len(tc)).astype(float)
    vf = ndi.gaussian_filter1d(np.bincount(i[ok], fw[ok], minlength=len(tc)), 0.5 * fps) * fps
    vs = ndi.gaussian_filter1d(np.bincount(i[ok], sd[ok], minlength=len(tc)), 0.5 * fps) * fps
    covered = ndi.uniform_filter1d(n, int(fps)) > 0.8 * 66.0 / fps
    covered = ndi.binary_erosion(covered, iterations=int(fps))                    # 1 s in from every edge of the log
    return np.hypot(vf, vs), covered


def long_log(d): return d['covered_s'] >= 600.0


def note(d):
    if d['why']: return 'left out'
    if str(d['planes']).split('.')[0] != '1': return '5-plane, not used'
    return '' if long_log(d) else 'only %.0f s of ball' % d['covered_s']


def good(d): return long_log(d) and not d['why'] and d['agree'] >= RUN.MIN_AGREE


def auc(pos, neg):
    if len(pos) < 50 or len(neg) < 50: return np.nan
    rank = np.argsort(np.argsort(np.r_[pos, neg])) + 1
    return float((rank[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg)))


def best_lag(a, b, ok, fps, span=3.0):
    """lag (s) at which a (video) matches b (ball) best; positive = the video comes later"""
    a, b = np.where(ok, a - a[ok].mean(), 0.0), np.where(ok, b - b[ok].mean(), 0.0)
    ks = np.arange(-int(span * fps), int(span * fps) + 1)
    c = [float(np.dot(a, np.roll(b, k))) for k in ks]
    return float(ks[int(np.argmax(c))] / fps)


def around(sig, ok, tc, t_ev):
    """mean of sig around the events (only events fully covered)"""
    rows = []
    for t in t_ev:
        i = np.searchsorted(tc, t + EV_T)
        if i[-1] >= len(tc) or t + EV_T[0] < tc[0] or not ok[i[0]:i[-1] + 1].all(): continue
        rows.append(sig[i])
    return (np.mean(rows, 0), len(rows)) if rows else (None, 0)


def crossing(t_ev, tc, ball_run, up, span=5.0):
    """video event time minus the nearest ball switch of the same direction (s)"""
    edge = tc[np.flatnonzero(ball_run[1:] != ball_run[:-1]) + 1]; edge = edge[ball_run[np.searchsorted(tc, edge)] == up]
    out = [t - edge[np.argmin(np.abs(edge - t))] for t in t_ev if len(edge) and np.min(np.abs(edge - t)) <= span]
    return np.array(out), len(t_ev)


def behaviour_part(log):
    res = {}
    names = sorted((d for d in os.listdir(r'Z:\Group Members\Rima\preCamera\AnimalRB24') if os.path.isfile(paw_motion.cache_path(d))), key=lambda s: s.split('_')[-2:])
    for name in names:
        t0 = float(np.atleast_1d(sbf.xs_vars(name, ['tca'])['tca'])[0]); B = RUN.behaviour(name, t0)
        tc = B['tc']; fps = 1.0 / np.median(np.diff(tc))
        sp, cov = ball_speed(name, tc, t0, fps)
        if sp is None or cov.sum() < MIN_COV_S * fps:
            log('  %s: ball log covers %.0f s only - not compared' % (sbf.label(name), 0 if sp is None else cov.sum() / fps)); continue
        video = B['run']; ball = {th: RUN.clean(sp > th, fps) for th in THR}; b = ball[30.0]; v = video
        m = lambda x: float(np.mean(x)) if len(x) else np.nan
        d = dict(covered_s=cov.sum() / fps, ball_pct=100 * m(b[cov]), video_pct=100 * m(v[cov]), agree=m(v[cov] == b[cov]), hit=m(v[cov & b]), rest=m(~v[cov & ~b]),
                 agree10=m(v[cov] == ball[10.0][cov]), agree50=m(v[cov] == ball[50.0][cov]), auc=auc(B['paw'][cov & (sp > 50)], B['paw'][cov & (sp < 10)]),
                 lag=best_lag(B['paw'], np.log1p(sp), cov, fps), why=RUN.excluded(name, B), planes=SS.sessions_table()[name]['n_planes'], speed_running=float(np.median(sp[cov & b])) if (cov & b).any() else np.nan)
        # ball speed around the switches the VIDEO finds
        zero = np.zeros(1000, bool); end = float(tc[-1]); scale = np.percentile(sp[cov], 90) + 1e-9
        for kind in ('start', 'stop', 'pause'):
            t_ev = W.pauses(B, zero, end, v) if kind == 'pause' else W.switches(B, zero, end, kind, v)
            course, n = around(sp / scale, cov, tc, t_ev); d[kind + '_course'] = course; d[kind + '_n'] = n
            off, _ = crossing(t_ev, tc, b, kind == 'start')
            d[kind + '_off'] = off
        # example stretch
        for ex, kind in EXAMPLES:
            if ex == name:
                t_ev = W.pauses(B, zero, end, v) if kind == 'pause' else W.switches(B, zero, end, kind, v)
                starts = np.arange(60.0, end - 150.0, 10.0); score = [np.sum((t_ev >= s) & (t_ev < s + 150.0)) if cov[(tc >= s) & (tc < s + 150.0)].all() else -1 for s in starts]
                s = starts[int(np.argmax(score))]; k = (tc >= s) & (tc < s + 150.0)
                d['example'] = dict(t=tc[k] - s, ball=sp[k], paw=B['paw'][k], v=v[k], b=b[k], at=s)
        res[name] = d
        log('  %s  ball %4.0f s  running: ball %3.0f %% video %3.0f %%  agree %.2f (at 10 / 50 mm/s %.2f / %.2f)  video finds %.2f of ball running, %.2f of ball rest  AUC %s  lag %+.2f s%s' % (
            sbf.label(name), d['covered_s'], d['ball_pct'], d['video_pct'], d['agree'], d['agree10'], d['agree50'], d['hit'], d['rest'],
            '%.3f' % d['auc'] if np.isfinite(d['auc']) else '  -  ', d['lag'], '   [' + d['why'] + ']' if d['why'] else ''))
    return res


def axon_part(res, log):
    """start / stop / brief-pause steps and the running / not-running fluctuation, once with the video and once with the ball, in the same recordings"""
    out = {}
    for name in RUN.recordings():
        if name not in res or res[name]['covered_s'] < 600.0 or name in RUN.LOST: continue
        t0 = float(np.atleast_1d(sbf.xs_vars(name, ['tca'])['tca'])[0]); B = RUN.behaviour(name, t0)
        tc = B['tc']; fps = 1.0 / np.median(np.diff(tc)); sp, cov = ball_speed(name, tc, t0, fps)
        R = W.load(name)
        if R['nf'] < W.MIN_FIB: continue
        rng = np.random.default_rng(int(name[-4:]))
        runs = dict(video=B['run'], ball=RUN.clean(sp > 30.0, fps))
        d = {}
        for src, run in runs.items():
            for kind in ('start', 'stop', 'pause'):
                t_ev = W.pauses(B, R['bad5'], R['t'][-1], run) if kind == 'pause' else W.switches(B, R['bad5'], R['t'][-1], kind, run)
                t_ev = np.array([t for t in t_ev if cov[max(0, np.searchsorted(tc, t - 8)):np.searchsorted(tc, t + 8)].all()])   # both measures see the same stretches
                if len(t_ev) >= W.MIN_EV:
                    kw = dict(window=W.P_POST, pre=W.P_PRE) if kind == 'pause' else {}
                    d[src, kind] = (float(np.nanmean(W.corrected(R, t_ev, rng, n=200, **kw)[0])), len(t_ev))
            C, sel, _ = W.windows(R, B, run, 10.0)
            e = np.searchsorted(tc, 10.0 * np.arange(len(C) + 1)); inlog = np.array([e[w + 1] > e[w] and cov[e[w]:e[w + 1]].all() for w in range(len(C))])
            a, b = sel['run'] * inlog, sel['norun'] * inlog
            if min(a.sum(), b.sum()) >= sbf.MIN_WIN:
                one = np.ones(C.shape[1]); x, y = sbf.activity(C, a, one), sbf.activity(C, b, one)
                if x > 0 and y > 0: d[src, 'fluct'] = (float(x / y), int(min(a.sum(), b.sum())))
        out[name] = d
        log('  %s  ' % sbf.label(name) + '  '.join('%s video %s ball %s' % (k, '%+.1f(%d)' % d['video', k] if ('video', k) in d else '-', '%+.1f(%d)' % d['ball', k] if ('ball', k) in d else '-') for k in ('start', 'stop', 'pause'))
            + '  fluct video %s ball %s' % ('%.2f' % d['video', 'fluct'][0] if ('video', 'fluct') in d else '-', '%.2f' % d['ball', 'fluct'][0] if ('ball', 'fluct') in d else '-'))
    log('\n  means over the recordings that have BOTH values:')
    for k in ('start', 'stop', 'pause', 'fluct'):
        both = [n for n in out if ('video', k) in out[n] and ('ball', k) in out[n]]
        if not both: continue
        v = np.array([out[n]['video', k][0] for n in both]); b = np.array([out[n]['ball', k][0] for n in both])
        mean = (lambda x: float(np.exp(np.mean(np.log(x))))) if k == 'fluct' else (lambda x: float(np.mean(x)))
        log('    %-6s video %+.2f   ball %+.2f   (%d recordings)' % (k, mean(v), mean(b), len(both)))
    return out


INK, INK2, GRID_C = '#191919', '#666666', '#dddddd'
VID_C, BALL_C = '#2f6f9f', '#c9871a'


def figure(res, ax_res, path):
    fig = plt.figure(figsize=(17, 13.5))
    gs = fig.add_gridspec(3, 1, height_ratios=[3.0, 5.0, 3.2], left=0.128, right=0.975, top=0.885, bottom=0.05, hspace=0.62)

    def head(ax, title, sub_):
        ax.set_title(title, fontsize=10.5, fontweight='bold', loc='left', pad=21)
        ax.annotate(sub_, xy=(0, 1), xycoords='axes fraction', xytext=(0, 6), textcoords='offset points', fontsize=8.5, color=INK2)

    # examples
    ex = gs[0].subgridspec(1, 3, wspace=0.14)
    for i, (name, kind) in enumerate(EXAMPLES):
        cell = ex[i].subgridspec(4, 1, height_ratios=[2.0, 2.0, 0.35, 0.35], hspace=0.12)
        a, b, c, d = [fig.add_subplot(cell[k]) for k in range(4)]
        E = res[name]['example']
        a.plot(E['t'], E['ball'], color=BALL_C, lw=1.0); b.plot(E['t'], E['paw'], color=VID_C, lw=1.0); b.axhline(RUN.PAW_THR, color=INK2, lw=0.8, ls=(0, (3, 2))); a.axhline(30.0, color=INK2, lw=0.8, ls=(0, (3, 2)))
        for ax_, run, col, text in ((c, E['b'], BALL_C, 'ball'), (d, E['v'], VID_C, 'video')):
            ax_.fill_between(E['t'], 0, run.astype(float), color=col, lw=0, step='mid'); ax_.set_ylim(0, 1); ax_.set_yticks([])
            ax_.set_ylabel(text, rotation=0, ha='right', va='center', fontsize=8, color=col)
        for ax_ in (a, b, c, d):
            ax_.set_xlim(0, 150); [ax_.spines[q].set_visible(False) for q in ('top', 'right')]; ax_.tick_params(labelsize=7.5, colors=INK2)
            if ax_ is not d: ax_.set_xticklabels([]); ax_.tick_params(axis='x', length=0)
        if i == 0: a.set_ylabel('ball speed\n(mm/s)', fontsize=8, color=BALL_C); b.set_ylabel('paw motion\n(gray levels)', fontsize=8, color=VID_C)
        d.set_xlabel('seconds', fontsize=8, color=INK2)
        head(a, '%s: running at %.0f %% agreement' % (sbf.label(name), 100 * res[name]['agree']), 'stretch with the most %ss; dashed = threshold' % kind)

    # agreement per recording + ball around video switches
    mid = gs[1].subgridspec(1, 4, width_ratios=[1.45, 1, 1, 1], wspace=0.2)
    a = fig.add_subplot(mid[0])
    names = list(res)
    for i, n in enumerate(names):
        d = res[n]
        a.plot([d['hit'], d['rest']], [i, i], color=GRID_C, lw=2, zorder=1)
        a.plot(d['hit'], i, '^', ms=6, color=VID_C, mfc='white', mew=1.3); a.plot(d['rest'], i, 'v', ms=6, color=BALL_C, mfc='white', mew=1.3); a.plot(d['agree'], i, 'o', ms=7.5, color=INK)
    a.set_yticks(range(len(names))); a.set_yticklabels(['%s%s' % (sbf.label(n), '  (%s)' % note(res[n]) if note(res[n]) else '') for n in names], fontsize=8)
    a.set_ylim(len(names) - 0.4, -0.6); a.set_xlim(0, 1.02); a.axvline(RUN.MIN_AGREE, color=INK2, lw=0.8, ls=(0, (3, 2))); a.xaxis.grid(True, color=GRID_C, lw=0.7); a.set_axisbelow(True)
    used = [n for n in names if good(res[n])]; longs = [n for n in names if long_log(res[n])]
    head(a, '%d of %d long ball logs agree in >= 80 %% of frames' % (sum(res[n]['agree'] >= RUN.MIN_AGREE for n in longs), len(longs)), 'black = all frames   up = ball running seen   down = ball rest seen')
    a.set_xlabel('share of frames', fontsize=8.5, color=INK2)
    first = None
    for i, (kind, text) in enumerate((('start', 'video: starts running'), ('stop', 'video: stops running'), ('pause', 'video: brief pause'))):
        ax = fig.add_subplot(mid[i + 1], sharey=first); first = first or ax
        have = [n for n in used if res[n][kind + '_course'] is not None and res[n][kind + '_n'] >= W.MIN_EV]
        M = np.array([res[n][kind + '_course'] for n in have])
        for n, row in zip(have, M): ax.plot(EV_T, row, color=BALL_C, lw=1.6 if n.endswith(('261106_1317', '261111_1452', '261111_1626', '261106_1529', '261106_1604')) else 0.6, alpha=0.9 if n.endswith(('261106_1317', '261111_1452', '261111_1626', '261106_1529', '261106_1604')) else 0.35, ls='-')
        ax.plot(EV_T, M.mean(0), color=INK, lw=2.4); ax.axvline(0, color=INK2, lw=0.8)
        off = np.concatenate([res[n][kind + '_off'] for n in have]); found = len(off) / max(sum(res[n][kind + '_n'] for n in have), 1)
        head(ax, {'start': 'The ball speeds up too', 'stop': 'The ball slows too', 'pause': 'The ball dips at pauses'}[kind], '%s;  ball %+.2f s' % (text, -np.median(off) if len(off) else np.nan))
        ax.set_xlabel('seconds from the video event', fontsize=8.5, color=INK2); ax.tick_params(labelsize=8, colors=INK2); [ax.spines[q].set_visible(False) for q in ('top', 'right')]
        if i == 0: ax.set_ylabel('ball speed (fraction of that recording\'s fast running)', fontsize=8.5, color=INK2)
        else: plt.setp(ax.get_yticklabels(), visible=False)
    a.spines['top'].set_visible(False); a.spines['right'].set_visible(False); a.tick_params(labelsize=8, colors=INK2)

    # axon result with either measure
    low = gs[2].subgridspec(1, 4, wspace=0.25)
    for i, (k, text, unit) in enumerate((('start', 'Step at running start', '% of brightness'), ('stop', 'Step at running stop', '% of brightness'), ('pause', 'Change at a brief pause', '% of brightness'), ('fluct', 'Up-and-down: running / not', 'ratio'))):
        ax = fig.add_subplot(low[i])
        both = [n for n in ax_res if ('video', k) in ax_res[n] and ('ball', k) in ax_res[n]]
        x = np.array([ax_res[n]['video', k][0] for n in both]); y = np.array([ax_res[n]['ball', k][0] for n in both])
        if len(both):
            lim = [min(x.min(), y.min(), 0), max(x.max(), y.max(), 1 if k == 'fluct' else 0)]; pad = 0.12 * (lim[1] - lim[0] + 1e-9); lim = [lim[0] - pad, lim[1] + pad]
            ax.plot(lim, lim, color=INK2, lw=0.8, ls=(0, (3, 2))); ax.axhline(1 if k == 'fluct' else 0, color=GRID_C, lw=0.9); ax.axvline(1 if k == 'fluct' else 0, color=GRID_C, lw=0.9)
            ax.plot(x, y, 'o', ms=7, color=INK, mfc='white', mew=1.4); ax.set_xlim(lim); ax.set_ylim(lim); ax.set_aspect('equal', adjustable='box')
            mean = (lambda q: float(np.exp(np.mean(np.log(q))))) if k == 'fluct' else (lambda q: float(np.mean(q)))
            fmt = '%.2f' if k == 'fluct' else '%+.1f'
            head(ax, text, 'mean: video ' + fmt % mean(x) + ', ball ' + fmt % mean(y) + '   (%d recordings)' % len(both))
        ax.set_xlabel('running from video  (%s)' % unit, fontsize=8, color=INK2)
        if i == 0: ax.set_ylabel('running from ball', fontsize=8.5, color=INK2)
        ax.tick_params(labelsize=8, colors=INK2); [ax.spines[q].set_visible(False) for q in ('top', 'right')]
    fig.suptitle('Is running read correctly from the video?  Compared with the ball, RB24', fontsize=14, fontweight='bold', color=INK, x=0.012, ha='left', y=0.975)
    fig.text(0.012, 0.94, 'Top: three stretches, both measures.  Middle: every recording with >= 60 s of ball; then the ball around the switches the video finds (long logs only; thick = 11-06 and 11-11; "ball +0.5 s" = the ball switches later).\n'
             'Bottom: the axon result with the ball deciding what counts as running.', fontsize=9.5, color=INK2, va='top')
    fig.savefig(path, dpi=110); plt.close(fig); print('written', path)


def main():
    lines = []

    def log(s): print(s, flush=True); lines.append(s)

    log('VIDEO AGAINST BALL (ball running = above 30 mm/s)')
    res = behaviour_part(log)
    for kind in ('start', 'stop', 'pause'):
        off = np.concatenate([d[kind + '_off'] for d in res.values() if good(d)])
        n = sum(d[kind + '_n'] for d in res.values() if good(d))
        if len(off): log('  video %s: a ball switch within 5 s for %d of %d;  video minus ball median %+.2f s (middle half %+.2f to %+.2f)' % (kind, len(off), n, np.median(off), *np.percentile(off, [25, 75])))
    with open(os.path.join(OUT, 'agreement.csv'), 'w', newline='') as f:
        w = csv.writer(f); keys = ['covered_s', 'ball_pct', 'video_pct', 'agree', 'agree10', 'agree50', 'hit', 'rest', 'auc', 'lag', 'speed_running']
        w.writerow(['recording'] + keys + ['note'])
        for n, d in res.items(): w.writerow([sbf.label(n)] + ['%.3f' % d[k] for k in keys] + [d['why']])
    log('\nAXON RESULT, video against ball in the same recordings and stretches (number of switches in brackets)')
    ax_res = axon_part(res, log)
    open(os.path.join(OUT, 'results.txt'), 'w').write('\n'.join(lines) + '\n')
    pickle.dump((res, ax_res), open(SAVED, 'wb'))
    figure(res, ax_res, os.path.join(OUT, 'ball_check.png'))


if __name__ == '__main__':
    if sys.argv[1:] == ['figure']: figure(*pickle.load(open(SAVED, 'rb')), os.path.join(OUT, 'ball_check.png'))
    else: main()
