"""Paw-motion threshold of RB22 and RB23, from their own ball logs  (no axon data)

    miniforge3\\python.exe -B calibrate_mice.py         (needs paw_motion.py RB22 RB23)
RULE (fixed before looking): per mouse, the threshold with the best balanced accuracy (ball > 30 mm/s = running) pooled over its recordings with >= 600 s of
ball; if a mouse has none, over all with >= 60 s.  The RB24 value (2.89) is reported next to it.  Camera and 2P clocks: a lag far from 0 marks a bad pairing.
Writes 2P_cache/state_by_field/paw_thresholds.json
"""
import os, json
import numpy as np
from scipy import ndimage as ndi
import sbf
import running as RUN
import paw_motion
import ball_check as BC


def load(name):
    X = sbf.xs_vars(name, ['tca', 'tcam']); t0 = float(np.atleast_1d(X['tca'])[0]); tc = np.asarray(X['tcam'], float) - t0
    fps = 1.0 / np.median(np.diff(tc))
    v = np.load(paw_motion.cache_path(name)).astype(float); n = min(len(v), len(tc))
    paw = np.full(len(tc), np.nan); paw[:n] = v[:n]; paw = ndi.gaussian_filter1d(np.where(np.isfinite(paw), paw, np.nanmedian(paw)), 0.5 * fps)
    sp, cov = BC.ball_speed(name, tc, t0, fps)
    return len(v) - len(tc), tc, fps, paw, sp, cov


def balanced(paw, ball, thr): return 0.5 * (np.mean(paw[ball] > thr) + np.mean(paw[~ball] <= thr))


if __name__ == '__main__':
    out = {}
    for mouse in ('RB22', 'RB23'):
        pool = {'long': [], 'any': []}
        print('==', mouse)
        for s in sorted((d for d in os.listdir(os.path.join(paw_motion.ROOT, 'Animal' + mouse)) if os.path.isfile(paw_motion.cache_path(d))), key=lambda s: s.split('_')[-2:]):
            try:
                X = sbf.xs_vars(s, ['tcam']); n_cam = np.atleast_1d(np.asarray(X.get('tcam', []), float)).size
            except StopIteration: print('  %s: no behaviour export' % sbf.label(s)); continue
            if abs(n_cam - len(np.load(paw_motion.cache_path(s)))) > 5: print('  %s: %d camera times for %d video frames - cannot be timed' % (sbf.label(s), n_cam, len(np.load(paw_motion.cache_path(s))))); continue
            df, tc, fps, paw, sp, cov = load(s)
            q = np.percentile(paw, [2, 50, 98]); line = '  %s  video-camera frames %+d  paw 2/50/98 %% %.2f %.2f %.2f' % (sbf.label(s), df, *q)
            if sp is None or cov.sum() < 60 * fps: print(line + '  | no ball'); continue
            ball = RUN.clean(sp > 30.0, fps)[cov]; p = paw[cov]
            line += '  | ball %5.0f s, running %3.0f %%' % (cov.sum() / fps, 100 * ball.mean())
            if 0.02 < ball.mean() < 0.98:
                cand = np.quantile(p, np.linspace(0.02, 0.98, 97)); acc = [balanced(p, ball, c) for c in cand]
                line += '  AUC %.3f  best %.2f (%.2f)  at 2.89: %.2f, agree %.2f  lag %+.2f s' % (BC.auc(paw[cov & (sp > 50)], paw[cov & (sp < 10)]), cand[int(np.argmax(acc))], max(acc), balanced(p, ball, 2.89),
                                                                                         np.mean((p > 2.89) == ball), BC.best_lag(paw, np.log1p(sp), cov, fps))
                pool['any'].append((p, ball))
                if cov.sum() >= 600 * fps: pool['long'].append((p, ball))
            print(line, flush=True)
        use = pool['long'] or pool['any']
        p = np.concatenate([a for a, _ in use]); b = np.concatenate([a for _, a in use])
        cand = np.quantile(p, np.linspace(0.02, 0.98, 193)); acc = [balanced(p, b, c) for c in cand]; thr = float(cand[int(np.argmax(acc))])
        out[mouse] = thr
        print('  %s threshold %.2f (balanced accuracy %.2f, %d %s logs);  with 2.89: %.2f' % (mouse, thr, max(acc), len(use), 'long' if pool['long'] else 'short', balanced(p, b, 2.89)))
    json.dump(out, open(RUN.THR_FILE, 'w'))
    print('written', RUN.THR_FILE, out)
