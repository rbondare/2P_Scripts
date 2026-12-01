"""Part 2 of the quiet-state check (2026-11-30): which pad-motion measure agrees best with the user's blind video labels, ACROSS recordings?   No axon data is read.
    any python with numpy / scipy, after video_survey.py:  python label_check.py

Candidate measures of a window (m = geometric mean of the per-frame pad motion energy), fixed before any score was computed:
    raw       m                                            (the current definition, gray levels per frame)
    contrast  m / edge strength of the pad box             (same movement, flatter picture -> smaller m)
    floor     m / 1st percentile of the recording's frames (relative to the recording's stillest moments)
    vigorous  m / 95th percentile of the recording's 1 s smoothed trace (relative to its strong movement)
Labels, two families scored separately because the clips were chosen differently:
    A  "whisking y / n" clips (three sets): chosen without the pad box.   n = still, y = moving.   n only means "not whisking".
    B  start_check and class_check: still / nose = still (user's decision), whiskers / mouth / paw / chewing = moving.
       These clips were chosen with a pad rule RELATIVE to each recording, which can favour the relative measures.
Score: balanced accuracy with the threshold learned on the OTHER recordings (leave one recording out), mean of the two families.
Choice rule, fixed in advance: the best score wins, but raw is kept unless another measure beats it by more than 0.02.
"""
import csv
import os

import numpy as np
from scipy.ndimage import gaussian_filter1d

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(os.path.dirname(HERE)), 'plots', 'state_trends', 'quiet_check')
DLC = r'C:\Users\rbondarenko\DLC'
XS = r'C:\Users\rbondarenko\2P_cache\xs'
MEASURES = ('raw', 'contrast', 'floor', 'vigorous')


def rows(*p):
    return list(csv.DictReader(open(os.path.join(DLC, *p))))


def labels():
    """list of (family, set, session, first frame, last frame, 'still' | 'moving', detail)"""
    out = []
    for d, secs in (('whisking_check', 5), ('whisking_check_h264', 5), ('whisking_check_h264_strat', 3)):
        key = {r['clip']: r for r in rows(d, 'clips', 'answer_key.csv')}
        for line in open(os.path.join(DLC, d, 'clips', 'your_answers.csv')).read().split()[0:]:
            if not line.startswith('clip_'):
                continue
            clip, ans = line.split(',')[0], line.split(';')[-1].strip()
            if ans in ('y', 'n'):
                a = int(round(float(key[clip]['start_s']) * 50))
                out.append(('A', d, key[clip]['session'], a, a + secs * 50, 'moving' if ans == 'y' else 'still', ans))
    for d, ansfile, col in (('start_check', 'my_starts_2026-11-26.csv', 'answer'), ('class_check', 'my_classes_2026-11-26.csv', 'answer')):
        key = {r['clip']: r for r in rows(d, 'KEY_do_not_open', 'answer_key.csv')}
        got = {}
        for r in rows(d, ansfile):
            k = key[r['clip']]
            got.setdefault(k['uid'], []).append((r[col], k))
        for v in got.values():
            kind = {('still' if a in ('still', 'nose', 'quiet') else 'moving' if a in ('whiskers', 'whisking', 'mouth', 'paw', 'other', 'chewing') else 'drop') for a, _ in v}
            if len(kind) != 1 or 'drop' in kind:          # repeats that disagree, head, unsure, twitch (< 0.5 s, shorter than the window)
                continue
            a, k = v[0]
            p = int(k['point'])
            out.append(('B', d, k['session'], p, p + 50, kind.pop(), a))
    return out


def auc(still, moving):
    a, b = np.asarray(moving)[:, None], np.asarray(still)[None, :]
    return float(((a > b) + 0.5 * (a == b)).mean())


def best_threshold(v, y):
    """threshold (on log values) with the best balanced accuracy; middle of the best range"""
    s = np.unique(v)
    cuts = (s[1:] + s[:-1]) / 2
    acc = np.array([(np.mean(v[y] > c) + np.mean(v[~y] <= c)) / 2 for c in cuts])
    best = np.flatnonzero(acc >= acc.max() - 1e-12)
    return float(cuts[best[len(best) // 2]])


def main():
    Z = np.load(os.path.join(r'C:/Users/rbondarenko/2P_cache/quiet_check', 'survey.npz'), allow_pickle=True)
    S, usable = Z['store'].item(), [str(u) for u in Z['usable']]
    norm = {}
    for name, r in S.items():
        sm = gaussian_filter1d(np.log(np.maximum(r['pad_me'].astype(float), 1e-6)), 50)
        r['smooth'] = sm
        norm[name] = dict(raw=1.0, contrast=r['pad_edge'], floor=r['floor'], vigorous=float(np.exp(np.percentile(sm, 95))))
    L = [x for x in labels() if x[2] in S]
    missing = sorted({x[2] for x in labels()} - set(S))
    val = lambda x, m: float(np.mean(np.log(np.maximum(S[x[2]]['pad_me'][x[3]:x[4]], 1e-6))) - np.log(norm[x[2]][m]))
    lines = ['Labelled windows used: %d (family A %d, family B %d) from %d recordings%s' % (
        len(L), sum(x[0] == 'A' for x in L), sum(x[0] == 'B' for x in L), len({x[2] for x in L}), '; no video / csv for %s' % missing if missing else '')]
    for fam in 'AB':
        g = [x for x in L if x[0] == fam]
        lines.append('  family %s: %d still, %d moving' % (fam, sum(x[5] == 'still' for x in g), sum(x[5] == 'moving' for x in g)))
    score, preds = {}, {}
    lines += ['', '%-9s %6s | %-34s | %-34s | %s' % ('measure', '', 'family A (whisking y/n)', 'family B (still vs movement)', 'mean held-out'),
              '%-9s %6s | %9s %9s %12s  | %9s %9s %12s  |' % ('', '', 'AUC all', 'AUC within', 'held-out acc', 'AUC all', 'AUC within', 'held-out acc')]
    for m in MEASURES:
        cells, held = [], []
        for fam in 'AB':
            g = [x for x in L if x[0] == fam]
            v = np.array([val(x, m) for x in g]); y = np.array([x[5] == 'moving' for x in g]); who = np.array([x[2] for x in g])
            within = [(auc(v[(who == s) & ~y], v[(who == s) & y]), ((who == s) & ~y).sum() * ((who == s) & y).sum()) for s in np.unique(who)
                      if ((who == s) & ~y).any() and ((who == s) & y).any()]
            pred = np.zeros(len(g), bool)
            for s in np.unique(who):
                te = who == s
                pred[te] = v[te] > best_threshold(v[~te], y[~te])
            acc = (np.mean(pred[y]) + np.mean(~pred[~y])) / 2
            preds[m, fam] = (pred, y, who)
            held.append(acc)
            cells.append('%9.2f %9.2f %12.2f ' % (auc(v[~y], v[y]), np.average([a for a, _ in within], weights=[w for _, w in within]), acc))
        score[m] = float(np.mean(held))
        lines.append('%-9s %6s | %s | %s | %.3f' % (m, '', cells[0], cells[1], score[m]))
    best = max(score, key=score.get)
    chosen = best if score[best] > score['raw'] + 0.02 else 'raw'
    lines += ['', 'Best measure: %s (%.3f); raw %.3f.  By the rule fixed in advance: use %s.' % (best, score[best], score['raw'], chosen)]

    # is a difference from raw larger than chance?  resample recordings (the held-out calls stay as they are)
    rng = np.random.default_rng(5)
    names = np.unique(np.concatenate([preds['raw', f][2] for f in 'AB']))
    boot = {m: [] for m in MEASURES}
    for _ in range(4000):
        pick = rng.choice(names, len(names))
        for m in MEASURES:
            acc = []
            for fam in 'AB':
                pred, y, who = preds[m, fam]
                idx = np.concatenate([np.flatnonzero(who == s) for s in pick])
                acc.append((np.mean(pred[idx][y[idx]]) + np.mean(~pred[idx][~y[idx]])) / 2)
            boot[m].append(np.mean(acc))
    lines += ['', 'Held-out score minus raw, 95 % interval over resampled recordings:'] + [
        '  %-9s %+.3f  (%+.3f .. %+.3f)' % ((m, score[m] - score['raw']) + tuple(np.nanpercentile(np.array(boot[m]) - np.array(boot['raw']), [2.5, 97.5]))) for m in MEASURES[1:]]
    # error counts per family: the current fixed rule next to each measure's held-out calls
    lines += ['', 'Errors per family (moving called quiet, still called active):', '%-22s %-22s %-22s' % ('', 'family A', 'family B')]
    for m in ('current 1.65',) + MEASURES:
        cells = []
        for fam in 'AB':
            g = [x for x in L if x[0] == fam]
            y = np.array([x[5] == 'moving' for x in g])
            pred = np.array([val(x, 'raw') > 0.5 for x in g]) if m == 'current 1.65' else preds[m, fam][0]
            cells.append('%d of %d, %d of %d' % ((~pred & y).sum(), y.sum(), (pred & ~y).sum(), (~y).sum()))
        lines.append('%-22s %-22s %-22s' % (m, cells[0], cells[1]))
    # where each measure is wrong (held-out thresholds), both families together
    lines += ['', 'Wrong calls with held-out thresholds: moving called quiet, still called active', '%-18s %s' % ('recording', ''.join('%18s' % m for m in MEASURES))]
    tot = {m: np.zeros(4, int) for m in MEASURES}
    for s in names:
        cells, wrong = [], 0
        for m in MEASURES:
            c = np.zeros(4, int)
            for fam in 'AB':
                pred, y, who = preds[m, fam]
                k = who == s
                c += [(~pred[k] & y[k]).sum(), y[k].sum(), (pred[k] & ~y[k]).sum(), (~y[k]).sum()]
            tot[m] += c
            wrong += c[0] + c[2]
            cells.append('%18s' % ('%d/%d  %d/%d' % tuple(c)))
        if wrong:
            lines.append('%-18s %s' % (str(s).replace('Animal', ''), ''.join(cells)))
    lines.append('%-18s %s' % ('ALL', ''.join('%18s' % ('%d/%d  %d/%d' % tuple(tot[m])) for m in MEASURES)))

    # thresholds on all labels, each family weighted equally
    thr = {}
    for m in MEASURES:
        t = []
        for fam in 'AB':
            g = [x for x in L if x[0] == fam]
            t.append(best_threshold(np.array([val(x, m) for x in g]), np.array([x[5] == 'moving' for x in g])))
        thr[m] = float(np.mean(t))
        lines.append('threshold %-9s family A %.3f, family B %.3f, used %.3f%s' % (m, np.exp(t[0]), np.exp(t[1]), np.exp(thr[m]), ' gray levels' if m == 'raw' else ''))

    # the current rule (raw, 1.65) against the labels, per recording
    lines += ['', 'Current rule (quiet = below 1.65 gray levels) against the labels, per recording (both families):',
              '%-24s %-22s %-26s %s' % ('recording', 'still called active', 'moving called quiet', 'median still window, gray levels')]
    for s in sorted({x[2] for x in L}):
        g = [x for x in L if x[2] == s]
        st = [val(x, 'raw') for x in g if x[5] == 'still']; mv = [val(x, 'raw') for x in g if x[5] == 'moving']
        lines.append('%-24s %-22s %-26s %s' % (s.replace('Animal', ''), '%d of %d' % (sum(v >= 0.5 for v in st), len(st)), '%d of %d' % (sum(v < 0.5 for v in mv), len(mv)),
                                               '%.2f' % np.exp(np.median(st)) if st else '-'))

    # quiet time of every usable recording under every measure
    table = []
    for name in usable:
        r = S[name]
        row = dict(session=name.replace('Animal', ''), codec=r['codec'], pad_edge=round(r['pad_edge'], 2), floor_p1=round(r['floor'], 2),
                   vigorous_p95=round(norm[name]['vigorous'], 2), quiet_pct_current=round(100 * float(np.mean(r['smooth'] < 0.5)), 1))
        for m in MEASURES:
            row['quiet_pct_' + m] = round(100 * float(np.mean(r['smooth'] - np.log(norm[name][m]) <= thr[m])), 1)
        table.append(row)
    with open(os.path.join(OUT, 'quiet_time.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(table[0]))
        w.writeheader()
        w.writerows(table)
    lines += ['', 'Quiet time (%% of the recording): current 1.65 rule, then each measure with its label-based threshold',
              '%-18s %-6s %6s %6s %6s | %8s %6s %9s %6s %9s' % ('recording', 'codec', 'edge', 'floor', 'p95', 'current', 'raw', 'contrast', 'floor', 'vigorous')]
    for t in table:
        lines.append('%-18s %-6s %6.2f %6.2f %6.2f | %8.1f %6.1f %9.1f %6.1f %9.1f' % (t['session'], t['codec'], t['pad_edge'], t['floor_p1'], t['vigorous_p95'], t['quiet_pct_current'],
                                                                                    t['quiet_pct_raw'], t['quiet_pct_contrast'], t['quiet_pct_floor'], t['quiet_pct_vigorous']))
    e = np.array([S[n]['pad_edge'] for n in usable]); p = np.array([norm[n]['vigorous'] for n in usable])
    lines += ['', 'Across the %d usable recordings, strong-movement level (p95) against pad edge strength: r = %.2f' % (len(usable), np.corrcoef(e, p)[0, 1])]
    # the analysis cache must hold the same trace as the video csv
    import scipy.io as sio
    bad = []
    for n in usable:
        x = sio.loadmat(os.path.join(XS, n + '_xs.mat'), variable_names=['FacePadME'])['FacePadME'].ravel()
        v = S[n]['pad_me']
        if len(x) != len(v) or np.nanmax(np.abs(x - v)) > 1e-3:
            bad.append('%s (%d vs %d frames)' % (n, len(x), len(v)))
    lines += ['Analysis cache FacePadME equals the video csv in %d of %d recordings%s' % (len(usable) - len(bad), len(usable), '; differs: ' + ', '.join(bad) if bad else '')]
    text = '\n'.join(lines)
    print(text)
    open(os.path.join(OUT, 'label_check.txt'), 'w', encoding='utf-8').write(text + '\n')
    np.savez(os.path.join(OUT, 'thresholds.npz'), **{m: thr[m] for m in MEASURES})


if __name__ == '__main__':
    main()
