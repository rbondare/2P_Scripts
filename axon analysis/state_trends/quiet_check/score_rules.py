"""How good are the still / moving LABELS themselves, second by second?  (2026-12-01, after watching check_videos.py)
The user chose the 60 ms bout rule the same day; it is quiet_cut.moving_frames, and the state pages use it in 0.2 s steps ("pages" below).
    suite2p_venv python:  python score_rules.py        (read-only on the data, no axon data)
label_check.py scored the cut-off on the average of each hand-labelled clip; until 12-01 the state pages labelled time with a 1 s Gaussian on log values,
which was never scored.  Here every way of smoothing keeps the same cut-off and is compared with
  1) the user's blind video labels (window = still if most of its frames are labelled still),
  2) short bursts: share of the time labelled still in which the 0.3 s mean of the pad motion is above the cut-off.
Output: plots/state_trends/quiet_check/rules_score.txt and rules_examples.png
"""
import os
import sys

import matplotlib
import numpy as np
from scipy.ndimage import gaussian_filter1d, uniform_filter1d

matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import check_videos as cv
import label_check as lc
import video_survey as vs

FPS = cv.FPS
RULES = [('old', 'until 12-01 (Gaussian SD 1 s, log)'),
         ('log025', 'Gaussian SD 0.25 s, log'),
         ('mean1', '1 s running mean'),
         ('mean05', '0.5 s running mean'),
         ('bout', '60 ms, bouts / pauses >= 0.3 s'),
         ('pages', 'the same in 0.2 s steps (pages now)')]
EXAMPLES = ['06', '12', '14', '20', '27', '29']


def still_by(rule, d):
    x = d['stored']
    if rule == 'bout':
        return d['still']
    if rule == 'pages':
        return d['page_still']
    if rule == 'old':
        return d['old_still']
    if rule == 'log025':
        return np.exp(gaussian_filter1d(np.log(np.maximum(x, 1e-6)), 0.25 * FPS)) < d['cut']
    return uniform_filter1d(x, FPS if rule == 'mean1' else FPS // 2) < d['cut']


def main():
    survey = {r['session']: r for r in vs.read_csv()}
    usable = sorted(n for n, r in survey.items() if r['usable'] == '1')
    labels = lc.labels()
    data, skipped = {}, set()
    for name in sorted(set(usable) | {x[2] for x in labels}):
        try:
            data[name] = cv.load(name)
        except (OSError, StopIteration, KeyError):
            skipped.add(name)
    out = ['Same cut-off for every rule: min(1.65, 1.10 x pad contrast) gray levels.', '']
    still = {(r, n): still_by(r, data[n]) for r, _ in RULES for n in data}
    use = [x for x in labels if x[2] in data]
    out.append('1) Against your blind video labels (%d of %d labelled windows; no analysis cache for %s)' % (
        len(use), len(labels), ', '.join(sorted(s.replace('Animal', '') for s in skipped)) or 'none'))
    out.append('   clips of 1 s = still / movement labels; clips of 3-5 s = whisking yes / no labels (no = not whisking)')
    out.append('%-42s %-34s %-34s %s' % ('', '1 s clips', '3-5 s clips', 'balanced accuracy'))
    out.append('%-42s %-17s %-16s %-17s %-16s' % ('rule', 'moving -> still', 'still -> moving', 'moving -> still', 'still -> moving'))
    for rule, text in RULES:
        cells, acc = [], []
        for fam in 'BA':
            mv, st = [], []
            for f, _, name, a, b, truth, _ in use:
                if f != fam:
                    continue
                off = data[name]['off']
                called = bool(still[rule, name][max(a - off, 0):b - off].mean() > 0.5)
                (mv if truth == 'moving' else st).append(called)
            cells += ['%d of %d' % (sum(mv), len(mv)), '%d of %d' % (len(st) - sum(st), len(st))]
            acc.append((1 - np.mean(mv) + np.mean(st)) / 2)
        out.append('%-42s %-17s %-16s %-17s %-16s %.2f / %.2f' % (text, *cells, *acc))
    out += ['', '2) Bursts inside "still" (all %d usable recordings, every frame)' % len(usable),
            '%-42s %-22s %s' % ('rule', 'time labelled still', 'of that, in a burst')]
    burst = {n: uniform_filter1d(data[n]['stored'], int(0.3 * FPS)) > data[n]['cut'] for n in usable}
    for rule, text in RULES:
        n_all = sum(data[n]['ok'].sum() for n in usable)
        n_still = sum((still[rule, n] & data[n]['ok']).sum() for n in usable)
        n_burst = sum((still[rule, n] & data[n]['ok'] & burst[n]).sum() for n in usable)
        out.append('%-42s %5.1f %%                %5.1f %%' % (text, 100 * n_still / n_all, 100 * n_burst / n_still))
    out += ['', 'Time labelled still per recording (%): ' + ', '.join(r for r, _ in RULES)]
    out[-1:-1] = ['3) Still stretches of 6 s or more, and switches between still and moving']
    for rule, text in RULES:
        long = [(b - a) / FPS for n in usable for a, b, s in cv.runs(still[rule, n] & data[n]['ok']) if s and b - a >= 6 * FPS]
        switches = sum(np.count_nonzero(np.diff(still[rule, n].astype(int))) for n in usable) / (sum(data[n]['n'] for n in usable) / FPS / 60)
        out.insert(-1, '%-42s %4d stretches (%3.0f min) | %4.1f switches per minute' % (text, len(long), sum(long) / 60, switches))
    for n in usable:
        out.append('  %-18s %s' % (n.replace('Animal', ''), ''.join('%7.1f' % (100 * still[r, n][data[n]['ok']].mean()) for r, _ in RULES)))
    print('\n'.join(out))
    open(os.path.join(vs.OUT, 'rules_score.txt'), 'w', encoding='utf-8').write('\n'.join(out) + '\n')

    # the same clips as the videos, with the labels of each rule as strips under the trace
    clips = {'%02d' % c['num']: c for c in cv.plan()}
    fig, axes = plt.subplots(len(EXAMPLES), 1, figsize=(13, 3.0 * len(EXAMPLES)), sharex=True)
    for key, ax in zip(EXAMPLES, axes):
        c = clips[key]
        sl = slice(c['first'], c['first'] + cv.N)
        t = np.arange(cv.N) / FPS
        ax.plot(t, c['stored'], color='#6B7280', lw=0.6)
        ax.plot(t, data[c['name']]['old_smooth'][sl], color='black', lw=1.8)
        ax.axhline(c['cut'], color='#B91C1C', lw=1.0, ls='--')
        for i, (rule, label) in enumerate(RULES):
            q = still[rule, c['name']][sl]
            y0 = -1.0 - 0.9 * i
            for a, b, s in cv.runs(q):
                ax.fill_between([a / FPS, b / FPS], y0, y0 + 0.75, color='#3B82F6' if s else '#FB923C', lw=0)
            ax.text(-0.1, y0 + 0.37, label, ha='right', va='center', fontsize=7.5)
        ax.set_ylim(-1.0 - 0.9 * (len(RULES) - 1) - 0.1, 7)
        ax.set_yticks([0, 2, 4, 6])
        ax.set_xlim(0, cv.N / FPS)
        ax.set_title('clip %s   %s' % (key, c['title']), fontsize=9, loc='left')
    axes[-1].set_xlabel('time in clip (s)')
    fig.suptitle('Strips: blue = still, orange = moving, for each way of smoothing (same cut-off).  Grey = every frame, black = what the state pages used until 12-01.', fontsize=10)
    fig.tight_layout(rect=(0.14, 0, 1, 0.98))
    fig.savefig(os.path.join(vs.OUT, 'rules_examples.png'), dpi=100)


if __name__ == '__main__':
    main()
