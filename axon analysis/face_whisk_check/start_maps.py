"""Where the image moves, and how much, grouped by YOUR answers in the second check (start_check.py).   Read-only on the data.
    python start_maps.py
Heatmaps from the maps saved with each clip (motion energy, mean over the 1 s after the dot); numbers from the whisker csv boxes.  One row per recording, one colour scale
per row (the videos differ in brightness, so colours are not comparable between rows).  Output: ../plots/face_whisk_check/starts/.
"""
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

import movement_classes as mc
import rating_test as rt
import start_check as sc

KEY = os.path.join(sc.FOLDER, 'KEY_do_not_open')
BOXES = (('front_top', 'whisker box', 'lime'), ('pad', 'pad box', 'orange'), ('fan_down', 'lower (jaw / paw) box', 'cyan'))
GROUPS = (('start: "whiskers"', lambda d: (d.kind == 'start') & (d.answer == 'whiskers')),
          ('any clip: "paw / grooming"', lambda d: d.answer == 'paw'),
          ('any clip: "mouth"', lambda d: d.answer == 'mouth'),
          ('quiet clip: "nose only"', lambda d: (d.kind == 'quiet') & (d.answer == 'nose')),
          ('quiet clip: "still"', lambda d: (d.kind == 'quiet') & (d.answer == 'still')))


def auc(a, b):
    """chance that a value from a is above one from b (0.5 = no separation)"""
    a, b = np.asarray(a)[:, None], np.asarray(b)[None, :]
    return float(((a > b) + 0.5 * (a == b)).mean())


def main():
    d = pd.read_csv(os.path.join(sc.OUT, 'check_answers.csv')).drop_duplicates('uid')
    maps = np.load(os.path.join(KEY, 'clip_maps.npz'))
    fig, axs = plt.subplots(len(sc.SESSIONS), len(GROUPS), figsize=(19, 3.2 * len(sc.SESSIONS)))
    values = []
    for row, name in zip(axs, sc.SESSIONS):
        v = rt.Session(name)
        v.frames(1000, 1)                                       # sets the crop corner, needed for the boxes
        g = d[d.session == name]
        picks = [g[f(g)] for _, f in GROUPS]
        stack = lambda t: np.mean([maps[c + '_after'].astype(float) for c in t['clip']], axis=0)
        floor = 1.6 * np.median([np.median(maps[c + '_before']) for c in g['clip'][g.kind == 'quiet']])      # a little above camera noise
        top = np.percentile(stack(picks[0]), 99)
        back = np.mean([maps[c + '_frame'].astype(float) for c in g['clip']], axis=0)
        for ax, (title, _), t in zip(row, GROUPS, picks):
            ax.imshow(back, cmap='gray', vmin=20, vmax=140)
            if len(t):
                m = stack(t)
                im = ax.imshow(np.ma.masked_less(m, floor), cmap='inferno', vmin=floor, vmax=max(top, floor + 0.1), alpha=0.75)
            for k, _, col in BOXES:
                x0, y0, x1, y1 = (c / 2 for c in v.box(k))
                ax.add_patch(plt.Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False, ec=col, lw=0.8))
            ax.set_xlim(0, back.shape[1])
            ax.set_ylim(back.shape[0], 0)
            ax.set_title('%s  (n = %d)' % (title, len(t)), fontsize=10)
            ax.set_xticks([])
            ax.set_yticks([])
        row[0].set_ylabel(name.replace('Animal', ''), fontsize=11)
        for k, _, _ in BOXES:                                   # box motion, 1 s after the dot, x the recording's quiet level
            trace = gaussian_filter1d(v.me[k], mc.fm.SMOOTH_SIGMA_FRAMES)
            rest = np.percentile(trace, 10)
            for r in g.itertuples():
                values.append(dict(clip=r.clip, box=k, x=trace[r.point:r.point + mc.FPS].mean() / rest))
        print(name, 'done', flush=True)
    fig.suptitle('How much the image moves in the 1 s after the dot (bright = more; one colour scale per row)\nboxes: green = whisker, orange = pad, cyan = lower (jaw / paw)')
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(os.path.join(sc.OUT, 'where_it_moves.png'), dpi=90)

    t = pd.DataFrame(values).pivot(index='clip', columns='box', values='x').reset_index().merge(d, on='clip')
    lines = ['Box motion in the 1 s after the dot, as a multiple of the recording\'s quiet level (10th percentile); median over clips',
             '%-28s %4s' % ('group', 'n') + ''.join('%24s' % label for _, label, _ in BOXES)]
    for title, f in GROUPS:
        g = t[f(t)]
        lines.append('%-28s %4d' % (title, len(g)) + ''.join('%24.2f' % g[k].median() for k, _, _ in BOXES))
    nose, still = t[GROUPS[3][1](t)], t[GROUPS[4][1](t)]
    lines += ['', 'Quiet clips, "nose only" against "still": chance that a nose clip has more motion than a still clip (0.5 = cannot be told apart, 1 = fully)'] + [
        '  %-24s %.2f' % (label, auc(nose[k], still[k])) for k, label, _ in BOXES]
    lines += ['Few clips, and looked at after the answers: a hint, not a test.']
    print('\n'.join(lines))
    open(os.path.join(sc.OUT, 'where_it_moves.txt'), 'w', encoding='utf-8').write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
