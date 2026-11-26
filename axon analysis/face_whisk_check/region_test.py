"""Which part of the picture follows the blind scores?  Motion energy of candidate regions in the rated clips against the user's whisker and face scores.
    python region_test.py <session> <my_ratings.csv>          (dlc-tf environment; needs the clips of rating_test.py make)
Exploratory: several regions compared on one set of ~32 clips, so the best one looks better than it will on new clips.
Output: ../plots/face_whisk_check/regions_<session>.(png|csv) and regions_map_<session>.png (where the regions are).
"""
import os
import sys

import cv2
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import rating_test as rt

# nose-relative boxes (dx0, dy0, dx1, dy1), placed on the whisker sweep envelope of RB22_261027_1138
REGIONS = {
    'W1 whiskers, front-lower fan': [(-230, 90, 0, 260)],
    'W2 whiskers, under the chin': [(60, 185, 280, 330)],
    'W1+W2 lower whiskers': [(-230, 90, 0, 260), (60, 185, 280, 330)],
    'G  upper box (current whisking)': [rt.fm.BOXES['front_top']],
    'W1+W2+G all whisker areas': [(-230, 90, 0, 260), (60, 185, 280, 330), rt.fm.BOXES['front_top']],
    'P  whisker pad (current "face motion")': [rt.fm.BOXES['pad']],
    'N  nose tip': [(-10, -50, 70, 70)],
    'J  jaw / chin skin': [(80, 70, 300, 150)],
    'N+J nose and jaw': [(-10, -50, 70, 70), (80, 70, 300, 150)],
}
COL = {'W1': '#22D3EE', 'W2': '#38BDF8', 'G ': '#4ADE80', 'P ': '#FB923C', 'N ': '#F472B6', 'J ': '#FACC15'}


def region_mean(s, me, boxes):
    """mean motion energy of the union of boxes, weighted by area"""
    tot, n = 0.0, 0
    for b in boxes:
        x0, y0 = s.ax - s.x0 + b[0], s.ay - s.y0 + b[1]
        x1, y1 = s.ax - s.x0 + b[2], s.ay - s.y0 + b[3]
        a = me[:, max(y0, 0):y1, max(x0, 0):x1]
        tot += a.mean(0).sum()
        n += a.shape[1] * a.shape[2]
    return tot / n


def boot(a, b, rng, n=2000):
    v = spearmanr(a, b)[0]
    d = [spearmanr(a[i], b[i])[0] for i in (rng.integers(0, len(a), len(a)) for _ in range(n))]
    return v, np.nanpercentile(d, 2.5), np.nanpercentile(d, 97.5)


def best_errors(x, y):
    cut, _, wrong = rt.best_cut(x, y)
    return cut, wrong


def main(name, ratings):
    s = rt.Session(name)
    key = pd.read_csv(os.path.join(s.out, 'KEY_do_not_open', 'answer_key.csv'))
    d = key.merge(pd.read_csv(ratings), on='clip')
    vals = {}
    for uid, g in key.groupby('uid'):
        me, f = s.motion(int(g.start_frame.iloc[0]), rt.CLIP_N)
        vals[uid] = {k: region_mean(s, me, v) for k, v in REGIONS.items()}
        if len(vals) % 8 == 0:
            print(len(vals), 'clips measured', flush=True)
    u = d[d.cant != 1].groupby('uid').agg(whisk=('whisk', 'mean'), face=('snout', 'mean'))
    u = u.join(pd.DataFrame(vals).T)
    out = rt.SCORE_OUT
    u.round(4).to_csv(os.path.join(out, 'regions_%s.csv' % name))

    rng = np.random.default_rng(0)
    w, face = u.whisk.values, u.face.values
    print('\n%d clips.  your whisker score vs your face score: rho %+.2f' % (len(u), spearmanr(w, face)[0]))
    print('\n%-40s %-24s %-24s %s' % ('region', 'vs your WHISKER score', 'vs your FACE score', 'clips wrong at the best cut (whisker score >=1 / >=2)'))
    rows = []
    for k in REGIONS:
        x = u[k].values
        a, b = boot(w, x, rng), boot(face, x, rng)
        e1, e2 = best_errors(x, w >= 1)[1], best_errors(x, w >= 2)[1]
        rows.append((k, a, b, e1, e2))
        print('%-40s %+.2f [%+.2f, %+.2f]     %+.2f [%+.2f, %+.2f]     %d / %d' % ((k,) + a + b + (e1, e2)))
    print('\nreference, no measurement at all (always answer "whisking"): wrong on %d / %d' % ((w < 1).sum(), (w < 2).sum()))

    fig, axs = plt.subplots(1, 2, figsize=(14, 5.6), sharey=True)
    y = np.arange(len(rows))
    for ax, i, title in ((axs[0], 1, 'against your WHISKER score'), (axs[1], 2, 'against your FACE (nose / jaw) score')):
        v = np.array([r[i] for r in rows])
        ax.errorbar(v[:, 0], y, xerr=[v[:, 0] - v[:, 1], v[:, 2] - v[:, 0]], fmt='o', color='#1F2937', capsize=3)
        ax.axvline(0, color='gray', lw=0.8)
        ax.set_xlim(-1, 1)
        ax.set_title(title)
        ax.set_xlabel('rank correlation (95% interval)')
    axs[0].set_yticks(y)
    axs[0].set_yticklabels([r[0] for r in rows])
    axs[0].invert_yaxis()
    fig.suptitle('%s: which region follows the blind scores? (%d clips)' % (name, len(u)))
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'regions_%s.png' % name), dpi=120)
    plt.close(fig)

    # where the regions are, on the frame and on the whisker sweep envelope of one strong-whisking clip
    top = d[(d.whisk == 3)].start_frame.iloc[1]
    f = s.frames(int(top), rt.CLIP_N)
    g = np.stack([cv2.GaussianBlur(x.astype(np.float32), (0, 0), 1.0) for x in f])
    hp = np.stack([x - cv2.GaussianBlur(x, (0, 0), 6) for x in g])
    x0, y0 = s.ax - s.x0, s.ay - s.y0
    ext = (-x0, f.shape[2] - x0, f.shape[1] - y0, -y0)
    fig, axs = plt.subplots(1, 2, figsize=(16, 7))
    for ax, img, title in ((axs[0], rt.show(f[75]), 'one frame'), (axs[1], np.clip(hp.max(0) - np.median(hp, 0), 0, 25), 'where the whiskers swept during 3 s')):
        ax.imshow(img, cmap='gray', extent=ext)
        ax.set_title(title)
        ax.set_xticks([])
        ax.set_yticks([])
        for k, boxes in REGIONS.items():
            tag = k[:2]
            if tag not in COL or '+' in k:
                continue
            b = boxes[0]
            ax.add_patch(plt.Rectangle((b[0], b[1]), b[2] - b[0], b[3] - b[1], fill=False, ec=COL[tag], lw=2))
            ax.text(b[0] + 4, b[1] - 4, tag.strip(), color=COL[tag], fontsize=15, fontweight='bold')
    fig.suptitle('%s: G = current "whisking" box, P = current "face motion" box, W1 / W2 = lower whisker fans, N = nose tip, J = jaw' % name)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'regions_map_%s.png' % name), dpi=110)
    plt.close(fig)


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
