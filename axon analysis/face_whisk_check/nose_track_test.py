"""Does tracked movement of the nose tip / jaw follow the blind face score?  Template matching in the rated clips; the eye region tracks head movement.
    python nose_track_test.py <session> <my_ratings.csv>          (dlc-tf environment; needs the key of rating_test.py make)
Exploratory (many measures, one set of clips).  Patches are nose-relative and were placed on RB22_261027_1138.
Output: ../plots/face_whisk_check/nose_track_<session>.csv (per clip) and a printed table.
"""
import os
import sys

import cv2
import numpy as np
import pandas as pd
from scipy.ndimage import uniform_filter1d
from scipy.stats import spearmanr

import rating_test as rt

PATCH = {'nose': (-15, -45, 75, 65), 'jaw': (90, 60, 250, 150), 'eye': (260, -150, 390, -50)}
SEARCH = 14                                     # px around the patch


def peak(res):
    """sub-pixel position of the best match"""
    _, _, _, (x, y) = cv2.minMaxLoc(res)
    out = []
    for p, n, take in ((x, res.shape[1], lambda i: res[y, i]), (y, res.shape[0], lambda i: res[i, x])):
        if 0 < p < n - 1:
            a, b, c = take(p - 1), take(p), take(p + 1)
            den = a - 2 * b + c
            out.append(p + (0.5 * (a - c) / den if abs(den) > 1e-9 else 0.0))
        else:
            out.append(float(p))
    return out


def track(s, start):
    """position (px, per frame) of every patch in the clip that starts at `start`"""
    f = s.frames(start, rt.CLIP_N)
    blur = np.stack([cv2.GaussianBlur(x, (0, 0), 1.0) for x in f]).astype(np.float32)
    x0, y0 = s.ax - s.x0, s.ay - s.y0
    pos = {}
    for k, b in PATCH.items():
        sl = (slice(y0 + b[1], y0 + b[3]), slice(x0 + b[0], x0 + b[2]))
        template = np.median(blur[:, sl[0], sl[1]], 0).astype(np.float32)
        big = (slice(sl[0].start - SEARCH, sl[0].stop + SEARCH), slice(sl[1].start - SEARCH, sl[1].stop + SEARCH))
        p = np.array([peak(cv2.matchTemplate(fr[big], template, cv2.TM_CCOEFF_NORMED)) for fr in blur])
        pos[k] = uniform_filter1d(p - SEARCH, 3, axis=0)
    return pos


def main(name, ratings):
    s = rt.Session(name)
    key = pd.read_csv(os.path.join(s.out, 'KEY_do_not_open', 'answer_key.csv'))
    d = key.merge(pd.read_csv(ratings), on='clip')
    speed = lambda p: float(np.median(np.hypot(*np.diff(p, axis=0).T)))        # px per frame
    excursion = lambda p: float(np.sqrt(p.var(0).sum()))                       # px, spread of positions
    rows = {}
    for uid, g in key.groupby('uid'):
        pos = track(s, int(g.start_frame.iloc[0]))
        v = {}
        for k in PATCH:
            v[k + ' speed'], v[k + ' excursion'] = speed(pos[k]), excursion(pos[k])
        for k in ('nose', 'jaw'):                                              # relative to the head
            v[k + ' minus eye, speed'], v[k + ' minus eye, excursion'] = speed(pos[k] - pos['eye']), excursion(pos[k] - pos['eye'])
        rows[uid] = v
    u = d[d.cant != 1].groupby('uid').agg(whisk=('whisk', 'mean'), face=('snout', 'mean')).join(pd.DataFrame(rows).T)
    u.to_csv(os.path.join(rt.SCORE_OUT, 'nose_track_%s.csv' % name))
    rng = np.random.default_rng(0)

    def boot(a, b):
        q = [spearmanr(a[i], b[i])[0] for i in (rng.integers(0, len(a), len(a)) for _ in range(2000))]
        return spearmanr(a, b)[0], np.nanpercentile(q, 2.5), np.nanpercentile(q, 97.5)

    print('%-28s %-24s %-24s %s' % ('measure (px, per clip)', 'vs your FACE score', 'vs your WHISKER score', 'median by face score 0 / 1 / 2 / 3'))
    for k in next(iter(rows.values())):
        x = u[k].values
        med = ' / '.join('%.2f' % u[k][u.face.round() == i].median() for i in range(4))
        print('%-28s %+.2f [%+.2f, %+.2f]     %+.2f [%+.2f, %+.2f]     %s' % ((k,) + boot(u.face.values, x) + boot(u.whisk.values, x) + (med,)))


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
