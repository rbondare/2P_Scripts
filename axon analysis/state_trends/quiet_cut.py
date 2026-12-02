"""The face still / moving rule: the cut-off of a recording (2026-11-30) and the labels (2026-12-01).

moving = whisker-pad motion energy (gray levels per camera frame), Gaussian-smoothed over 60 ms (SD, 3 frames), at or above the cut-off; pauses shorter than
0.3 s are joined, then bouts shorter than 0.3 s are dropped (moving_frames).  Quiet / still = every other frame.  On a coarser time grid a step is quiet when
most of its frames are still (grid_state).  Until 2026-12-01 the state pages instead smoothed the log values with SD 1 s, which called short bouts still
(33 of 94 hand-labelled movements; 0 of 94 now, 3 -> 7 of 53 still clips called moving; quiet_check/rules_score.txt).
cut = min(1.65, 1.10 x pad contrast)  gray levels.
Pad contrast = edge strength of the whisker-pad box (mean gradient after a 1 px blur, median over 40 frames), measured by quiet_check/video_survey.py and
read from plots/state_trends/quiet_check/survey.csv.  It comes from the picture only: no behaviour, no axons.  The cut is only ever lowered, in recordings
whose face picture is too flat for 1.65: among the usable ones RB24 1630 (1.28), 1538 (1.23), 11-09 1506 (1.58) and 11-12 1408 (1.26); quiet time changes
much only in 1630 and 1538.  Why, and what it was tested against: that folder's README.md.
"""
import csv
import os

import numpy as np
from scipy.ndimage import gaussian_filter1d

SMOOTH_S = 0.06                     # SD of the smoothing (the timing of these three is that of face_motion.py's whisking detector)
MIN_S = 0.3                         # shorter pauses are joined, shorter bouts dropped
GAP_S = 0.25                        # a camera pause longer than this: the two sides are labelled on their own
SURVEY = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'plots', 'state_trends', 'quiet_check', 'survey.csv')
OLD_CUT_LN = 0.5                    # ln of 1.65 gray levels, the cut every recording had before
CONTRAST_FACTOR = 1.10
_edge = {}


def pad_contrast(session):
    """session = 'AnimalRB24_261023_1538' or 'RB24_261023_1538'"""
    if not _edge:
        _edge.update({r['session']: float(r['pad_edge']) for r in csv.DictReader(open(SURVEY))})
    key = session if session.startswith('Animal') else 'Animal' + session
    if key not in _edge:
        raise KeyError('%s has no pad contrast in %s: run quiet_check/video_survey.py %s (dlc-tf python) first' % (key, SURVEY, key))
    return _edge[key]


def cut_ln(session):
    """the cut-off in ln units, as the state traces are"""
    return float(min(OLD_CUT_LN, np.log(CONTRAST_FACTOR * pad_contrast(session))))


def lowered(session):
    return cut_ln(session) < OLD_CUT_LN - 1e-9


def runs(flag):
    """(first, end, value) of every stretch of equal values"""
    edge = np.flatnonzero(np.diff(flag.astype(int))) + 1
    lo = np.concatenate([[0], edge])
    hi = np.concatenate([edge, [flag.size]])
    return [(a, b, bool(flag[a])) for a, b in zip(lo, hi)]


def moving_frames(tc, me, cut):
    """tc = camera times (s), me = whisker-pad motion energy of every frame (gray levels, not log), cut = gray levels (np.exp(cut_ln(session))).
    Returns (moving per frame, the smoothed trace that is compared with the cut-off)."""
    tc, me = np.asarray(tc, float), np.asarray(me, float)
    fin = np.isfinite(me)
    if not fin.all():
        me = np.interp(tc, tc[fin], me[fin])
    dt = np.diff(tc)
    fps = round(1.0 / float(np.median(dt)))
    n_min = int(round(MIN_S * fps))
    moving, smooth = np.zeros(me.size, bool), np.zeros(me.size)
    edges = np.concatenate([[0], np.flatnonzero(dt > GAP_S) + 1, [me.size]])
    for i0, i1 in zip(edges[:-1], edges[1:]):
        s = gaussian_filter1d(me[i0:i1], SMOOTH_S * fps)
        on = s >= cut
        for a, b, m in runs(on):
            if not m and a > 0 and b < on.size and b - a < n_min:
                on[a:b] = True
        for a, b, m in runs(on):
            if m and b - a < n_min:
                on[a:b] = False
        moving[i0:i1], smooth[i0:i1] = on, s
    return moving, smooth


def grid_state(tc, me, cut, edges):
    """share of the camera frames of every time step (between `edges`, same clock as tc) that are moving; NaN where a step has no frame"""
    moving, _ = moving_frames(tc, me, cut)
    nb = len(edges) - 1
    i = np.searchsorted(edges, tc, side='right') - 1
    ok = (i >= 0) & (i < nb)
    n = np.bincount(i[ok], minlength=nb)
    m = np.bincount(i[ok], weights=moving[ok].astype(float), minlength=nb)
    return np.where(n > 0, m / np.maximum(n, 1), np.nan)
