"""The face-quiet cut-off of a recording (2026-11-30).

quiet = ln(whisker-pad motion energy, smoothed 1 s) < cut, with  cut = min(1.65, 1.10 x pad contrast)  gray levels.
Pad contrast = edge strength of the whisker-pad box (mean gradient after a 1 px blur, median over 40 frames), measured by quiet_check/video_survey.py and
read from plots/state_trends/quiet_check/survey.csv.  It comes from the picture only: no behaviour, no axons.  The cut is only ever lowered, in recordings
whose face picture is too flat for 1.65: among the usable ones RB24 1630 (1.28), 1538 (1.23), 11-09 1506 (1.58) and 11-12 1408 (1.26); quiet time changes
much only in 1630 and 1538.  Why, and what it was tested against: that folder's README.md.
"""
import csv
import os

import numpy as np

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
