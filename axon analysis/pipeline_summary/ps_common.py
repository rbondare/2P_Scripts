"""Shared helpers of the pipeline summary (axon analysis/pipeline_summary).  dlc-tf python:

    C:\\Users\\rbondarenko\\miniforge3\\envs\\dlc-tf\\python.exe  (with ...\\envs\\dlc-tf\\Library\\bin on PATH for ffmpeg / ffprobe)

Nothing here computes behaviour: the whisking numbers come from the DLC/face_model/face_motion.py constants and the stored
whisker csv / json of every session, so the page and PIPELINE.md cannot drift from the code.
"""
import glob
import json
import os
import re
import sys

import numpy as np

REPO = r'c:\Users\rbondarenko\projects\2P_Scripts'
AX = os.path.join(REPO, 'axon analysis')
FM_DIR = os.path.join(REPO, 'DLC', 'face_model')
OUT = os.path.join(AX, 'plots', 'pipeline_summary')
MEDIA = os.path.join(OUT, 'media')
FIG = os.path.join(OUT, 'figures')
WORK = r'C:\Users\rbondarenko\DLC\work'
Z = r'Z:\Group Members\Rima'
CACHE = r'C:\Users\rbondarenko\2P_cache'
XS_DIRS = [os.path.join(CACHE, d) for d in ('xs_rb24', 'xs_v2', 'xs_lick', 'v4', 'xs')]

for p in (FM_DIR, os.path.join(AX, 'state_trends'), os.path.join(AX, 'pupil_dilation')):
    if p not in sys.path:
        sys.path.insert(0, p)
import face_motion as fm  # noqa: E402


def animal(session):
    return session.split('_')[0]


def whisker_csv(session):
    """stored whisker csv of a session (DLC work first, then the archived copies on Z)"""
    for pat in (os.path.join(WORK, session, 'whisker_results', session + '_whisker.csv'),
                os.path.join(Z, 'preCamera', animal(session), session, 'whisker_results', session + '_whisker.csv'),
                os.path.join(Z, 'Camera', session, 'whisker_results', session + '_whisker.csv')):
        if os.path.exists(pat):
            return pat
    return None


def video_path(session):
    """raw camera mp4 of a session"""
    for d in (os.path.join(WORK, session, 'camera'), os.path.join(Z, 'preCamera', animal(session), session), os.path.join(Z, 'Camera', session)):
        v = [f for f in glob.glob(os.path.join(d, '*.mp4')) if not f.endswith('.encoder.log')]
        if v:
            return sorted(v, key=lambda f: -os.path.getsize(f))[0]
    return None


def eye_video(session):
    d = os.path.join(WORK, session, 'eye_results')
    v = sorted(glob.glob(os.path.join(d, '*_eye_00000.mp4')))
    return v[0] if v else None


def load_whisker(session):
    import pandas as pd
    path = whisker_csv(session)
    T = pd.read_csv(path)
    info = json.load(open(path.replace('_whisker.csv', '_whisker.json')))
    return T, info, path


def parse_defaults(keys):
    """values of `P.<key> = ...;` lines of v4_functions/v4_defaults.m, returned as the text of the right-hand side"""
    txt = open(os.path.join(AX, 'v4_functions', 'v4_defaults.m'), encoding='utf-8').read()
    out = {}
    for k in keys:
        m = re.search(r'\bP\.%s\s*=\s*([^;]+);' % re.escape(k), txt)
        out[k] = m.group(1).strip() if m else None
    return out


def ffmpeg():
    return fm.find_tool('ffmpeg')


def ffprobe():
    return fm.find_tool('ffprobe')
