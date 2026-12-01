"""Face motion on the 2P frames of a recording that was never aggregated  (axon analysis/brightness_qc)

    face, info = camera_sync.face_on_frames('AnimalRB24_261017_1620', n_volumes, pages_per_volume=3)

The camera is hardware triggered and ScanImage logs every trigger (auxTrigger1) in the per-frame ImageDescription of the TIFFs, on the same clock
as the 2P frame times.  Video frame k is paired with trigger k, but only if the number of triggers equals the number of video frames exactly.
Face motion = me_pad (whisker-pad motion energy) of the whisker csv, the same trace the aggregated recordings carry as Behav.FacePadME; here it is
averaged over the camera frames inside each 2P volume.  NaN where the camera was not triggered.  Only headers are read (no pixels, nothing written
to Z:); trigger times are cached in 2P_cache\\brightness.
"""
import csv
import glob
import json
import os
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import tifffile

import brightness_qc as bq

CAMERA_ROOTS = (r'C:\Users\rbondarenko\DLC\work', os.path.join(bq.ZROOT, 'Camera'), os.path.join(bq.ZROOT, 'preCamera'))


def _page_info(desc):
    """frame time (s) and the camera trigger times of one ImageDescription"""
    t, cam = np.nan, []
    for line in desc.split('\n'):
        k, _, v = line.partition('=')
        k, v = k.strip(), v.strip()
        if k == 'frameTimestamps_sec':
            t = float(v)
        elif k == 'auxTrigger1' and v.startswith('[') and v.endswith(']'):
            cam = [float(q) for q in v[1:-1].replace(',', ' ').split()]
    return t, cam


def _read_tif(path):
    with tifffile.TiffFile(path) as tf:
        return [_page_info(pg.tags['ImageDescription'].value) for pg in tf.pages]


def trigger_times(session, workers=12):
    """(time of every TIFF page, time of every camera trigger), both on the ScanImage clock"""
    files = bq.tif_files(session)
    if not files: raise FileNotFoundError('no TIFFs for %s' % session)
    key = json.dumps([[os.path.basename(f), os.path.getsize(f)] for f in files])
    os.makedirs(bq.CACHE, exist_ok=True)
    cp = os.path.join(bq.CACHE, session + '_camtimes.npz')
    if os.path.isfile(cp):
        z = np.load(cp)
        if str(z['key']) == key: return z['page_t'], z['cam_t']
    print('  reading the TIFF headers of %s (%d files, a few minutes) ...' % (session, len(files)), flush=True)
    with ThreadPoolExecutor(workers) as ex:
        pages = [p for f in ex.map(_read_tif, files) for p in f]
    page_t = np.array([p[0] for p in pages])
    cam_t = np.unique(np.array([t for p in pages for t in p[1]]))
    np.savez(cp, key=key, page_t=page_t, cam_t=cam_t)
    return page_t, cam_t


def whisker_csv(session):
    animal = session.split('_')[0]
    for d in (os.path.join(CAMERA_ROOTS[0], session), os.path.join(CAMERA_ROOTS[1], session), os.path.join(CAMERA_ROOTS[2], animal, session)):
        p = os.path.join(d, 'whisker_results', session + '_whisker.csv')
        if os.path.isfile(p): return p
    return None


def columns_on_frames(session, n_volumes, pages_per_volume, columns):
    """(dict column -> value per 2P volume, NaN where there is no video; info dict) for columns of the whisker csv, or (None, why)"""
    wcsv = whisker_csv(session)
    if wcsv is None: return None, 'no whisker csv'
    page_t, cam_t = trigger_times(session)
    if len(page_t) != n_volumes * pages_per_volume:
        return None, '%d TIFF pages, expected %d volumes x %d' % (len(page_t), n_volumes, pages_per_volume)
    if not np.all(np.isfinite(page_t)) or np.any(np.diff(page_t) <= 0): return None, 'frame times missing or not increasing'
    with open(wcsv) as f:
        rows = list(csv.DictReader(f))
    if len(rows) != len(cam_t): return None, '%d video frames but %d camera triggers' % (len(rows), len(cam_t))
    dt = float(np.median(np.diff(page_t)))
    start = page_t[::pages_per_volume]                       # a volume = its pages, flyback included, so no camera frame is skipped
    stop = start + pages_per_volume * dt
    i0, i1 = np.searchsorted(cam_t, start), np.searchsorted(cam_t, stop)
    out = {}
    for c in columns:
        v = np.array([float(r[c]) if r[c] else np.nan for r in rows])
        ok = np.isfinite(v)
        cum, num = np.r_[0.0, np.cumsum(np.where(ok, v, 0.0))], np.r_[0, np.cumsum(ok)]
        with np.errstate(invalid='ignore', divide='ignore'):
            out[c] = np.where(num[i1] > num[i0], (cum[i1] - cum[i0]) / (num[i1] - num[i0]), np.nan)
    info = dict(video_frames=len(rows), triggers=len(cam_t), covered=float(np.mean(i1 > i0)), csv=wcsv)
    return out, info


def face_on_frames(session, n_volumes, pages_per_volume):
    """(face motion per 2P volume, NaN where there is no video; info dict), or (None, why)"""
    got, info = columns_on_frames(session, n_volumes, pages_per_volume, ('me_pad',))
    return (None, info) if got is None else (got['me_pad'], info)
