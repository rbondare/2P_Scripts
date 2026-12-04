"""Shared helpers of the RB24 per-recording comparison (axon analysis/rb24_recordings).

Question behind it (user, 2026-11-19): are the individual RB24 recordings of the same TAG similar enough to be averaged, and where they differ, what is the difference?
So everything is computed and drawn PER RECORDING first; nothing here pools recordings.

Data: fresh xs files (export_xs.m on the current aggregated files = recalibrated whisking, JawME) in XS_RB24 - the older xs caches of the other analyses stay untouched.
Tags: Z:\\Group Members\\Rima\\Recordings_DB\\sessions.csv (auto tags from the stimulus logs + video codec); GROUP follows the user's choice 'task type':
  lick task (spout) | passive square (no spout) | open-loop visual (flash / loom / bar [+ corridor]).  Spout == lick/reward task in all RB24 data (any finite entry in lickData).
Codec (mpeg4 until 2026-10-29, h264 from 2026-10-30 = recording software change) is a MARKER on every page, not a group.
"""
import os, sys, csv, numpy as np

REPO = r'c:\Users\rbondarenko\projects\2P_Scripts'
AX = os.path.join(REPO, 'axon analysis')
CS_DIR = os.path.join(AX, 'cross_session')
HERE = os.path.join(AX, 'rb24_recordings')
OUT = os.path.join(AX, 'plots', 'rb24_recordings')
CACHE = os.path.join(OUT, 'cache')
XS_RB24 = r'C:\Users\rbondarenko\2P_cache\xs_rb24'
XS_V2 = r'C:\Users\rbondarenko\2P_cache\xs_v2'                  # task event tables (_task.mat) of the lick sessions
DB = r'Z:\Group Members\Rima\Recordings_DB\sessions.csv'
DB_SNAP = os.path.join(AX, 'recordings_db', 'snapshot', 'sessions.csv')
for d in (OUT, CACHE): os.makedirs(d, exist_ok=True)
for p in (CS_DIR, os.path.join(AX, 'paper_figures')):
    if p not in sys.path: sys.path.insert(0, p)

import scipy.io as sio
import xs_common as xc

xc.XS_DIR = XS_RB24
DT = xc.DT

SESSIONS = ['AnimalRB24_261021_1630', 'AnimalRB24_261023_1527', 'AnimalRB24_261023_1538', 'AnimalRB24_261027_1456', 'AnimalRB24_261027_1534', 'AnimalRB24_261029_1752',
            'AnimalRB24_261030_1744', 'AnimalRB24_261104_1540', 'AnimalRB24_261104_1640', 'AnimalRB24_261104_1651', 'AnimalRB24_261105_1423', 'AnimalRB24_261105_1520',
            'AnimalRB24_261105_1549', 'AnimalRB24_261106_1317', 'AnimalRB24_261106_1529', 'AnimalRB24_261106_1555', 'AnimalRB24_261106_1604', 'AnimalRB24_261109_1506',
            'AnimalRB24_261111_1452', 'AnimalRB24_261111_1626', 'AnimalRB24_261112_1408']
ALL_SESSIONS = (['AnimalRB22_261023_1314', 'AnimalRB22_261023_1427', 'AnimalRB22_261027_1138', 'AnimalRB22_261028_1503', 'AnimalRB22_261028_1539', 'AnimalRB22_261028_1631', 'AnimalRB22_261029_1516',
                 'AnimalRB23_261021_1747', 'AnimalRB23_261022_1908', 'AnimalRB23_261023_1642', 'AnimalRB23_261027_1306', 'AnimalRB23_261027_1423', 'AnimalRB23_261028_1714', 'AnimalRB23_261029_1704',
                 'AnimalRB23_261030_1546', 'AnimalRB23_261112_1746'] + SESSIONS           # every aggregated RB22 / RB23 / RB24 recording (2026-11-19)
                + ['AnimalRB24_261023_1453', 'AnimalRB24_261028_1826', 'AnimalRB24_261123_1410'])          # aggregated after that (not part of the RB24 comparison = SESSIONS)
XS_DIRS = [XS_RB24, r'C:\Users\rbondarenko\2P_cache\xs_lick', r'C:\Users\rbondarenko\2P_cache\xs']
GROUPS_ALL = ['lick task (spout)', 'passive square (no spout)', 'open-loop visual', 'corridor (visuomotor)']
GROUPS = ['lick task (spout)', 'passive square (no spout)', 'open-loop visual']
GROUP_SHORT = {'lick task (spout)': 'task', 'passive square (no spout)': 'passive', 'open-loop visual': 'open-loop'}
CODEC_COL = {'mpeg4': '#1F5FBF', 'h264': '#C2410C'}            # codec = technical marker only (own colours, not the behaviour hues of fig_common)


def short(nm): a, d, t = nm.replace('Animal', '').split('_'); return '%s %s-%s %s' % (a, d[2:4], d[4:6], t)
def tag(nm): return nm.replace('Animal', '').replace('RB24_26', '')        # e.g. 1021_1630


def load_db():
    f = DB if os.path.exists(DB) else DB_SNAP
    return {r['session']: r for r in csv.DictReader(open(f, encoding='utf-8'))}


def meta(nm, db=None):
    """tags + facts of one recording from the recordings database (strings)"""
    db = db or load_db(); r = db[nm]
    spout = r.get('spout', '')
    tt = r.get('task_type', '')
    grp = 'lick task (spout)' if spout == 'yes' else 'passive square (no spout)' if spout == 'no' else 'corridor (visuomotor)' if tt.startswith('corridor') else 'open-loop visual'
    codec = r.get('video_codec', '')
    if not codec:                                     # sessions aggregated after the last database build: read the codec from the whisker json, else the date boundary
        import glob, json
        for f in glob.glob(r'Z:\Group Members\Rima\preCamera\AnimalRB24\%s\whisker_results\*_whisker.json' % nm):
            try: codec = json.load(open(f)).get('codec', '') or codec
            except Exception: pass
        codec = codec or ('mpeg4' if r['date'] <= '2026-10-29' else 'h264')
    agg_m = r.get('agg_mtime', '')
    if not agg_m:
        import datetime
        fa = r'Z:\Group Members\Rima\Aggregated\%s_preprocessed.mat' % nm
        if os.path.exists(fa): agg_m = datetime.datetime.fromtimestamp(os.path.getmtime(fa)).strftime('%Y-%m-%d %H:%M:%S')
    tags = [t for t in r.get('auto_tags', '').split(';') if t]
    return dict(session=nm, group=grp, task_type=tt, spout=spout, codec=codec, task_level=r.get('task_level', ''), level_mode=r.get('level_mode', ''), planes=int(r.get('n_planes') or 1),
                minutes=float(r.get('minutes') or np.nan), stimuli=r.get('stimuli', ''), n_blocks=r.get('n_blocks', ''), n_blocks_interrupted=int(r.get('n_blocks_interrupted') or 0),
                n_agg_rois=int(r.get('n_agg_rois') or 0), curation=r.get('curation_files', ''), red_sync=r.get('red_sync', ''), ball_note=r.get('ball_note', ''),
                qc_face_whisk=r.get('qc_face_whisk_r', ''), qc_face_pupil=r.get('qc_face_pupil_r', ''), pupil_bad=float(r.get('pupil_frac_bad') or np.nan),
                whisk_frac=float(r.get('whisk_fraction') or np.nan), whisk_art=float(r.get('whisk_artifact_fraction') or np.nan), tags=tags, db_flag=r.get('flag_reason', ''),
                db_pool=r.get('pool', ''), my_tags=r.get('tags', ''), date=r['date'], time=r['time'], agg_mtime=agg_m, reward_mode=r.get('reward_mode', ''), spout_note=r.get('spout_note', ''))


# ---------------------------------------------------------------- partial sessions: crop to the valid frames (1408 = F NaN-padded after the water ran out)
_orig_load_xs = xc.load_xs


def load_xs_cropped(session):
    for d_ in XS_DIRS:                      # the first folder that holds this session's xs file
        if os.path.exists(os.path.join(d_, session + '_xs.mat')): xc.XS_DIR = d_; break
    X = _orig_load_xs(session)
    dp = np.atleast_2d(X['dFF_pipe']); n = dp.shape[1]
    fin = np.isfinite(dp).mean(0)
    if fin.min() < 0.5:                                         # trailing (or leading) stretch without data
        good = np.where(fin > 0.5)[0]; a, b = good[0], good[-1] + 1
        if b - a < n:
            for k in ('tca',): X[k] = np.asarray(X[k])[a:b]
            for k in ('dFF_pipe', 'F', 'Fneu'): X[k] = np.atleast_2d(X[k])[:, a:b]
            X['_crop'] = np.array([a, b, n])
    return X


xc.load_xs = load_xs_cropped


class Sess(xc.Session):
    """xs_common.Session that tolerates a cropped (partial) session: suite2p arrays are longer than the valid part -> use their first frames"""
    def _load_rejected(self):
        p = os.path.join(xc.DATA_DIR, self.name, 'suite2p', 'plane0')
        ic = np.load(os.path.join(p, 'iscell.npy'))[:, 0] > 0
        F = np.load(os.path.join(p, 'F.npy'), mmap_mode='r'); Fn = np.load(os.path.join(p, 'Fneu.npy'), mmap_mode='r')
        a = int(self.X['_crop'][0]) if '_crop' in self.X else 0
        if F.shape[1] < a + len(self.tca): raise ValueError('suite2p F has %d frames, session needs %d' % (F.shape[1], a + len(self.tca)))
        if F.shape[1] != len(self.tca) and '_crop' not in self.X: raise ValueError('suite2p F has %d frames, session %d' % (F.shape[1], len(self.tca)))
        rid = np.where(~ic)[0]
        if len(rid) == 0: raise ValueError('no rejected ROIs')
        if len(rid) > 400: rid = np.random.default_rng(0).choice(rid, 400, replace=False); rid.sort()
        sl = slice(a, a + len(self.tca))
        Fg = xc.bin_rows(self.tca, np.asarray(F[rid][:, sl]), self.edges); Fng = xc.bin_rows(self.tca, np.asarray(Fn[rid][:, sl]), self.edges)
        dff, Fc, F0 = xc.best_dff_grid(Fg, Fng)
        ok = np.nanmedian(Fc, 1) > 5
        self.rej = dict(idx=rid[ok], dff=dff[ok], F0=np.nanmedian(F0[ok], 1))

    def _shift(self):
        self.shift = None
        try:
            p = os.path.join(xc.DATA_DIR, self.name, 'suite2p', 'plane0', 'ops.npy')
            ops = np.load(p, allow_pickle=True).item(); xo, yo = ops['xoff'].astype(float), ops['yoff'].astype(float)
            a = int(self.X['_crop'][0]) if '_crop' in self.X else 0
            xo, yo = xo[a:a + len(self.tca)], yo[a:a + len(self.tca)]
            if len(xo) == len(self.tca):
                from scipy.ndimage import uniform_filter1d
                w = int(100 * self.fs) | 1
                sh = np.hypot(xo - uniform_filter1d(xo, w, mode='nearest'), yo - uniform_filter1d(yo, w, mode='nearest'))
                self.shift = xc.bin_rows(self.tca, sh, self.edges)[0]
        except Exception:
            pass
        if self.shift is not None: self.beh['shift'] = self.shift
