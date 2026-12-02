"""Sets of recordings of (nearly) the same field, for the day-to-day comparison  (axon analysis/same_field_days)

Why does the same axon look different on different days?  Image -> axon brightness -> signal -> behaviour, in stages:
    match.py        Stage 1  registration and axon matching (accepted in every recording of a set)
    brightness.py   Stage 1  image brightness and axon brightness in photons
Settings of every recording come from the recordings database (sessions.csv: geometry, laser, zoom) and signal_qc.csv (detector gain, dark level).
Run with miniforge3\\envs\\suite2p_venv\\python.exe -B.  Z: is only read.
"""
import os, sys, csv

HERE = os.path.dirname(os.path.abspath(__file__)); AX = os.path.dirname(HERE)
for _p in (os.path.join(AX, 'brightness_qc'), os.path.join(AX, 'fov_matching'), os.path.join(AX, 'cross_session')):
    if _p not in sys.path: sys.path.insert(0, _p)
import brightness_qc as bq

DB = os.environ.get('RECDB_DIR') or os.path.join(bq.ZROOT, 'Recordings_DB')
OUT = os.path.join(AX, 'plots', 'same_field_days')
CACHE = r'C:\Users\rbondarenko\2P_cache\same_field_days'
for _d in (OUT, CACHE): os.makedirs(_d, exist_ok=True)

A24, A22 = 'AnimalRB24_', 'AnimalRB22_'
# sessions = members (an axon must be accepted in ALL of them), ref = recording that gives the pixel frame, extra = shown and matched to ref, but not
# needed for an axon to count (same-day repeat as yardstick for how much two recordings of one day differ)
SETS = {
    'rb24_1104_1106': dict(title='RB24 11-04, 05, 06', animal='RB24', ref=A24 + '261105_1423',
                           sessions=[A24 + '261104_1540', A24 + '261105_1423', A24 + '261105_1520', A24 + '261106_1317'], extra=[]),
    'rb24_1109_1123': dict(title='RB24 11-09, 11, 23', animal='RB24', ref=A24 + '261109_1506',
                           sessions=[A24 + '261109_1506', A24 + '261111_1626', A24 + '261123_1459'], extra=[A24 + '261123_1410']),
    'rb24_1111_1112': dict(title='RB24 11-11, 12', animal='RB24', ref=A24 + '261111_1452',
                           sessions=[A24 + '261111_1452', A24 + '261111_1626', A24 + '261112_1408'], extra=[]),
    'rb22_1023_1029': dict(title='RB22 10-23 to 10-29', animal='RB22', ref=A22 + '261023_1314',
                           sessions=[A22 + '261023_1314', A22 + '261027_1138', A22 + '261028_1539', A22 + '261029_1516'], extra=[]),
}
# same-day recordings (pairs): the spread two recordings of one day already show
SAME_DAY = [(A24 + '261105_1423', A24 + '261105_1520'), (A24 + '261111_1452', A24 + '261111_1626'), (A24 + '261123_1410', A24 + '261123_1459')]
REF1520 = A24 + '261105_1520'          # frame of the bright-blob landmark (fov_common.LM)

_cache = {}


def _table(path, key='session'):
    if path not in _cache:
        _cache[path] = {r[key]: r for r in csv.DictReader(open(path, encoding='utf-8-sig'))}
    return _cache[path]


def sessions_table(): return _table(os.path.join(DB, 'sessions.csv'))
def qc_table(): return _table(os.path.join(DB, '_build', 'signal_qc.csv'))


def inventory():
    """what fov_common.Sess needs: um per pixel along y and x"""
    return sessions_table()


def label(s):
    """'11-05 14:23'"""
    d, t = s.split('_')[-2:]
    return '%s-%s %s:%s' % (d[2:4], d[4:6], t[:2], t[2:])


def order(names):
    return sorted(names, key=lambda s: s.split('_')[-2:])


def info(s):
    """settings of one recording: pixel size, zoom, laser, detector gain / dark level (counts), dwell factor (pixels per line / 512), frame rate"""
    r, q = sessions_table()[s], qc_table()[s]
    f = lambda d, k: float(d[k]) if d.get(k, '') not in ('', None) else float('nan')
    return dict(session=s, label=label(s), py=f(r, 'um_per_px_y'), px=f(r, 'um_per_px_x'), nx=int(r['nx']), ny=int(r['ny']), zoom=f(r, 'zoom'), laser=f(r, 'power'),
                minutes=f(r, 'minutes'), gain=f(q, 'det_gain'), dark=f(q, 'dark_counts'), summed=max(1, int(f(q, 'frames_summed'))), dwell=int(r['nx']) / 512.0,
                fs=f(q, 'sample_hz'), img_photons_db=f(q, 'img_photons'), noise_pct_db=f(q, 'noise_pct'), n_acc=int(r['n_roi_accepted'] or 0), task=r.get('task_type', ''))


def members(key):
    """all recordings of a set that are shown: members + extra, in time order"""
    S = SETS[key]; return order(S['sessions'] + S['extra'])
