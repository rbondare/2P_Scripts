"""Build the per-recording bundles (paper/bundle.py) for recordings the paper figures do not use  (axon analysis/spout_vs_passive)

    miniforge3/python.exe -B build_bundles.py

The paper bundles exist only for pool = yes recordings.  The passive (no spout) recordings of the water-restricted period are mostly pool = no, so they are built here
with the same code.  AnimalRB24_261104_1651 has no suite2p data.bin any more (deleted after suite2p), so the image-similarity drift check of
same_field_days/signal_drift.py cannot run for it: there the 5-min windows are judged on brightness alone (the same 25 % drop rule, computed from F).
Z: is only read.
"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); AX = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(AX, 'paper'))
import paper_common as pc, sbf
import bundle as bd
import signal_drift as sd
import brightness_qc as bq
import sets as SS

_orig = sd.drift


def drift_from_F(R, recs, name):
    """image similarity unavailable (no data.bin): brightness per 5 min from F, similarity taken as 1"""
    try: return _orig(R, recs, name)
    except FileNotFoundError:
        d = bq.s2p_dir(name); F = np.load(os.path.join(d, 'F.npy'), mmap_mode='r'); fs = SS.info(name)['fs']; dark = sbf.dark_level(name)
        step = int(round(300 * fs)); nw = max(int(np.ceil(F.shape[1] / step)), 1)
        field = np.array([float(np.mean(F[:, w * step:(w + 1) * step])) - dark for w in range(nw)])
        print('   %s: no data.bin, drift judged on brightness only (%d windows)' % (name, nw))
        return dict(field=field, sim=np.ones(nw), jitter=np.zeros(nw), t_min=(np.arange(nw) + 0.5) * 5.0)


sd.drift = drift_from_F

if __name__ == '__main__':
    import groups
    for n in groups.all_names():
        if os.path.isfile(bd.path(n)): print('have ', n); continue
        try: bd.build(n); print('built', n, flush=True)
        except Exception as e: print('FAILED', n, type(e).__name__, str(e)[:200], flush=True)
