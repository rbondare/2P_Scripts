"""suite2p registration shifts of a session -> pipeline_summary/cache/<session>_shifts.npz   (suite2p_venv python: ops.npy was pickled with numpy 2)

    C:\\Users\\rbondarenko\\miniforge3\\envs\\suite2p_venv\\python.exe extract_shifts.py AnimalRB24_261027_1456 ...

xoff / yoff = rigid shift of every frame (px) from ops.npy, averaged over planes like brightness_qc/movement_states._image_xy.
"""
import glob
import os
import sys

import numpy as np

DATA = r'Z:\Group Members\Rima\DATA_2P'
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'plots', 'pipeline_summary', 'cache')
os.makedirs(OUT, exist_ok=True)
for s in sys.argv[1:]:
    planes = sorted(glob.glob(os.path.join(DATA, s, 'suite2p', 'plane*')))
    xs, ys = [], []
    for p in planes:
        if not os.path.isfile(os.path.join(p, 'F.npy')) and len(planes) > 1:
            continue
        o = np.load(os.path.join(p, 'ops.npy'), allow_pickle=True).item()
        xs.append(np.asarray(o['xoff'], float))
        ys.append(np.asarray(o['yoff'], float))
    np.savez(os.path.join(OUT, s + '_shifts.npz'), xoff=np.mean(xs, 0), yoff=np.mean(ys, 0), n_planes=len(xs))
    print(s, len(xs), 'planes', len(xs[0]), 'frames', 'max |x| %.1f |y| %.1f px' % (np.abs(xs[0]).max(), np.abs(ys[0]).max()))
