"""Running seen by the body camera, independently of the ball: motion in the strip where the forepaws are  (axon analysis/state_by_field)

    miniforge3\\python.exe -B paw_motion.py [A]
The ball log of 11-06 reads implausibly high and the older pipeline rejects it, so it cannot decide on its own whether the mouse ran.  Here: mean absolute
frame difference inside a fixed box at the bottom of the 480 x 264 body video (forepaws on the ball), one value per camera frame (video frame i = tcam i;
the counts agree within 2 frames).  How well it tells running from not running is tested in stage_a.py against the ball of 11-05, where the ball is usable.
Z: is only read.  Cache 2P_cache/state_by_field/<session>_paw.npy
"""
import os, sys, glob
from multiprocessing import Pool
import numpy as np
import cv2
import sbf

BOX = (205, 264, 100, 340)          # y0, y1, x0, x1; the forepaws move inside it in RB22, RB23 and RB24 (checked on motion maps)
ROOT = r'Z:\Group Members\Rima\preCamera'


def cache_path(name): return os.path.join(sbf.CACHE, name + '_paw.npy')


def measure(name):
    if os.path.isfile(cache_path(name)): return name, 'cached'
    cv2.setNumThreads(1)
    vids = sorted(glob.glob(os.path.join(ROOT, name.split('_')[0], name, 'body_results', name + '_body_0000?.mp4')))
    out, prev = [], None
    for v in vids:
        cap = cv2.VideoCapture(v)
        while True:
            ok, f = cap.read()
            if not ok: break
            g = f[BOX[0]:BOX[1], BOX[2]:BOX[3], 0].astype(np.int16)
            out.append(np.nan if prev is None else float(np.abs(g - prev).mean())); prev = g
        cap.release()
    np.save(cache_path(name), np.array(out, np.float32))
    return name, '%d frames' % len(out)


if __name__ == '__main__':
    arg = sys.argv[1] if len(sys.argv) > 1 else 'A'
    if arg == 'all' or arg.startswith('RB'):            # every recording with a body video of RB24 (all) or of the named mice (for within.py)
        mice = ['RB24'] if arg == 'all' else sys.argv[1:]
        names = sorted(d for m in mice for d in os.listdir(os.path.join(ROOT, 'Animal' + m)) if d.startswith('Animal' + m + '_'))
    else:
        G = sbf.GROUPS[arg]; names = G['members'] + list(G['border'])
    with Pool(4) as p:
        for name, msg in p.imap_unordered(measure, names):
            print(sbf.label(name), msg, flush=True)
