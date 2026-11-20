"""Recompute only R['frames'] (camera frame-drop check) in every cache pickle - cheap, no re-analysis."""
import sys, os, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rb24_common import *
import analyse_rb24 as an
for n in SESSIONS:
    f = os.path.join(CACHE, n + '.pkl')
    if not os.path.exists(f): continue
    R = pickle.load(open(f, 'rb')); R['frames'] = an.frame_stalls(n); pickle.dump(R, open(f, 'wb')); print(n[6:], R['frames'])
