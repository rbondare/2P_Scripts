"""Step 1: match the axons of each group, draw the overlay check, measure plane drift inside every recording  (axon analysis/state_by_field)

    miniforge3\\python.exe -B prepare.py [A B]
Output  plots/state_by_field/match/<sbf_A>/  check_overlays.png  axons.csv  registration.csv;  cache 2P_cache/state_by_field/<group>_prep.pkl
"""
import os, sys, pickle
import numpy as np
import sbf
import match as mt
import signal_drift as sd


def run(gkey):
    G = sbf.GROUPS[gkey]; key = sbf.register(gkey)
    R = mt.match_set(key); mt.write_set(R); mt.fig_overlays(R, R['recs'])
    n, nf = len(R['axons']), R['lost']['fibres']
    assert (n, nf) == G['expect'], 'group %s: %d shared ROIs on %d fibres, the plan said %s' % (gkey, n, nf, G['expect'])
    names = G['members'] + list(G['border'])
    drift = {}
    for name in names:
        print('  drift', sbf.label(name), flush=True)
        drift[name] = sd.drift(None, R['recs'], name)
    # what the figure needs from the images: max projections in the reference frame, own ROI outlines
    shape, valid, both, box = mt.common_view(R, R['recs'])
    img, outl = {}, {}
    for name in names:
        S = R['recs'][name].S; M, t = R['transforms'][name]
        img[name] = mt.warp_grid(np.nan_to_num(S.max_proj), S, M, t, shape, mt.FG, order=1, cval=np.nan)[box[0]:box[1], box[2]:box[3]]
        ids = [a[name] for a in R['axons'] if a[name] >= 0]
        outl[name] = mt.rasterise(S, M, t, ids)
    pickle.dump(dict(axons=R['axons'], names=names, drift=drift, img=img, outl=outl, box=box, stats=R['stats']),
                open(os.path.join(sbf.CACHE, gkey + '_prep.pkl'), 'wb'))
    for name in names:
        d = drift[name]
        print('  %s  similarity per 5 min: %s' % (sbf.label(name), ' '.join('%.2f' % v for v in d['sim'])))


if __name__ == '__main__':
    for g in (sys.argv[1:] or ['A', 'B']): run(g)
