"""Why 11-06?  Step 1: ROI-free traces.  One pass through the registered movie (suite2p data.bin) -> mean counts of every 16 x 16 pixel block, per frame.

    miniforge3\\python.exe -B why_1106_blocks.py AnimalRB24_261106_1529 [n_frames]

Nothing from suite2p's segmentation is used: the traces come from a fixed grid, so ROI fragmentation cannot matter.  Output (cache only, Z: is only read):
C:\\Users\\rbondarenko\\2P_cache\\state_by_field\\blocks_<session>.npz   blocks (32 x 64 = 2048, row-major) x frames, float32 mean counts, plus the mean image.
n_frames (default 36000 = 20 min at 30 Hz) limits the pass to the start of the recording.
"""
import os, sys, datetime
import numpy as np

CACHE = r'C:\Users\rbondarenko\2P_cache\state_by_field'
B = 16
DATA = r'Z:\Group Members\Rima\DATA_2P'


def run(name, n_max=36000, chunk=300):
    out = os.path.join(CACHE, 'blocks_%s.npz' % name)
    if os.path.isfile(out): print('cached', out); return out
    d = os.path.join(DATA, name, 'suite2p', 'plane0')
    ops = np.load(os.path.join(d, 'ops.npy'), allow_pickle=True).item()
    Ly, Lx = int(ops['Ly']), int(ops['Lx'])
    p = os.path.join(d, 'data.bin')
    n = min(n_max, os.path.getsize(p) // (Ly * Lx * 2))
    T = np.zeros((Ly // B * (Lx // B), n), np.float32); S = np.zeros((Ly, Lx), np.float64)
    t0 = datetime.datetime.now()
    with open(p, 'rb') as f:
        for s in range(0, n, chunk):
            m = min(chunk, n - s)
            a = np.fromfile(f, np.int16, count=m * Ly * Lx).reshape(m, Ly, Lx)
            S += a.sum(0, dtype=np.float64)
            T[:, s:s + m] = a.reshape(m, Ly // B, B, Lx // B, B).mean((2, 4), dtype=np.float32).reshape(m, -1).T
            if (s // chunk) % 20 == 0: print('  %s frame %d / %d  (%.0f s)' % (name, s + m, n, (datetime.datetime.now() - t0).total_seconds()), flush=True)
    np.savez(out, blocks=T, mean=(S / n).astype(np.float32), Ly=Ly, Lx=Lx, B=B, n=n)
    print('written', out, '%.0f s' % (datetime.datetime.now() - t0).total_seconds())
    return out


if __name__ == '__main__':
    run(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 36000)
