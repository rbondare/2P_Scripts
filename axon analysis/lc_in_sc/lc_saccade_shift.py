"""Motion check of the saccade result: is the rigid brain shift (suite2p x/y offsets, excursion from the 100 s running mean) larger in the saccade windows than in their matched control windows?
usage: python lc_saccade_shift.py [session ...]     -> cache/saccshift_<session>.pkl   (needs cache/sacc_<session>.pkl)
The pairs are those of lc_saccade.py (res['all_post']: focal_bins, ref_bins = control window anchors per focal window); window = 0..1.6 s after the anchor, 5 Hz grid."""
import sys, os, time, traceback
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lc_common import *


def win_means(x, idx, a, b):
    out = np.full(len(idx), np.nan)
    for k, i in enumerate(idx):
        seg = x[i + a:i + b]
        if i + a >= 0 and i + b <= len(x) and np.isfinite(seg).sum() >= 0.8 * (b - a): out[k] = np.nanmean(seg)
    return out


def run(name):
    f = os.path.join(CACHE, 'sacc_%s.pkl' % name)
    if not os.path.exists(f): return None
    R = pickle.load(open(f, 'rb')); rr = R.get('res', {}).get('all_post')
    if not rr or 'focal_bins' not in rr: return None
    S = Sess(name, with_rejected=False, verbose=False)
    if 'shift' not in S.beh: return None
    sh = S.beh['shift']; sd = np.nanstd(sh); a, b = 0, int(round(1.6 / DT)); fb = rr['focal_bins']; refs = rr['ref_bins']
    xf = win_means(sh, fb, a, b); xr = np.array([np.nanmean(win_means(sh, np.asarray(r), a, b)) for r in refs]); ok = np.isfinite(xf) & np.isfinite(xr)
    d = (xf[ok] - xr[ok]) / sd; r_ = np.random.default_rng(0)
    bs = np.array([d[r_.integers(0, len(d), len(d))].mean() for _ in range(2000)])
    out = dict(name=name, n=int(ok.sum()), diff_sd=float(d.mean()), lo=float(np.percentile(bs, 2.5)), hi=float(np.percentile(bs, 97.5)), shift_sd_px=float(sd), frac_focal_above_ctrl=float((d > 0).mean()))
    pickle.dump(out, open(os.path.join(CACHE, 'saccshift_%s.pkl' % name), 'wb')); print(name[6:], out, flush=True); return out


if __name__ == '__main__':
    names = [a for a in sys.argv[1:]] or usable()
    for n in names:
        try: run(n)
        except Exception as e: traceback.print_exc()
    print('SHIFT_DONE')
