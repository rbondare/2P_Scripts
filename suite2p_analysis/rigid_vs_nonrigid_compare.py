#!/usr/bin/env python3
"""
Do the non-rigid (block-wise) suite2p shifts create artefacts in the traces?  Compare the original (non-rigid) run of
a recording with a rigid-only re-registration made by rigid_registration_test.py.

The ROIs of the original run (stat.npy, only iscell == 1) are extracted from BOTH registered movies with suite2p's own
extraction (same masks, same neuropil), so the only difference between the two sets of traces is the registration.
Original traces come from the original F.npy / Fneu.npy (not recomputed).

Outputs (in <out>\\compare\\): rigid_F.npy / rigid_Fneu.npy (all ROIs of stat.npy), compare.png, compare.txt.

Usage (suite2p_venv):
    python rigid_vs_nonrigid_compare.py "Z:\\Group Members\\Rima\\DATA_2P\\AnimalRB22_261027_1138" [--out <rigid folder>]
"""
import argparse
import os

import numpy as np
import torch
from scipy.ndimage import percentile_filter, uniform_filter1d
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from suite2p.io import BinaryFile
from suite2p.extraction.extract import extraction_wrapper

p = argparse.ArgumentParser()
p.add_argument("recording")
p.add_argument("--out", default=None)
a = p.parse_args()
rec = a.recording.rstrip("\\/")
name = os.path.basename(rec)
out = a.out or os.path.join(r"C:\Users\rbondarenko\suite2p_output", name + "_rigid")
cmp_dir = os.path.join(out, "compare")
os.makedirs(cmp_dir, exist_ok=True)

orig = os.path.join(rec, "suite2p", "plane0")
rig = os.path.join(out, "suite2p", "plane0")
stat = np.load(os.path.join(orig, "stat.npy"), allow_pickle=True)
iscell = np.load(os.path.join(orig, "iscell.npy"))[:, 0] > 0
F_nr = np.load(os.path.join(orig, "F.npy"), mmap_mode="r")
Fn_nr = np.load(os.path.join(orig, "Fneu.npy"), mmap_mode="r")
ops_nr = np.load(os.path.join(orig, "ops.npy"), allow_pickle=True).item()
reg_nr = np.load(os.path.join(orig, "reg_outputs.npy"), allow_pickle=True).item()
ops_r = np.load(os.path.join(rig, "ops.npy"), allow_pickle=True).item()
Ly, Lx = ops_r["Ly"], ops_r["Lx"]
settings = np.load(os.path.join(rec, "suite2p", "settings.npy"), allow_pickle=True).item()
T = F_nr.shape[1]

f_r = os.path.join(rig, "rigid_F.npy")
if not os.path.exists(f_r):
    with BinaryFile(Ly, Lx, os.path.join(rig, "data.bin"), n_frames=T) as f:
        assert f.shape[0] == T, (f.shape, T)
        Fr, Fnr_, _, _ = extraction_wrapper(stat, f, settings=settings["extraction"],
                                            device=torch.device("cuda"))
    np.save(f_r, Fr)
    np.save(os.path.join(rig, "rigid_Fneu.npy"), Fnr_)
F_r = np.load(f_r)
Fn_r = np.load(os.path.join(rig, "rigid_Fneu.npy"))

idx = np.where(iscell)[0]
fs = 30.0
BIN = 3  # -> 10 Hz


def dff(F, Fn):
    x = F[idx] - 0.7 * Fn[idx]
    n = x.shape[1] // BIN * BIN
    x = x[:, :n].reshape(len(idx), -1, BIN).mean(2)
    base = np.stack([percentile_filter(r, 10, size=600, mode="nearest") for r in x])  # 60 s, 10th percentile
    return (x - base) / np.maximum(base, 1.0), base


dn, bn = dff(np.asarray(F_nr), np.asarray(Fn_nr))
dr, br = dff(F_r, Fn_r)
Tb = dn.shape[1]
t = np.arange(Tb) * BIN / fs

# ---- motion regressors (10 Hz bins) -------------------------------------------------------------------------------
def b(v):
    return np.asarray(v[:Tb * BIN], float).reshape(-1, BIN).mean(1)


ry, rx = b(ops_r["yoff"]), b(ops_r["xoff"])
rig_speed = np.hypot(np.gradient(ry), np.gradient(rx))
# non-rigid: local residual shift = block shift of the block nearest to the ROI centre
from suite2p.registration.nonrigid import make_blocks
yo1 = np.asarray(reg_nr["yoff1"])[:Tb * BIN]
xo1 = np.asarray(reg_nr["xoff1"])[:Tb * BIN]
# block layout is not stored in ops.npy: rebuild it exactly as suite2p did (same Ly, Lx, block_size)
yblock, xblock = make_blocks(Ly, Lx, tuple(settings["registration"]["block_size"]))[:2]
assert len(yblock) == yo1.shape[1], (len(yblock), yo1.shape)   # must match the stored per-block shifts, else stop
bc_y = np.array([np.mean(v) for v in yblock])
bc_x = np.array([np.mean(v) for v in xblock])
roi_block = []
res_local = []
for i in idx:
    cy, cx = np.mean(stat[i]["ypix"]), np.mean(stat[i]["xpix"])
    k = int(np.argmin((bc_y - cy) ** 2 + (bc_x - cx) ** 2))
    roi_block.append(k)
    res_local.append(np.hypot(b(yo1[:, k]), b(xo1[:, k])))
res_local = np.array(res_local)


def hp(x, w=30):  # remove slow (3 s) part
    return x - uniform_filter1d(x, w, axis=-1, mode="nearest")


def corr_rows(x, y):
    x = x - x.mean(-1, keepdims=True)
    y = y - y.mean(-1, keepdims=True)
    return (x * y).sum(-1) / np.sqrt((x ** 2).sum(-1) * (y ** 2).sum(-1) + 1e-12)


rows = []
rows.append("ROIs (iscell==1): %d | frames %d | 10 Hz bins %d" % (len(idx), T, Tb))
rows.append("rigid shift range y %d..%d x %d..%d (rigid run)" % (ops_r["yoff"].min(), ops_r["yoff"].max(), ops_r["xoff"].min(), ops_r["xoff"].max()))
r_all = corr_rows(dn, dr)
r_hp = corr_rows(hp(dn), hp(dr))
rows.append("corr(dF/F nonrigid, dF/F rigid), all freq: median %.3f  min %.3f  5th pct %.3f" % (np.median(r_all), r_all.min(), np.percentile(r_all, 5)))
rows.append("same after removing > 3 s trends (fast part): median %.3f  min %.3f" % (np.median(r_hp), r_hp.min()))
sd_n, sd_r = dn.std(1), dr.std(1)
sd_d = (dn - dr).std(1)
rows.append("dF/F std  nonrigid median %.3f | rigid %.3f | std of difference %.3f (%.0f%% of nonrigid std)" % (np.median(sd_n), np.median(sd_r), np.median(sd_d), 100 * np.median(sd_d / sd_n)))
rows.append("baseline F (10th pct, median over time & ROIs): nonrigid %.1f | rigid %.1f" % (np.median(bn), np.median(br)))
# coupling of the fast dF/F with motion
cn_rig = corr_rows(hp(dn), np.broadcast_to(hp(rig_speed), dn.shape))
cr_rig = corr_rows(hp(dr), np.broadcast_to(hp(rig_speed), dr.shape))
cn_loc = corr_rows(hp(dn), hp(res_local))
cr_loc = corr_rows(hp(dr), hp(res_local))
rows.append("corr of fast dF/F with rigid frame-to-frame speed: nonrigid median %.3f | rigid %.3f" % (np.median(cn_rig), np.median(cr_rig)))
rows.append("corr of fast dF/F with local non-rigid residual shift: nonrigid %.3f | rigid %.3f" % (np.median(cn_loc), np.median(cr_loc)))
# noise level and shift dependence of the difference (30 Hz, corrected traces F - 0.7 Fneu)
ca = np.asarray(F_nr)[idx] - 0.7 * np.asarray(Fn_nr)[idx]
cb = F_r[idx] - 0.7 * Fn_r[idx]
na = np.diff(ca, axis=1).std(1) / np.sqrt(2)
nb_ = np.diff(cb, axis=1).std(1) / np.sqrt(2)
rows.append("frame-to-frame noise (F units): nonrigid median %.2f | rigid %.2f | rigid noisier in %d/%d ROIs" % (np.median(na), np.median(nb_), (nb_ > na).sum(), len(idx)))
n1 = ca.shape[1] // 30 * 30
c1 = [np.corrcoef(x[:n1].reshape(-1, 30).mean(1), y[:n1].reshape(-1, 30).mean(1))[0, 1] for x, y in zip(ca, cb)]
rows.append("corr of 1-s means (nonrigid vs rigid): median %.3f  min %.3f" % (np.median(c1), np.min(c1)))
ds = []
for j, k in enumerate(roi_block):
    sh = np.hypot(yo1[:, k], xo1[:, k])
    d = np.abs(ca[j, :len(sh)] - cb[j, :len(sh)])
    ds.append((np.mean(d[sh >= 2]) / np.mean(d[sh < 1])) if (sh >= 2).sum() > 100 else np.nan)
ds = np.array(ds)
rows.append("|nonrigid - rigid| in frames with local shift >= 2 px vs < 1 px (ratio; 1 = no dependence): median %.2f  (%d ROIs with enough frames)" % (np.nanmedian(ds), np.isfinite(ds).sum()))
rows.append("local shift at the ROIs: median %.2f px | 95th pct %.2f px | frames >= 2 px: %.1f%%" % (np.median(res_local), np.percentile(res_local, 95), 100 * np.mean(res_local >= 2)))
txt = "\n".join(rows)
print(txt)
open(os.path.join(cmp_dir, "compare.txt"), "w").write(txt + "\n")

# ---- figure -------------------------------------------------------------------------------------------------------
order = np.argsort(r_hp)
show = [order[0], order[len(order) // 4], order[len(order) // 2], order[-1]]
fig = plt.figure(figsize=(14, 10), constrained_layout=True)
gs = fig.add_gridspec(4, 2, width_ratios=[2.2, 1])
for j, k in enumerate(show):
    ax = fig.add_subplot(gs[j, 0])
    sl = slice(int(120 * 10), int(240 * 10))  # 2 min
    ax.plot(t[sl], dn[k, sl], lw=0.8, label="non-rigid (original)")
    ax.plot(t[sl], dr[k, sl], lw=0.8, label="rigid")
    ax.set_title("ROI %d  (fast-part corr %.2f)" % (idx[k], r_hp[k]), fontsize=9, loc="left")
    ax.set_ylabel("dF/F")
    if j == 0:
        ax.legend(fontsize=8, ncol=2)
ax.set_xlabel("time (s)")
ax = fig.add_subplot(gs[0, 1])
ax.hist(r_hp, bins=20)
ax.set_title("Same ROI, two registrations: fast dF/F correlation", fontsize=9, loc="left")
ax = fig.add_subplot(gs[1, 1])
ax.scatter(cn_loc, cr_loc, s=12)
lim = [min(cn_loc.min(), cr_loc.min()), max(cn_loc.max(), cr_loc.max())]
ax.plot(lim, lim, "k:", lw=0.8)
ax.set_xlabel("non-rigid: corr with local residual shift")
ax.set_ylabel("rigid: same")
ax.set_title("Does the trace follow the non-rigid shift?", fontsize=9, loc="left")
ax = fig.add_subplot(gs[2, 1])
ax.scatter(sd_n, sd_r, s=12)
m = max(sd_n.max(), sd_r.max())
ax.plot([0, m], [0, m], "k:", lw=0.8)
ax.set_xlabel("dF/F std non-rigid")
ax.set_ylabel("dF/F std rigid")
ax.set_title("Trace size", fontsize=9, loc="left")
ax = fig.add_subplot(gs[3, 1])
ax.hist(res_local.ravel(), bins=50)
ax.set_xlabel("local non-rigid shift magnitude (px)")
ax.set_title("Non-rigid shift distribution (clip = 5 px)", fontsize=9, loc="left")
fig.savefig(os.path.join(cmp_dir, "compare.png"), dpi=110)
print("saved", cmp_dir)
