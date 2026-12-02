#!/usr/bin/env python3
"""
Re-run only the suite2p REGISTRATION of a finished recording with rigid (nonrigid=False) correction, into a separate
folder, to test whether the non-rigid (block-wise) correction creates artefacts in the traces.

Everything else is copied from what the original run actually used (<recording>\\suite2p\\settings.npy and db.npy:
same TIFF list, reference-frame settings, spatial taper, smoothing, maxregshift ...). Only changed:
  registration.nonrigid -> False        (the point of the test)
  run.do_detection      -> False        (registration only; ROIs of the original run are reused for the comparison)
  save_path0 / fast_disk -> a local folder (the raw TIFFs on Z: are only read; nothing in <recording>\\suite2p is touched)

Output: <out>\\suite2p\\plane0\\data.bin (rigid-registered movie, same frame order as the original data.bin) + ops.npy
(rigid yoff/xoff per frame in reg_outputs/ops).

Usage (suite2p_venv):
    python rigid_registration_test.py "Z:\\Group Members\\Rima\\DATA_2P\\AnimalRB22_261027_1138" [--out <folder>]
"""
import argparse
import os

import numpy as np
from suite2p import run_s2p

p = argparse.ArgumentParser()
p.add_argument("recording")
p.add_argument("--out", default=None, help="default: C:\\Users\\rbondarenko\\suite2p_output\\<recording name>_rigid")
p.add_argument("--raw", default=None, help="folder with a local copy of the raw TIFFs (suite2p stalled reading the 44 GB "
                                           "TIFF over the network, so copy them locally first); default: the recording folder")
a = p.parse_args()

rec = a.recording.rstrip("\\/")
name = os.path.basename(rec)
out = a.out or os.path.join(r"C:\Users\rbondarenko\suite2p_output", name + "_rigid")
os.makedirs(out, exist_ok=True)

settings = np.load(os.path.join(rec, "suite2p", "settings.npy"), allow_pickle=True).item()
db = np.load(os.path.join(rec, "suite2p", "db.npy"), allow_pickle=True).item()

settings["registration"]["nonrigid"] = False
settings["run"]["do_detection"] = False
settings["run"]["do_deconvolution"] = False
settings["io"]["save_mat"] = False

db["data_path"] = [a.raw or rec]
db["save_path0"] = out
db["fast_disk"] = out
if "file_list" in db and db["file_list"] is not None:
    db["file_list"] = list(db["file_list"])
db["first_files"] = db.get("first_files")

print("recording:", rec)
print("output   :", out)
print("nonrigid :", settings["registration"]["nonrigid"], "| tifs:", len(db.get("file_list") or []))
if os.path.exists(os.path.join(out, "suite2p", "plane0", "data.bin")):
    print("data.bin already exists in the output folder - suite2p would reuse/overwrite it; remove the folder first")

run_s2p(settings=settings, db=db)
print("done")
