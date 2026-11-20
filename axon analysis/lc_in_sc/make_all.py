"""Rebuild the LC-axons-in-SC exploration (axon analysis/lc_in_sc -> plots/lc_in_sc).   usage: python make_all.py [--figures-only]
Run with miniforge3\\envs\\suite2p_venv\\python.exe.  Needs Z: (suite2p traces, recordings DB) and the caches of recording_figures / matched_behaviour / axon_groups / axon_factors.

order (each step caches per session, add --force to the step script to recompute):
  1 lc_ref_checks.py            leak test / neuropil coefficient / rejected-ROI coupling                (~10 min, 4 processes)
  2 lc_stim.py                  trial tables, pseudo-onsets, native-rate latency                          (~1 min)
  3 lc_saccade.py               matched saccade analysis; variants via SACC_VARIANT=pupilin_dyn | shiftm | shiftm_all    (~10-15 min each, default NW=4)
  4 lc_saccade_shift.py         brain shift in saccade windows vs matched controls
  5 axon_groups/ag_run.py <session> --nrep 30  and  axon_factors/fm_run.py <session>   for the sessions of fig D (not run here)
  6 lc_fig_A.py .. lc_fig_D.py  figures
"""
import sys, os, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); PY = sys.executable
if '--figures-only' not in sys.argv:
    for s in ('lc_ref_checks.py', 'lc_stim.py', 'lc_saccade.py', 'lc_saccade_shift.py'): subprocess.run([PY, os.path.join(HERE, s)], check=False)
    for v in ('pupilin_dyn', 'shiftm'): subprocess.run([PY, os.path.join(HERE, 'lc_saccade.py')], env=dict(os.environ, SACC_VARIANT=v), check=False)
for s in ('lc_fig_A.py', 'lc_fig_B.py', 'lc_fig_C.py', 'lc_fig_D.py'): subprocess.run([PY, os.path.join(HERE, s)], check=False)
