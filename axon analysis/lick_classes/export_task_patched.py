"""Task-table export (task_deep_dive/export_task_events.py) with two per-session patches of the generated MATLAB wrapper, for the two sessions the stock script refuses:
  RB23_261112_1746  PARTIAL session (water ran out; suite2p on the first TIFFs only, traces NaN-padded)       -> crop_to_valid = true (the task script's own option for exactly this)
  RB24_261111_1452  task stopped after 69 of 120 planned trials (lickData has 69 columns for 4 x 30 planned)   -> the two sanity asserts that need >= 3 complete subsessions are relaxed to '<= planned'
  RB23_261030_1546  only 3 of the 4 planned subsessions were run (90 trials)                               -> same relaxation
The patched table must pass the rig's own lick-count check (dd_common.Task.check_segments) before it is used: see lick_classes.py (verify step).
usage: python export_task_patched.py <session> [...]    env TASK_OUT = output folder (as the stock script)
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'task_deep_dive'))
import export_task_events as ee

_build = ee.build
A1 = ("assert(~has_lick || (lick_sz(2) <= S.trials * S.subsessions && lick_sz(2) > (S.subsessions - 1) * S.trials),", "assert(~has_lick || (lick_sz(2) <= S.trials * S.subsessions),")
A2 = ("assert(nTr <= S.trials * S.subsessions && nTr > (S.subsessions - 1) * S.trials,", "assert(nTr <= S.trials * S.subsessions,")
A3 = ("no_rf = ~any(rf1 > 1);", "no_rf = sum(rf1 > 1) < 5;")      # 10-28 stimulus code: only trial 1 has a real red-frame anchor (the other entries are the placeholder 0) -> clock from the lick-triggered face motion
PATCH = {
    'AnimalRB23_261112_1746': [("crop_to_valid = false;", "crop_to_valid = true;")],
    'AnimalRB24_261111_1452': [A1, A2],          # stopped after 69 of 4 x 30 planned trials
    'AnimalRB22_261028_1539': [A3],
    'AnimalRB23_261028_1714': [A3],
    'AnimalRB23_261030_1546': [A1, A2],          # 3 of the 4 planned subsessions were run (90 lick columns, 4 x 30 planned)
    'AnimalRB24_261028_1826': [A3],              # same 10-28 stimulus code (without the patch every lick time came out as -inf)
}


def build(session):
    txt = _build(session)
    for old, new in PATCH.get(session, []):
        assert old in txt, 'patch target not found for %s: %s' % (session, old[:50])
        txt = txt.replace(old, new, 1)
    return txt


ee.build = build

if __name__ == '__main__':
    wdir = os.environ.get('TASK_WRAP_DIR', r'C:\Users\rbondarenko\2P_cache\task_wrap_lick_p')
    for s in sys.argv[1:]: ee.run(s, wdir)
