# Same axons, different recordings: is it the animal's state?

Code: `axon analysis/state_by_field/`, run with the base `miniforge3\python.exe -B`, in this order:
`sbf.py` (self-test) -> `prepare.py` (matching, overlays, drift) -> `paw_motion.py` (body videos, about 5 min) -> `stage_a.py` (checks, figure, tables).
Built 2026-12-07. Z: is only read.

**Stage A is done (one field). Stage B (the other fields, unmatched recordings, one HTML page) is not started.**

## What was compared
RB24 11-05 14:23 (reference), 15:20 (same-day repeat), 15:49, and 11-06 13:17; 37 shared ROIs on 10 fibres. Borderline support: 11-04 15:40 (first 10 min only, then it drifts out of plane) and 11-06 15:29.

**Activity** = fluctuation shared between different fibres, % of brightness, in 20 s windows. Photon noise does not add to it. It says nothing about a steadily raised level.

## Checks before the result (all passed)
- Imaging and behaviour share a clock: lag 0.0 s in all six recordings.
- Half the light with matching extra noise changes the activity by under 1 %.
- Control spots (not axons) share -0.17 to 0.17 of what the axons share (picked for 11-05 only).

## Planned test: same face movement, same activity?
Ratio to 11-05 14:23 [95 %]:

| recording | whole recording | moving throughout |
|---|---|---|
| 11-05 15:20 (repeat) | 0.92 [0.70, 1.18] | 0.78 [0.48, 1.15] |
| 11-05 15:49 | 1.47 [1.12, 1.85] | 0.83 [0.31, 1.28] (14 windows) |
| 11-06 13:17 | 0.51 [0.26, 0.69] | 0.55 [0.27, 0.78] |
| 11-06 15:29 (borderline) | 0.44 [0.16, 0.63] | 0.46 [0.10, 0.72] |
| 11-04 15:40 (borderline) | 1.13 [0.86, 1.44] | 0.98 [0.54, 1.37] |

- **11-06 is about half as active even while moving.** Holds with 10 s and 60 s windows, without flash / loom windows and matched on face-motion level. With only the first 20 min of every recording it is 0.64 [0.38, 1.04], which no longer excludes 1.
- **11-05 15:49 looks more active mainly because of what happened in it.** While moving it does not differ. Its excess is in windows with stillness, where it was also stiller than the others, and partly in its flashes / looms (whole recording without them: 1.23 [1.00, 1.51]).

## Added after seeing the planned test (treat as leads, not results)
- 11-06 13:17 stays lower after matching for movement history (0.54), pupil size (0.46) and using axon-only brightness (0.63). The borderline 15:29 does not differ once matched on pupil (0.82 [0.22, 1.29]).
- **Running**, measured from forepaw motion in the body video (AUC 0.98 against the ball where the ball is usable): 11-06 ran 98 % and 96 % of the time, 11-05 34-72 %.
- On 11-05, running windows have 0.52x [0.40, 0.71] the activity of non-running windows. Control spots do not change with running.
- With both days running, 11-06 / 11-05 is 0.68 [0.35, 0.90]: closer, still lower.
- **It does not line up all days:** while running, 11-04 is 1.44x [1.03, 1.98] the reference, with paw motion at least as strong as on 11-06.
- The 11-06 ball reads 2-4 times faster than other days: use it for neither speed nor, alone, run / not run.

## Limits
- One mouse, one field, one day (11-06) carrying the main difference.
- Optics on 11-06 are not excluded: stage 1 of `same_field_days` found vessel-scale contrast +58 % on 11-06 13:17. No control spots were picked for 11-06.
- A flat trace during constant running may mean steadily active, not quiet. One green channel with bleaching cannot tell.

## Files
`A_state.png` (the page), `A_activity.csv`, `A_running.csv`, `A_sensitivity.csv` (every check), `A_checks.txt`, `match/sbf_A/check_overlays.png` and `match/sbf_B/check_overlays.png` (look at these to confirm the matches).
