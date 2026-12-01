# Expanding loom vs grey screen with the same behaviour (2026-11-30)

## CURRENT version (read this first): grey from the start block / before the expanding loom
Grey periods (asked for by the user): the spontaneous block at session start (1314, 1630); in recordings without one, the 2 min grey before each expanding-loom block (1538, 1549). First 10 s of each skipped; waits between trials never used. Matching and figures as in the section below. This changes the result: no reliable left-over.

- Grey pupil peak 89 % of the loom's (1538 only 81 %: 3.6 min of grey).
- Left over, mean of recordings: 0-2 s +0.012 (behaviour only -0.030, p 0.19), 0-4 s +0.016 (p 0.28). All 45 trials counted once: +0.016 [95 % -0.039, +0.073], above grey in 24; 0-4 s +0.023 [-0.034, +0.081], 22.
- Per recording 0-2 s: -0.01 / +0.07 / -0.06 / +0.05 (1314 / 1630 / 1538 / 1549). Other matching rules, same grey: +0.01 to +0.05.
- Trials follow their grey: r 0.63 within recordings, slope 0.94.
- Average over all trials: peak 0.27 loom, 0.22 grey.
- Other grey choices (0-2 s / 0-4 s): before any loom block +0.022 / +0.020; before + after expanding +0.028 / +0.030; all grey +0.036 / +0.033.
- **Baseline sensitivity** (all trials, 0-2 s; grey already rises before its "onset", loom is flat): baseline -3..-1 s -0.029, -2..0 (used) +0.016, -1..0 +0.047, -0.4..0 +0.066, no baseline (level itself) +0.002. Matching the 2 s before onset in 3 steps did not remove the ramp or change the result.
- Figure `loom_vs_grey_instances_regression.png` (replaces the 15-panel one): average trace and difference over all trials; per window, loom vs grey regression and per-trial difference. Numbers `regression.txt`; previous all-grey numbers `instances_allgrey.txt`, `regression_allgrey.txt`.

## Previous version, all grey periods: grey instances with a pupil rise as big, plus eye movements
Code: `axon analysis/cross_session/loom_vs_grey_instances.py` (no argument = run, `design` = compare matching rules on behaviour only, `figures` = redraw).
- Each loom trial gets 3 real grey moments (start at any 0.2 s bin, >= 4 s apart) whose pupil rise at the trial's own peak time is at least as big, and which agree in whisking, face motion, chest / ball-surface motion, eye speed, saccades, eyelid and jaw (whisking and face weighted x4). Grey shading = SEM over trials of each trial's grey mean, as for blue (narrower partly because it averages 3 moments).
- 45 of 50 loom trials. 6 trials have too few grey rises that big and use the biggest there are. Grey pupil peak = 92 % of the loom's (mean curve).

| how grey was picked | grey pupil peak | left 0-2 s (p) | left 0-4 s (p) |
|---|---|---|---|
| pupil rise not matched | 43 % | +0.089 (0.002) | +0.064 (0.016) |
| pupil curve matched, loosely | 84 % | +0.058 (0.008) | +0.053 (0.038) |
| pupil curve matched | 91 % | +0.051 (0.008) | +0.040 (0.054) |
| as big, all signals equal | 93 % | +0.036 (0.034) | +0.032 (0.15) |
| **as big (main)** | 92 % | **+0.036 (0.052)** | **+0.033 (0.17)** |
| as big, whisking tightest | 90 % | +0.034 (0.036) | +0.023 (0.21) |
| as big, 1 instance per trial | 86 % | +0.041 (0.042) | +0.029 (0.30) |
| weighted grey, pupil first | 99 % | +0.040 (0.024) | +0.034 (0.10) |

- Loom against all of grey, nothing matched: +0.18 (0-2 s), +0.14 (0-4 s). Behaviour-only simulated axons give about -0.02 (0-2 s).
- Eye movements add little: +0.043 (whisking, running, pupil) -> +0.039 (+ eye speed, saccades) -> +0.036 (+ eyelid, jaw).
- Main rule per recording, 0-2 s: +0.01 / +0.07 / +0.03 / +0.03 (1314 / 1630 / 1538 / 1549). Positive in most single ROIs in 1630 (17/20) and 1538 (11/13) only.
- Left to match: the loom's whisking starts a little faster, eyelid a little wider. The three "as big" versions with different whisking gaps give the same left-over.
- If the loom's pupil bump is partly a light response (not shown either way), requiring equal grey dilations picks stronger arousal than the loom had, and +0.04 is on the low side.
- The matching rules were revised several times after earlier axon results had been seen; each revision was driven by behaviour balance, and all versions are listed.
- Figures: `loom_vs_grey_instances.png`, `loom_vs_grey_instances_pupil_share.png`, `loom_vs_grey_instances_all_signals.png`. Numbers: `instances.txt`, `design_check.txt`.

### When the grey moments come from
Same recording only; grey = spontaneous block + 120 s grey before / after every looming block (expanding or receding), first 10 s of each skipped, inter-trial waits not used. 1314: 22 of 33 moments from the spontaneous block (0-5 min; loom trials 23-42 min). 1630: all from the spontaneous block (0-5 min; looms 13-27 min). 1538, 1549: grey around loom blocks, typically 1.5-2 min from the trial. Each moment has its own -2..0 s subtracted, the 3 moments of a trial are averaged, then trials within a recording, then recordings equally.

### Trial-by-trial regression (`loom_vs_grey_instances_regression.png`, `regression.txt`)
Loom trial (y) on its own grey instances (x), 45 trials, main rule.
- Axons 0-2 s: r 0.68 (0.65 with recording means removed), slope 0.95, intercept +0.045; 28 of 45 above the equality line; median loom - grey +0.048; paired signed-rank p 0.18, sign test p 0.14.
- Axons 0-4 s: r 0.67, slope 1.07, intercept +0.030; 24 of 45 above; median +0.009; p 0.40.
- Per recording r (0-2 s): 0.36 / 0.70 / 0.45 / 0.80 (1314 / 1630 / 1538 / 1549).
- Simulated behaviour-only axons give a much weaker relation (slope 0.40, within r 0.31, 95 % up to 0.56): the linear simulation underestimates how much behaviour predicts these axons, so the "behaviour alone" chance level is a rough guide.
- The pupil row (r 0.93) is matched by construction, not a result.

The sections below are the first pass (weighted grey, pupil only partly matched, no eye signals).

Question: if the axons at the expanding loom are compared with spontaneous grey-screen moments of the same whisking / pupil / running, is anything left?

Code: `axon analysis/cross_session/loom_vs_grey.py` (run with `miniforge3\python.exe`; no argument = 1 s bins, `fine` = finer bins, `controls` = early-window blebs, `figures` = redraw).
Recordings: pool = yes with expanding looms: RB22_261023_1314, RB24_261021_1630, RB24_261023_1538, RB24_261105_1549 (50 trials, 48 used; 2 mice).

## Method
- Grey = spontaneous block + recorded 120 s grey around looming blocks. 1630 has only the 5 min block at the start of the session.
- Axon change = window mean minus -2..0 s, signal-like ROI mean. Windows: 0-4 s (as V4) and 0-2 s (added after seeing the traces).
- Behaviour matched as a time course: whisking, whisker-pad motion, ball-surface and chest motion in the body video (running), pupil.
- Two matching methods (weights on all grey windows; 3 nearest windows per trial + linear correction) x two bin widths = 4 variants.
- Chance = simulated axons that are behaviour only, through the same pipeline. Its mean is not zero.
- A first version matched only the 0-4 s average of each behaviour. It was dropped because the whisking burst and pupil bump of the loom stayed unmatched.

## Result (mean of 4 recordings, dF/F, range over the 4 variants)
| matched | first 2 s | whole 0-4 s |
|---|---|---|
| nothing (plain grey) | +0.18 | +0.14 |
| whisking + face | +0.10 to +0.11 | +0.07 to +0.09 |
| + running | +0.11 to +0.14 | +0.06 to +0.11 |
| + pupil before onset | +0.10 to +0.12 (p <= 0.004) | +0.05 to +0.09 (p 0.02-0.20) |
| + pupil during loom | +0.045 to +0.10 (p 0.004-0.07) | +0.01 to +0.07 (p 0.05-0.95) |

- About half of the response is covered by whisking and face motion. What is left is mostly a fast axon rise in the first ~1.5 s, higher than in matched grey in all 4 recordings.
- Per recording (first 2 s, fine bins, weights): pupil before +0.05 / +0.07 / +0.19 / +0.08 (1314 / 1630 / 1538 / 1549; p < 0.05 only 1630 and 1538); pupil during +0.04 to +0.05 each, none p < 0.05.
- The early left-over is positive in most single ROIs; blebs and rejected ROIs are near zero (`controls_early.txt`).
- The pupil during the loom cannot be fully matched: the bump at ~1.2 s is larger than any weighted grey set gives. The receding loom (largest at onset) gives a bump at ~0.8 s with much less axon activity, which suggests a screen-brightness part. Not established.
- Receding loom, same pipeline (3 recordings): response about 0 to begin with, no clear left-over. Expanding minus receding was not tested.

## Not covered
Eye movements, blinks / eyelid, jaw; movement the video measures miss; z motion. No luminance-only control stimulus exists, so "visual" cannot be separated from "startle not seen by these measures".

## Files
`loom_vs_grey_summary.png` (both windows), `loom_vs_grey_traces_fine.png` / `loom_vs_grey_traces.png` (axon and behaviour, loom vs matched grey), `results.txt` / `results_fine.txt` (every recording, variant and matching level).
