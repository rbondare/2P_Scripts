# Does the running result hold in RB22 and RB23?

Code: `axon analysis/state_by_field/` `paw_motion.py RB22 RB23` -> `calibrate_mice.py` -> `replicate.py` (`replicate.py figure` redraws). Built 2026-12-08.
Figure `replicate.png`, numbers `results.txt`, `replicate.csv`. Same measures and reading rule as the RB24 test.

## Running from the video in the other mice
- RB22: threshold 1.84, balanced accuracy 94 % against two long ball logs.
- RB23: **not confirmed.** Its long ball logs show running 99 % of the time; the only usable log is 74 s (79 %). Threshold 4.96.

## Results
| | RB22, pool = yes (1 rec.) | RB22, all usable | RB23 |
|---|---|---|---|
| Step at running start | +4.7 % [+2.1, +7.8] | +3.0 % [+0.3, +5.6], up in 4 of 5 | too few starts |
| Step at stop | -6.5 % [-10.0, -3.7] | -3.9 % [-6.8, -0.7], down in 4 of 5 | 1 rec., unclear |
| Up-and-down, running / not | 1.08 [0.62, 1.77] | same (only 1 rec.) | 0.41 (1 rec.) |

- RB22's surroundings do not move (+0.2 %). With the RB24 threshold (2.89) its steps are +3.2 / -3.6 %.
- **Replicated in RB22: the signal rises at running start and falls at stop**, at about a third of RB24's size.
- **Not replicated: smaller up-and-down activity while running** (RB22 has almost no long non-running stretches).
- Only one recording per new mouse is marked valid (pool = yes).
- Left out: RB22 10-29 (no camera times), RB23 10-27 13:06 (video and camera counts differ), RB23 11-12 (video and ball disagree).
