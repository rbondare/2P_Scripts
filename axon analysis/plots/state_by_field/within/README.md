# Inside each recording: what happens to the axons when the mouse runs? (RB24)

Code: `axon analysis/state_by_field/`, base `miniforge3\python.exe -B`:
`paw_motion.py all` -> `running.py` (video rule against the ball) -> `within.py` (self-test, test, figure, tables; `within.py figure` redraws only).
Built 2026-12-08. Z: is only read.

**Figure:** `running_within.png`. **Numbers:** `results.txt`, `level.csv`, `fluctuation.csv`.

## Why this test
Every number is a contrast inside one recording, so no field matching and no comparison of brightness between days.

## What was measured
- **Running:** forepaw motion in the body video, one fixed threshold for all recordings. Agrees with the ball in 87-98 % of frames where the ball is usable.
- **Level:** change of F - 0.5 Fneu around a start or stop, % of brightness, with the bleaching drift (same measure at random times) subtracted.
- **Fluctuation:** shared between different fibres (the stage A measure), running against not-running windows.
- **Left out on behaviour alone:** 11-12 14:08 (11 % of camera frames lost), 11-23 14:10 (video and ball agree only 71 %), 10-30 17:44 (4 fibres), 5-plane recordings.

## Results (primary = pool = yes, mean over recordings [95 %])
| | |
|---|---|
| Starts running (10 recordings, 120 starts) | **+9.7 %** [+5.1, +15.3], up in 9 of 10 |
| Stops running (120 stops) | **-7.2 %** [-10.9, -3.9], down in 10 of 10 |
| 20-40 s into continued running | +10.1 % (6 recordings, all above 0) |
| Fluctuation, running / not running | **0.61x** [0.44, 0.82], below 1 in 5 of 5 |

## Controls
- Surroundings (neuropil) do not move: +0.2 % at starts, -0.15 % at stops.
- Control spots (4 recordings) move slightly the other way: -1.5 % at starts, against +9.2 % for the axons there.
- Switch times taken from the ball instead of the video: +5.8 / -4.8 % (5 recordings).
- Flashes and looms near a switch removed. Fluctuation result holds in windows with no switch inside (0.64x, 7 of 7).
- Field shift at switches about 0.4 um in x/y. Depth (z) motion is **not** excluded: one channel, no z-stack.

## Added after seeing the planned test (leads)
- **Face already moving before the run:** still a rise, but smaller (+3 to +11 %) than from stillness (+10 to +28 %). Only 10-29 has both (+19 and +11).
- **Brief pauses** (>= 4 s running, then >= 2 s not): signal drops on most days (mean -4.1 % [-6.4, -2.1]),
  **but not on 11-06 (-0.0, +0.7, +1.3 in its three recordings) or 11-11 (-0.4, -0.2).**

## What it means
- Running goes with a **higher and steadier** axon signal. A flat trace in a running mouse is not evidence of quiet axons.
- Stage A's "11-06 is about half as active" should read "**fluctuated** about half as much". Part of that is expected from running 98 % of the time.
- It is **not shown** that 11-06 was held high: its pauses do not lower the signal. Either the axons stayed up through short pauses, or they did not follow behaviour that day (state or imaging).

## Limits
- One mouse. Running and being active are mostly the same thing here.
- Step sizes differ between days, but later recordings have many more ROIs (60-140 against 11-31), so sizes are not comparable across dates.
