# The same axon on three days: does its correlation with behaviour change?  (RB24 11-05, 11-06, 11-09)

Question (user, 2026-12-14): in one axon that is clearly the same in the images, with the same task, is there a day with coupling to behaviour, a day without (11-06) and a day with it again?
Code: `axon analysis/state_by_field/same_axon_three_days.py` (header explains the stages; `DAY1=1520 FIBRE=0 miniforge3\python.exe -B ... pick | survey | all`). Z: is only read. Nothing committed.

## Choice of recordings
Same task in all three: lick task, 100 % centre square, adaptive level 2.5, spout (level mix differs: L2 / L3 5 / 35 on 11-05 15:20, 24 / 96 on 11-06 13:17, 59 / 61 on 11-09).
Day 1 = 11-05 15:20 (23 min; 14:23 gave only one fibre matched on all three days). Three-check verdicts of the recordings: follows / can't tell (11-06) / follows.

## Choice of the axon (user-selected, not ranked by signal)
An automatic pick by signal-to-noise chose tiny single-ROI pieces (boutons / blebs); the user rejected that. Now: every day-1 fibre (touching suite2p ROIs) is numbered and measured (`0_pick_overview_1520.png`,
`results.txt`); fibre-like = at least 10 um long: fibre 0 (37 um, 21 ROIs), 2 (23, 14), 13 (17, 2), 3 (16, 9), 4 (12, 8); the other 14 are 1.4-8 um. `0_pick_confirm_1520.png` shows each on its own contrast on every day.
**The user confirmed fibre 0 only** ("only the axon in the first row is looking good"). Fibres 2, 13, 4 are found on 11-06 (r 0.87 / 0.89 / 0.90) but not convincingly on 11-09; fibre 3 is too near the top edge for days 2-3.

## Finding the axon again (no whole-field registration)
A 20 um patch around the fibre is slid over the other recording's mean image (masked normalised cross-correlation of band-passed z images, +-25 um; +-40 um for later days). Accepted when r >= 0.45,
>= 0.10 above the best peak more than 8 um away, and within 3 um of the whole-field shift (check only). Fibre 0: 11-06 r 0.80 (2nd 0.30, 0.0 um off), 11-09 r 0.47 (2nd 0.36, 1.2 um off: weak, only the upper arm is recognisable, 11 ROIs),
11-11 14:52 r 0.52, 11-11 16:26 r 0.54, 11-12 14:08 r 0.51, 11-23 not found (30 um off). `0_survey_later_days_1520.png`, `survey_results.txt`.
No recording after 11-06 other than 11-09 has a "coupling is back" verdict (11-11 14:52 follows weakly, 11-11 16:26 does not, 11-12 14:08 has no usable behaviour record: camera frame drops).

## Result, fibre 0 (`2_axon_0.png`, `3_fibre_0_all_days.png`, `results.txt`)
| recording | r with behaviour state (chance) | r inside running seconds only (chance) | running | axon SD |
|---|---|---|---|---|
| 11-05 15:20 | +0.56 (0.16) | +0.41 (0.18) | 72 % | 9.0 % |
| 11-06 13:17 | +0.10 (0.08) | +0.11 (0.07) | 98 % | 4.4 % |
| 11-09 15:06 | +0.21 (0.07) | +0.16 (0.08) | 90 % | 11.4 % |
| 11-11 14:52 (extra) | +0.06 (0.06) | +0.15 (0.06) | 98 % | 8.2 % |
| 11-11 16:26 (extra) | +0.19 (0.14) | +0.29 (0.14) | 91 % | 10.9 % |
Reading: the same fibre follows behaviour strongly on 11-05, only just above chance on 11-06 (rolling 5-min r mostly 0 to +0.3, dips to -0.45 late) and comes back on 11-09 at about a third of the day-1 level.
The behaviour spread inside the running seconds is the same on all days (state SD 0.46-0.62), so a narrow range inside running does not explain the low r on 11-06; the whole recording has no still-versus-running contrast on 11-06
(98 % running). The fibre's own fluctuations are half as large on 11-06 (SD 4.4 % against 8-11 %).
Limits: one fibre; 11-09 is a weak image match covering part of the fibre; the 11-06 plane differs at axon scale from 11-05 (`../why_1106/README.md`); level mix differs; 5-min stretch chosen by behaviour only.

## Next (user, 2026-12-14)
Repeat with a stimulus instead of a task: choose a stimulus (for example looming) with recordings on three days and follow the same matched, user-confirmed fibres. Loom recordings: 11-05 15:49, 11-06 15:55 / 16:04, 11-23 14:10 (the 11-23 field matches poorly).
