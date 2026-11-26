# Saccades and LC axons, recordings marked valid only (2026-11-26)

Code: `axon analysis/saccade_valid/` (`sv_run.py` then `sv_figs.py`; suite2p_venv; about 2 minutes).
All numbers: `saccade_valid_summary.csv`.

## What went in

Recordings with `pool` = yes in `Recordings_DB/notes.csv` (11):

| animal | recordings |
|---|---|
| RB22 | 10-23 1314 |
| RB23 | 10-27 1423 |
| RB24 | 10-21 1630, 10-23 1538, 10-27 1456, 10-29 1752, 10-30 1744, 11-04 1540, 11-05 1423, 11-05 1520, 11-05 1549 |

* **Saccade:** eye moves > 4 deg in 100 ms. Saccades near stimuli are left out (stimulus onset from 12 s before to 3 s after).
* **Axon:** mean of the signal-like ROIs, 30 s high-passed, in SD of the recording. "After" = +0.2 to +1.4 s from onset.
* **Per animal:** equal weight per recording. **Chance:** the same computation on circularly shifted saccade times.

## 1. Average at saccade onset (`S1`)

| animal | saccades | before (-1 to -0.2 s) | after | rise (after - before) |
|---|---|---|---|---|
| RB22 | 348 | +0.04 | **+0.27** | **+0.23** |
| RB23 | 34 | +0.01 | +0.13 (chance range -0.68 to +0.55) | +0.11 |
| RB24 (9 rec) | 2418 | +0.35 | **+0.46** (9 of 9 above chance) | **+0.11** |

Bold: p < 0.001. RB23 has too few saccades away from stimuli; with all 121 saccades the level after is +0.17 (p = 0.02) and there is no rise.
In RB24 activity is already raised before the saccade.

## 2. Whisking vs not whisking (`S2a`, `S2b`)

Saccades almost never happen without whisking. Only RB22 and one RB24 recording (10-23 1538) have enough of both; RB23 has 1 saccade without whisking.

| after window | RB22 whisking | RB22 not whisking | RB24 1538 whisking | RB24 1538 not whisking |
|---|---|---|---|---|
| saccades | 197 | 49 | 521 | 77 |
| saccade minus all moments in the same whisking state | +0.04 | +0.73 | +0.12 | +0.70 |
| fully matched, minus centre of chance | -0.01 | +0.36 (p = 0.02) | +0.13 (p = 0.08) | -0.04 |

"Quiet" saccades look special at first (+0.7), but whisking starts right after them (clearly in RB22). Once what the animal does next is matched, the excess halves in RB22
(+0.36; +0.25 with the leftover behaviour difference also removed) and disappears in RB24. So the two mice do not agree.

Most- vs least-whisking third (RB24, 9 recordings, fully matched, above chance): +0.24 vs +0.16, no difference (p = 0.38). RB22: neither third differs from chance.
The RB23 whisker index is not reliable.

## 3. Pupil dilating vs pupil steady (`S3`)

Dilating = diameter change from just before to 1-2 s after above +0.5 SD of that change; steady = within +-0.5 SD.

| after window | RB22 dilating | RB22 steady | RB24 dilating | RB24 steady |
|---|---|---|---|---|
| saccades | 175 | 104 | 686 | 1097 |
| saccade minus all moments in the same pupil state | +0.18 | +0.18 | +0.37 | +0.37 |
| fully matched, minus centre of chance | +0.13 | +0.01 | +0.24 (p = 0.004) | +0.14 (p = 0.008) |

Axon activity rises when the pupil dilates, with or without a saccade. What the saccade adds is the same for both groups (matched difference in RB24: p = 0.27).
RB23 has 9 and 15 saccades: no conclusion.

## 4. Behaviour fully matched (`S4`)

Each saccade is paired with a moment of the same recording without a saccade that has the same face motion, whisking, pupil, body-video motion (four regions), brain motion and, where usable, ball speed, in three windows from -1.4 to +1.6 s.
95 % of saccades found a partner. The average behaviour difference fell from 0.51 to 0.09 SD.

The chance level of this comparison is **not zero** (matching on skewed behaviour leaves a small positive offset), so read the difference against the centre of chance.

| after window | RB22 | RB23 | RB24 |
|---|---|---|---|
| saccades matched | 313 | 22 | 2243 |
| saccade minus matched moment | +0.15 | +0.23 | +0.29 |
| centre of chance | +0.04 | -0.01 | +0.09 |
| **above chance** | **+0.10 (p = 0.30)** | **+0.24 (p = 0.25)** | **+0.20 (p = 0.002), 9 of 9** |
| what behaviour alone predicts for these pairs | +0.08 | +0.04 | +0.03 |

* **RB24:** a small excess remains; the rise across onset is also above chance (+0.12 vs +0.02, p = 0.004, 7 of 9).
* **RB22:** nothing beyond behaviour.
* **RB23:** too few saccades to tell.
* **Check (movement starts without a saccade):** in RB24 the same matching shrinks a rise of +0.62 to +0.06. RB22 and RB23 have only 15-17 such events: uninformative.

## Reading

LC axon activity is higher after saccades. Much of it goes with the behaviour around them. With behaviour fully matched, a small excess (about 0.2 SD) remains in RB24 and not in RB22.
**One mouse: not enough to claim that LC axons respond to saccades as such.** Neither whisking nor pupil dilation consistently changes what a saccade adds.

## Limits

* RB22 and RB23 are one recording each.
* Movement the cameras do not see cannot be matched.
* The saccade detector was checked by eye on one recording only (RB24 11-05 1423).
* Whisking on/off is conservative in the H.264 recordings (RB24 from 10-30).
* 0.2 s bins and the calcium indicator cannot tell just before from just after onset.
* Chance ranges in the figures are point by point; the p values refer to the window averages and are not corrected for the number of comparisons.
