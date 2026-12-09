# No spout vs spout: are the LC axons different, and is it just behaviour?

Built 2026-12-09. Code: `axon analysis/spout_vs_passive/` (run in this order with `miniforge3/python.exe -B`: `build_bundles.py`, `measures.py`, `selftest.py`, `compare.py`, `extras.py`, `figures_bars.py`; `figures.py` holds the helpers and the first strip / forest layouts, now in `old_layouts/`).
Numbers: `recording_table.csv` (here), `../../spout_vs_passive/results/contrasts.csv` (every ratio, four settings), `extras.csv` (coupling, R2, square response), `compare_log.txt`.
Z: is only read. Nothing was committed.

## Figures
`Figure1_bars_per_recording.png`: one bar per recording, five rows (A activity, B activity while running, C running, D pupil, E how well behaviour predicts the axons).
`Figure2_ratio_bars.png`: ratio no spout / spout per day, as recorded and after matching behaviour. The first layouts (strips, forest plot, lines per state) were called confusing and are in `old_layouts/`.

## Question
From 2026-10-30 the mice were water restricted and had a passive context (square, **no spout**) and an engaged one (lick task, **spout**). Is the axon activity different between them,
and does the difference (if any) follow from running / face movement / whisking / pupil alone?

## What was compared (all RB24; RB22 has no recording after 10-29, RB23 has no passive one)
| | recordings |
|---|---|
| spout, lick task (8) | 10-30 17:44, 11-04 15:40, 11-05 14:23, 11-05 15:20, 11-06 13:17, 11-09 15:06, 11-11 14:52, 11-11 16:26 |
| no spout, passive square (3) | 11-04 16:51 (5 planes, no data.bin), 11-06 15:29, 11-12 14:08 (first 56 % only, behaviour lost) |
| no spout, visual stimuli (3 used) | 11-05 15:49, 11-06 16:04, 11-23 14:10 (11-04 16:40 and 11-06 15:55 have under 10 stimulus-free windows) |

The `pool` column of notes.csv was **not** used: most passive recordings are `pool = no` (11-06 15:29 "very little behavioural range"). Left out for lack of data: 11-12 15:01 and 11-23 14:59 (spout, no export / aggregation yet).
**Order is always the same on a day: task first, no spout later** (except 11-12, where the task recording is not processed). Satiety, time on the rig and time of day cannot be separated from "no spout".

## Measure
Shared fluctuation between different fibres, % of brightness, per stimulus-free 10 s window (photon noise cancels; same recipe as `state_by_field/sbf.py`). Per group: square root of the mean covariance, each **recording** weighted equally.
Two fibre sets, because recordings differ in how many weak ROIs they hold and the mean over all pairs gets diluted (11-06 13:17: 0.53 % with all 28 fibres, 1.45 % with the best 8; the earlier same-field analysis got 2.7 % with 10 matched fibres):
**best 8** (primary: chosen on the other half of the recording, so the choice cannot inflate the number) and **every fibre** (paper convention). Both are shown everywhere.
Self-tests with known answers (`selftest.py`, `measures.py`, `extras.py`) pass: a known shared signal is recovered through noise, a different behaviour mix gives a raw ratio away from 1 but a matched ratio of 1, a true half gives 0.5 in all three versions, no overlap gives "not testable".

## Result 1: overall activity (Figure 1 A, Figure 2)
- **The day sets the level, not the spout.** Best-8 shared fluctuation: 3.1-4.9 % on 10-30 to 11-05 (all contexts), 0.9-2.4 % from 11-06 (task 1.4-2.4, passive 0.9, visual 1.2), 4.2 % on 11-23 (visual). Events per minute from the independent QC pipeline show the same day pattern (about 3-11 early, 2-6 later).
- **Same-day ratios, no spout / spout** (best 8, 95 % interval from resampling windows and fibres; 1 = no difference):

| day | spout | no spout | raw | same behavioural state | regression on run, face, whisk, pupil |
|---|---|---|---|---|---|
| 11-04 | 15:40 | 16:51 (passive) | 1.49 [0.62, 3.00] | not testable (passive only rested, task ran) | not testable |
| 11-05 | 14:23, 15:20 | 15:49 (visual) | 1.07 [0.61, 1.60] | 1.18 [0.64, 2.22] | 1.30 [0.63, 2.76] (54 % overlap) |
| 11-06 | 13:17 | 15:29 (passive), 16:04 (visual) | 0.73 [0.20, 2.71] | 0.74 [0.19, 2.64] | not testable (3 % overlap) |
| early days (<= 11-05), all | 4 tasks | 2 | 1.30 [0.79, 1.94] | 1.46 [0.79, 3.26] | not testable (29 %) |
| late days (>= 11-06), all | 4 tasks | 3 with behaviour | 1.33 [0.86, 2.05] | 1.20 [0.75, 1.87] | 1.47 [0.25, 2.61] (64 %) |
| passive square only, late | 4 tasks | 11-06 15:29 | 0.46 [0.13, 1.25] | 0.57 [0.15, 1.56] | 0.42 [0.12, 1.35] |

- **No contrast shows a difference.** That is not "no difference": the best-powered day (11-05) cannot exclude about 0.6x to 1.6x; 11-06 cannot exclude 0.2x to 2.7x.
- The one raw interval that excludes 1 (passive square only, late days: 0.47 [0.13, 0.97]) contains 11-12 14:08, which has no behaviour data; without it the interval includes 1 (above).
- **Fibre-set sensitivity:** with every fibre the late-days ratio is 1.55 [0.99, 2.61] raw and 1.63 [1.04, 2.70] matched (no spout higher), and the 11-06 passive recording looks very low (0.29 %) because 36 fibres dilute the mean.
  Those two lean in opposite directions, so neither is a result; the primary (best 8) set shows neither.
- Same picture with all usable time instead of waits only (squares, rewards, licks included; task + passive square only): same-day 11-06 raw 0.73 [0.22, 2.51]; late days 0.51 [0.22, 0.85] (carried by 11-12 again). See `contrasts.csv`, settings `top8_alltime`, `all_alltime`.

## Result 2: was the mouse doing different things? (Figure 1 B, C, D)
- **Early days:** the two no-spout recordings rest more (running 0 % at 11-04 16:51, 30 % at 11-05 15:49; tasks 52-71 %). The shared fluctuation is higher in rest / mixed states than while running in every recording, so calmer recordings look more active by this measure. In the same state they overlap the task recordings (Figure 1 B for running; `old_layouts/Figure4_by_state.png` for all four states).
- **From 11-06 every recording runs 76-100 % of the time and the face almost never rests, spout or not.** The no-spout mouse is not behaviourally quiet; "disengaged" is not visible in running or face movement. Only the running state can be compared (Figure 1 B: passive 0.9 % next to the same-day task 1.3 %, intervals overlap).
- Pupil differs between recordings (11-06 15:29 largest, 53.6 px; tasks 36-44 px). Pupil is in camera pixels and recordings were not calibrated against each other, so a real difference cannot be told from a camera / lighting one. It is why the regression on 11-06 has only 3 % overlap.

## Result 3: anything else different? (Figure 1 E; square response in `extras.csv`, `old_layouts/Figure2_coupling.png`)
- Cross-validated R2 of behaviour on the population trace is set by the day: 0.25-0.69 on 10-30 to 11-05, about 0 on 11-06 (task 0.02, passive 0.01, visual -0.01), 0.26 / 0.02 / 0.12 on 11-09 / 11-11. Early no-spout recordings are at the top of the task range (0.62, 0.69 vs tasks 0.25-0.53); with waits only the gap shrinks (0.49, 0.55 vs 0.23-0.53). Correlations with pupil and running show the same pattern.
- Square onset, squares without a lick, % of brightness (0-3 s after minus before): 0.38, 0.97, 0.65, 0.75 (late tasks), 0.12 (11-06 passive), -0.19 (11-12 passive), -0.70 (11-04 passive), all with intervals including 0. The early task squares without a lick (n = 9, 14) dip by -3.5 / -4.3 but that is a selected set (task squares are nearly always followed by a lick). No difference shown; no behaviour matching was done here (see `paper` Figure 5 for the matched version).
- Not measured: tonic level (dF/F zero is set by the baseline), which fibres are active (different fields, so axons are not matched), anything that needs the same fibres in both contexts.

## Best way to check, and what limits it
1. **Same-day pairs** (day moves the level 2-3x, as much as the context effect would). 2. A measure that does not depend on how many weak ROIs a recording has (best-8 cross-fitted, plus every fibre as a check).
3. Look at behaviour first (Figure 1 C-F), adjust only where the two contexts overlap in behaviour and say how much overlaps. 4. Treat the recording as the unit: intervals here are about what happened inside the recordings we have, not between recordings.
**Not enough data for a firm answer.** One mouse, three no-spout square recordings (one 5-plane, one partial, one on the 11-06 day when behaviour barely varies), two same-day pairs that can be behaviour-matched.
**What would help most:** more same-day pairs. 11-12 15:01 (spout; passive 14:08 is already there, but its camera frames were lost) and 11-23 14:59 (spout; 11-23 14:10 visual) are recorded but not yet processed to behaviour + aggregation.
A passive recording that rests (like 11-04 16:51) next to a task recording of the same day with enough still time would test the early regime properly; 11-04 15:40 has only 21 stimulus-free windows after the drift rule.

## Limits worth knowing
- Intervals do not include recording-to-recording variation; the leave-one-recording-out range is in `contrasts.csv` (grey bars in `old_layouts/Figure3_ratios.png`).
- Best-8 selection uncertainty is not in the interval (fibres are resampled inside the chosen set).
- 11-04 16:51: no data.bin, so the image-similarity drift check could not run; the 5-min windows were judged on brightness only (3 windows, none dropped). 5-plane plane-sum signal.
- 10-30 17:44 has only 4 fibres (11 ROIs): "best 8" = all of them, interval very wide.
- Colour set: reference palette slots (blue / orange / aqua) with marker shape as a second code; the palette validator needs node, which is not installed here, so it was not run.
- The reading rule and the adjustment definitions are written at the top of `compare.py` before any ratio was computed. The fibre-set and subset changes (best 8, raw on recordings with behaviour) were added after the first pass showed a composition difference against the earlier same-field numbers; both versions are reported.
