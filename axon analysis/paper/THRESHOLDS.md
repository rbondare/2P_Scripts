# Thresholds and analysis choices of the paper figures (for your corrections)

Updated 2026-12-08 after your first corrections. **Figures 1 to 5 are built. A to H describe what the code does now.** E to H are my choices unless marked as yours: please check them.
Section I (Figure 6, encoding model) was added 2026-12-14: code written and checked, not yet run on the pool = yes list.
To change something, give the number and the new value ("B4: 5 s instead of 4 s").

## A. Recordings and signal (all figures)

| # | choice | value |
|---|---|---|
| A1 | recordings | `pool = yes` in `notes.csv` (18: RB24 16, RB22 1, RB23 1) |
| A2 | ROIs | every ROI you accepted in suite2p (not only the "signal-like" ones). RB24: ROIs within 10 um of the bright blob dropped |
| A3 | fibre | ROIs whose outlines, grown by 0.75 um, overlap count as one fibre. Average within a fibre first, then over fibres |
| A4 | signal | F - 0.5 x neuropil, in % of local brightness (running median of F minus the detector dark level, +-150 s) |
| A5 | signal for traces and still / moving | also: running median over +-150 s removed, smoothed 0.5 s |
| A6 | 5-min stretches dropped | image similarity to the first 5 min below 0.85 (drifted), or brightness down more than 25 % from one 5 min to the next (that one and all after) |
| A7 | **spontaneous time** (Figure 1; your rule) | no flash, loom, bar, full-field flash, corridor or square, nor in the 10 s after. Task and passive-square recordings keep the waits between squares |

## B. Running

| # | choice | value |
|---|---|---|
| B1 | measure | frame-to-frame change in a fixed strip at the forepaws (body video, x 100-340, y 205-264 of 480 x 264), smoothed 0.5 s |
| B2 | **running threshold** | above **2.89** grey levels (RB24), **1.84** (RB22). RB24 value fitted to the ball of 11-04 / 11-05 (ball > 50 mm/s = running, < 10 = not); RB22 to its own ball (> 30 mm/s). Axon data not used |
| B3 | clean-up | gaps under 1 s filled, then bouts under 1 s removed |
| B4 | **running start** | at most **10 %** running in the **4 s before**, at least **80 %** running in the **4 s after** (was 8 s) |
| B5 | **running stop** | the reverse |
| B6 | switches left out | first 60 s or last 10 s; within 8 s of the previous one; any stimulus time inside the 4 s before or after (A7) |
| B7 | step size | mean 1 to 4 s after the switch minus mean 4 to 1 s before it, minus the same at random stimulus-free times (removes bleaching drift) |
| B8 | recording needs | at least 4 starts (or 4 stops) |
| B9 | recording left out of running | video and ball agree in under 80 % of frames (11-23 14:10); RB23, whose video running could not be confirmed |

**Where 4 s comes from.** Not from the literature: it is a compromise I fixed before seeing any axon result. 8 s (my earlier choice, also not from literature)
leaves too few switches once stimuli are removed. 2 s is closer to published rules but too short for the signal to settle after a stop.
`Figure1_supplement_running_rules` shows the result under all of them.

**What published work does** (as far as I could read it):
- Collins et al. 2023, noradrenergic and cholinergic axons: walking = above 2.5 cm/s for at least 2 s, with 1 s of stillness around it; 1 s after vs 1 s before onset.
  This came from a machine summary of the methods, not the verbatim text: check it before citing.
- Vinck et al. 2015: onsets found by change-point detection, no fixed durations; baseline 6 to 3 s before onset.

## C. Whisker pad still vs moving (Figure 1 d, e)

| # | choice | value |
|---|---|---|
| C1 | measure | frame-to-frame change in the whisker-pad box, smoothed 60 ms. It also registers grooming or chewing there |
| C2 | moving | at or above the lower of **1.65** grey levels and 1.10 x picture contrast (lowered: 10-21 16:30 to 1.28, 10-23 15:38 to 1.23, 11-09 to 1.58) |
| C3 | clean-up | pauses under 0.3 s joined, bouts under 0.3 s dropped |
| C4 | time steps | 0.2 s; still = fewer than half of the frames moving |
| C5 | needed | spontaneous time only (A7); a recording needs 60 s still and 60 s moving |
| C6 | note | "moving" includes running: this panel does not separate the two |

## D. Statistics and example (Figure 1)

| # | choice | value |
|---|---|---|
| D1 | mouse mean | mean over recordings; 95 % interval by resampling recordings and events 2000 times |
| D2 | p value | Wilcoxon signed-rank across recordings, RB24 only. These are recordings of one mouse, not independent animals |
| D3 | chance for still vs moving | state labels shifted in time by 60 s or more, 1000 times |
| D4 | example | 10-21 16:30; 5 stimulus-free minutes with most running switches; 3 fibres with best signal-to-noise, at least 20 um apart |

## E. Figure 2: whisking, pupil, timing

| # | choice | value |
|---|---|---|
| E1 | signals | axon signal A5; behaviour gets the same drift removal and smoothing |
| E2 | behaviours | whisker-pad motion (log); whisking index (log; not RB23); pupil diameter (blink frames out, gaps up to 1 s filled); running yes / no (not RB23, not 11-23) |
| E3 | measure | correlation at lags -5 to +5 s in 0.2 s steps: highest value and its lag |
| E4 | chance | 1000 time shifts of 120 s or more (a quarter of the recording if shorter), same search over lags |
| E5 | time used | spontaneous only (A7); a recording needs 120 s |
| E6 | "above chance" | p < 0.01 per recording; lags are reported for these only |
| E7 | examples (a) | drawn as Figure 1 a: 5 stimulus-free minutes; RB24 10-23 14:53 and RB22 10-23 13:14 (the recordings with 5 minutes in a row that have running; RB23 has no running measure; 10-21 16:30 is Figure 1's). Stretch = the one with most running switches, share running near 0.4 (as D4); the pad trace must be complete and 90 % of the pupil present |
| E8 | axons shown | mean of all axons + the 3 fibres of best signal-to-noise (99th percentile - median over the noise of one step), at least 20 um apart; % of brightness, each fibre at its own amplitude; signal is the binned fibre signal of A5 without further smoothing |
| E9 | behaviour rows | whisker-pad motion on a log scale (the linear trace is ruled by a few spikes in these two recordings); pupil diameter in % of its 99.5th percentile, gaps up to 1 s filled; grey bands = running (C) |
| E10 | **panel d: signal** (added 12-11, your choice of the event-triggered average) | the mean axon signal of panel a (mean over fibres, A5), averaged over events; change from the mean of -2 to -0.5 s before the event; the recording's number = mean of 0 to 2 s after the event |
| E11 | pad events | the pad counts as moving in a 0.2 s step when at least half of the camera frames show it moving (C2); start = moving in at least 80 % of the 2 s after and in at most 20 % of the 2 s before; stop = the reverse |
| E12 | running events | the starts and stops of B4 / B5 (4 s rule), unchanged |
| E13 | events kept | at least 6 s apart; not in the first 60 s; no stimulus in the whole -2 to +4 s (A7); signal complete. **A recording needs 8 events** (my choice, for both pad and running; Figure 1 uses 4 for running, B8). 12 / 13 RB24 recordings for pad starts / stops, 6 for running |
| E14 | chance | the same number of events at random stimulus-free times (at least 6 s apart), 1000 draws, averaged over the RB24 recordings; grey band = 95 % range. All four RB24 means lie outside it (p = 0.001, the smallest possible) |
| E15 | check without running | pad events at times when the mouse runs in at most 10 % of the window (recordings with running measured and 8 events: 6 for starts, 5 for stops): +5.0 % and -4.6 %, against +6.3 % and -4.9 % with all pad events. Numbers only, not drawn |
| E16 | tried and dropped | correlation between pairs of ROIs of one axon / of different axons across events (as in the reference you showed): flat at all four events (it measures whether axons differ in the same way from event to event, not whether they follow the behaviour). Mock-up only, nothing kept in the code |

## F. Figure 3: differences across axons

| # | choice | value |
|---|---|---|
| F1 | a fibre's running response | (step at starts - step at stops) / 2, switches and windows as in B (spontaneous only) |
| F2 | repeatability | odd vs even switches; same fibres matched by position in 4 pairs of recordings (11-05 x 3, 10-23 x 1) |
| F3 | needed | 4 starts, 4 stops, 8 fibres; matched pairs need 6 shared fibres |
| F4 | "one shared signal" | largest eigenvalue of the fibres' correlation matrix / number of fibres, against each fibre shifted in time on its own |
| F5 | optics control | share of ROI light above its surroundings and ROI brightness regressed out, comparisons repeated |
| F6 | pupil at rest | fibre against pupil 1 s later, only time 3 s or more from any running; 120 s needed |
| F7 | fibres going down | not reported as suppressed: they could not be told apart from movement |

## G. Figure 4: flashes and looms (analysis you agreed to)

| # | choice | value |
|---|---|---|
| G1 | stimuli | flash, expanding loom, receding loom, bar. 11-06 15:55 block 1 and interrupted blocks left out. At least 3 trials |
| G2 | response minus baseline | flash 0..2 minus -1..0 s; looms 0..4 minus -2..0 s; bar 0.5..4 minus -1..0 s |
| G3 | grey moments (your rule) | spontaneous block at the start; without one, the 2 min of grey before each expanding-loom block |
| G4 | "beyond movement" | trial minus up to 5 grey moments of the same recording with the closest pad and forepaw time course (-2..+4 s), no further than 1 SD |
| G5 | pupil | second version for looms also matches the pupil's change. It matches only partly: pupil rise 0.40 SD at looms vs 0.18 SD at the moments |
| G6 | method check | starts of pad movement without a stimulus, treated like trials: leaves +1.6 % [-0.3, +3.5] (RB24). Read small left-overs against this |

## H. Figure 5: reward, licking, saccades

| # | choice | value |
|---|---|---|
| H1 | lick bout | at least 3 licks, no more than 0.5 s apart |
| H2 | hit / miss | a lick inside that session's lick window / none and no reward. Window: 0.1-2 s on 10-28 to 10-30, 1.1-2 s on 11-04, 0.1-3 s from 11-05. Compared raw only |
| H3 | rewarded bout | first bout after a rewarded square; compared 0..3 s minus -3..-0.5 s (second baseline -1..0 s) |
| H4 | spontaneous bout | bout in the wait, none from 10 s after to 3 s before a square; matched on pad, forepaw and lick rate |
| H5 | **reward timing** (your statement) | RewardDelay 1.5 (11-05 onwards): pump 1.5 s after the first lick. No delay (11-04): the first lick is rewarded. **To confirm:** on 10-28, 10-29, 10-30 (level 1-2, no delay) the task script sends the pump at square onset, lick or not |
| H6 | square alone | squares with no lick in the next 5 s and no reward (all squares of the passive recording) |
| H7 | saccade | eye moves more than 4 degrees (or 8 x its noise) within 100 ms; 0.5 s apart; blinks out; no stimulus from 12 s before to 3 s after. Checked on one recording (47 of 48 detections right, 36 of 48 saccades found) |
| H8 | saccade comparison | 0.2..1.4 s minus -1..-0.2 s (second baseline -2..-1 s), against moments with no saccade within 2 s |

## I. Figure 6: what explains the signal, stimulus or behaviour (encoding model; code written 12-14, **all choices are mine, nothing run on the pool=yes list yet**)

| # | choice | value |
|---|---|---|
| I1 | signal | population = mean of the fibres, and every fibre alone; signal as A5 (drift removed +-150 s, 0.5 s smoothing). Controls: the surroundings and the hand-picked control spots, same model |
| I2 | time used | the recording's good time (A6) **without the first 60 s** (start-up transient; same rule as E13). Without it the flash R2 of 10-23 15:38 falls from 0.50 to 0.24, because its flash block starts at time zero; other recordings change by < 0.03. A recording needs 8 min |
| I3 | predictor groups | stimulus, pupil, whisking (not RB23), face motion, running (not RB23, not 11-23), saccades, licks / reward (lick-task recordings only). A group missing in a recording is left out of that recording's model |
| I4 | stimulus kernel | one onset kernel per type (flash, full-field flash, expanding / receding loom, bar, square) with at least 3 trials (G1) in **every** training set: boxcar bins -1..0, 0.5 s to 4 s, 1 s to 10 s (full-field flash: 2 s bins to 32 s) |
| I5 | analog predictors | pupil size and its rate of change, whisking index (log), whisker-pad motion (log), running yes / no, lick rate: filtered like the signal (E1); boxcar means at lags -1 to +4 s in 0.5 s steps. Saccades: event kernel -1..+4 s; pump: -1..+6 s |
| I6 | regression | ridge, columns standardised on the training rows, one penalty per series from 13 values (1e-5 to 10 x number of rows), chosen by an inner cross-validation; **no extra penalty per group** (a stronger penalty on the stimulus group, or a coarser kernel, moved the mean unique stimulus R2 of 7 stimulus recordings only from -0.011 to -0.003) |
| I7 | folds | 60 s stretches dealt round-robin to 5 folds (so every fold has trials of every stimulus), 10 s purged from the training set on both sides of each held-out stretch; inner folds the same way with 4. A recording needs at least 6 usable minutes of stretches |
| I8 | **score** | held-out R2 = 1 - SSE / SST in an epoch; **SST is taken around the resting baseline** (mean of the training rows in the spontaneous epoch; the training mean if fewer than 150 rows). A response above rest counts; a stimulus-only model that merely knows the resting level scores about 0 in spontaneous time (with the grand mean as reference it scored 0.11 in a synthetic test) |
| I9 | epochs | spontaneous = A7; flash, expanding loom, receding loom, bar, square = 0..8 s after each onset (full-field flash 0..32 s, not drawn); an epoch needs 60 s of usable time |
| I10 | quantities | alone (one group); added to stimulus (stimulus + X minus stimulus alone); lost when removed (full minus full without X); stimulus only; behaviour only (full without the stimulus); everything. All are differences of held-out R2 of separately fitted models, so a gain or a loss can be negative |
| I11 | chance | the signal shifted 120 s or more against the design, 100 times, same folds and penalty search; for differences the same shift is used in both models. Chance of an RB24 mean = 95th percentile of the shift-wise mean over its recordings. Per-recording interval: bootstrap over the 60 s stretches |
| I12 | checked | brute-force ridge on the same folds agrees with the engine to 1e-7 (every subset and epoch tried); synthetic signals (`fig6_model.py check`): noise -> 0, known stimulus response -> stimulus R2 at the oracle, known pupil response -> pupil R2 at the oracle and full minus whisking = full |
| I14 | power (`fig6_model.py power`) | a gamma-shaped response (peak 1.5 / 3 / 6 % at 1 s, gone by 4 s; mean over 0-4 s about 0.6 x the peak) put into the real signal of 6 stimulus recordings: unique stimulus R2 clears chance at +3 % peak in 10-23 15:38 (looms), 11-23 14:10 (expanding loom), RB22 and RB23 looms; 10-21 16:30 only borderline (+0.05 vs 0.04); 11-05 15:49 not even at +6 % (its chance level is 0.2). So "stimulus lost when removed = 0" can be read as "no response of 3 % peak" in some recordings and not in others |
| I15 | R2 against Figure 4 | R2 is a variance; Figure 4 measures a mean shift. In the held-out residual of the behaviour-only model the stimulus-locked change (Figure 4 windows) is +2.5 % at expanding looms and +3.9 % at flashes (RB24 mean, `Figure6_left_over.csv`), i.e. the same size as Figure 4, while the stimulus R2 stays near 0. Taking the pupil out of the model does not raise the stimulus part (expanding loom +0.016 with, -0.027 without), so the pupil is not what absorbs it |
| I13 | known limit | the stimulus kernels are long (up to 10 s) and trials come every 10-30 s, so the kernel columns together also mark "a stimulus block is on" and can pick up slow level differences between blocks (RB23 spontaneous: stimulus-only fibre R2 about 0.1). The +-150 s drift removal limits this; it is not separated |
