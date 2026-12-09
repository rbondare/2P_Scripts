# Thresholds and analysis choices of the paper figures (for your corrections)

Updated 2026-12-08 after your first corrections. **Figures 1 to 5 are built. A to H describe what the code does now.** E to H are my choices unless marked as yours: please check them.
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
