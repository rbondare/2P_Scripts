# LC axons in the superior colliculus: what the data support (2026-12-08)

Collected from the analysis write-ups and result files. Nothing was re-run for this summary, so the numbers carry the recording sets and
definitions of the analysis they come from (they are **not** yet one consistent set, see the last section).

## In one sentence
The axons carry a shared **behavioural-state signal**: higher when the mouse is active, lower when it settles. Expanding looms and flashes add
a rise beyond movement (pupil only partly controlled); reward, the task square and saccades add little or none.

**Revised after building the paper figures (2026-12-08): use the section "Paper figures" below. Sections A to E are the earlier collection; where they
differ, the paper figures replace them. In particular the earlier loom conclusion no longer stands.**

## Data
3 mice (RB22, RB23, RB24), 40 aggregated recordings, 18 marked `pool = yes` (RB24 16, RB22 1, RB23 1).
**Most of the evidence is one mouse (RB24).** Recordings of one mouse are not independent replicates.

## A. Findings that hold up

| # | finding | numbers | mice | figure |
|---|---|---|---|---|
| A1 | Signal rises when running starts, falls when it stops | start +9.7 % of brightness [5.1, 15.3], 9 of 10 recordings; stop -7.2 % [-10.9, -3.9], 10 of 10; neuropil 0.2 % or less; RB22 +3.0 / -3.9 % (4 of 5) | RB24, RB22 | [running_within](plots/state_by_field/within/running_within.png) |
| A2 | Signal is lower while the face is quiet | moving minus quiet: RB24 +8.7 % of brightness [6.6, 11.3] (12 of 12), RB22 +4.2, RB23 +10.6 (1 recording each). The earlier "half as high" was a ratio of dF/F values, whose zero is set by the baseline: do not use it | all 3 | [Figure 1](plots/paper/Figure1_state.png) |
| A3 | Follows face motion, whisking, pupil, ball | recordings without a behaviour caveat (15): median r 0.53 / 0.48 / 0.39, all 15 above chance; ball 0.49 (6, RB24); rejected ROIs 0.01-0.04. All 31 usable: 0.35 / 0.28 / 0.32 | all 3 | [shift_null](plots/shift_null/shift_null.png) |
| A4 | Axon ROIs agree in sign, rejected ROIs do not (face) | signal-like: 89 % significantly positive, 8 % negative; rejected: 43 % / 39 % | all 3 | same |
| A5 | Timing: face movement slightly first, pupil last | face leads by 0.2 s, pupil follows by 1.2 s (medians; includes indicator delay) | all 3 | [recording_figures](plots/recording_figures/INDEX.md) |
| A6 | One dominant shared signal; axons differ repeatably in how strongly they carry it | PC1 45-80 % of variance; fibre response split-half r 0.95, other recordings of the same field r 0.59; fibres with larger running step also follow pupil more (r 0.60, 10 of 10) | RB24, RB22 | [fibres](plots/state_by_field/fibres/fibres.png), [heterogeneity](plots/lc_in_sc/D_axon_heterogeneity.png) |
| A7 | Steadier while running | shared up-and-down 0.61x [0.44, 0.82], 5 of 5. Not replicated in RB22 | RB24 | [running_within](plots/state_by_field/within/running_within.png) |

Running and general activity mostly coincide in RB24, so running cannot be separated from arousal.

## B. Present but small, or mostly explained by behaviour

- **Flash and expanding loom.** Raw (V4, per recording): flash above chance in 4 of 6 recordings that had it (RB24 +0.12 to +0.23 dF/F, RB23 +0.04);
  expanding loom in 3 of 7 (all RB24, +0.11 to +0.28). [flash](plots/pooled_V4/stim_02_flash.png), [loom](plots/pooled_V4/stim_03_loom_expand.png)
- **After movement is accounted for** (older recording sets): flash +0.042 [0.003, 0.098] by regression, +0.030 [-0.002, 0.073] by matching;
  expanding loom +0.024 [-0.002, 0.065] / +0.047 [-0.013, 0.119]; against grey moments with the same behaviour +0.016 [-0.039, 0.073] of +0.18 raw.
  [stimulus responses](plots/lc_in_sc/B_stimulus_responses.png), [loom vs grey](plots/loom_vs_grey/loom_vs_grey_instances_regression.png)
- **No loom-shape specificity**: expanding minus receding, behaviour-matched, -0.002 [-0.038, 0.040].
- **Pupil**: size predicts the axons better than rate of change (R2 0.35 vs 0.16, 9 of 9). Depends on removing slow drift from both; without it the order reverses.
- **Saccades**: +0.23 SD against matched windows, +0.05 SD after body movement is also removed. Not enough to claim. [saccades](plots/lc_in_sc/C_saccades.png)

## C. Looked for and not seen

"Not seen", not "absent": 5-50 trials per recording and mostly one mouse.
- Receding loom (0 of 4), bar (0 of 3), `fff` flash (0 of 2), task square (0 of 4), raw responses.
- Reward, lick, hit vs miss, engagement: differences disappear once movement is matched (hit response, rewarded vs spontaneous lick bout). RB24 only.
- Spout vs no spout at the cue: no difference.
- Stimulus response larger when still: no difference (flash +1.2 % still vs +1.2 % running; only 14 still trials). Counting all trials fakes one.

## D. Unresolved (keep out of the main figures)

- **11-06 onwards**: correlation with face motion near zero. The mouse almost never rested (face quiet 0-3 %, running 89-98 %). On 11-06 itself looming
  still drove the axons. A different focal plane is not excluded (vessel contrast +58 % on 11-06).
- Behaviour explains only about a third of the shared signal (3 recordings); the rest is unaccounted for.
- Fibres that go **down** with running fail the artefact test. Do not report suppression.
- Corridor mismatch: one transient in one RB23 recording, nothing in three others.

## E. Is it calcium and not movement?

For: rises are steeper than falls in axons (slope skew +0.52), not in control spots (0.00); sign agreement (A4); neuropil flat at running starts;
control spots do not follow; flash response scales with the indicator (neuropil 3-6 % of it), so it is not screen light.

Against / open: one green channel, no z-stack, **depth movement never measured**; 60-85 % of individual rejected ROIs also pass p < 0.01 (both signs),
so one ROI's p value proves nothing; in RB24 10-23 15:38 most of the quiet / active difference can be predicted from control spots
(36 % left; 92-93 % left in 10-21 16:30 and 11-05 15:49).

## Paper figures (code in `paper/`, output in `plots/paper/`)

Recordings = `pool = yes` (18), `paper/make_all.py` computes and draws everything. Signal = all accepted ROIs, % of local brightness, averaged per fibre.
Choices: `paper/THRESHOLDS.md`. RB24 values unless stated; [95 % interval].

| fig | result |
|---|---|
| [1 state](plots/paper/Figure1_state.png) | spontaneous time only: running start +10.4 % (10 of 11 recordings), stop -6.7 % (11 of 11); pad moving minus still +8.9 % (11 of 11). RB22 +4.6 / -4.5 / +4.5. RB23 not testable. Holds under all 7 running rules |
| [2 behaviour](plots/paper/Figure2_behaviour.png) | highest r: pad 0.48, whisking 0.48, pupil 0.54, running 0.50; above chance in 12-14 of 15-17 recordings; pupil ~0.8 s later; panel d (12-11), mean axon 0-2 s after pad starts +6.3 % / stops -4.9 %, running starts +5.9 % / stops -2.7 % of brightness (RB24, all outside the random-time range) |
| [3 axons](plots/paper/Figure3_axons.png) | one common signal 45 % of variance (13 % shifted, 16 of 16); fibre differences repeat (odd vs even r 0.93); same fibres later that day r 0.79, 0.46 with optics removed |
| [4 stimuli](plots/paper/Figure4_stimuli.png) | beyond matched movement: expanding loom +3.9 % [2.0, 5.8], flash +3.1 % [1.6, 4.8], receding +0.7, bar -0.1. Expanding minus receding +3.1 [1.4, 5.3] |
| [5 events](plots/paper/Figure5_events.png) | beyond movement: reward +0.8 % (+0.3 with another baseline), square without lick +0.1, saccade +0.5 (+1.0). The movement-only control leaves +1.6, so none is claimed |
| [6 model](plots/paper/Figure6_model.png) (12-14, one encoding model per recording, held-out R2, 16 of 18 recordings long enough) | spontaneous: behaviour only 0.47, stimulus only -0.01. Visual-stimulus epochs: stimulus alone 0.11 (not above chance in the RB24 means), behaviour alone 0.58, everything 0.57; the stimulus lost when removed -0.00 (RB24 4 loom / flash recordings; only 10-23 15:38 expanding loom clears chance). Alone, pupil 0.37, whisking 0.34, face 0.31, running 0.29 (spontaneous) but unique only pupil +0.08, the others 0.00-0.01: the behaviours share their explanation. R2 is blind to a small shift: the behaviour-only residual still holds +2.5 % (expanding loom) and +3.9 % (flash) at the stimulus, the Figure 4 size. Not shown to be separate from arousal (see I13-I15 in THRESHOLDS) |

**Looms, what changed and how far it goes.** Earlier analyses (sections B, C) said mostly movement and no difference between expanding and receding.
With movement matched trial by trial, most of the rise stays and expanding exceeds receding. But a loom also dilates the pupil: matching the pupil as
far as possible leaves +2.5 % (difference +1.4 [0.2, 2.2]), and an earlier analysis that forced an equal pupil rise found little left. So: a response
beyond movement, **not shown to be separate from the arousal the pupil reports**. 4 recordings of RB24; RB22 smaller (+1.9), RB23 none (one recording each).

## Proposed figures (first plan)

| fig | question | panels | state of material |
|---|---|---|---|
| 1 | Is this an axonal calcium signal? | field and ROIs, example traces with behaviour, rise-vs-fall shape against control spots | parts exist; shape test was a scratch script, to rebuild |
| 2 | **Does it change with the animal's state?** (main) | example run start / stop, average, one dot per recording split by mouse; quiet vs active | exists, needs one pipeline and styling |
| 3 | Which behaviours does it follow, and when? | lag curves against chance, peak r per recording, lags | exists |
| 4 | Do visual and task events add anything? | example trials, averages per stimulus, raw vs movement-matched | recompute on one recording set |
| 5 | Do all axons carry it equally? | matched fibres, split-half, across days | exists |
| S | controls | control spots, rejected ROIs, bleaching, late recordings, saccades | exists |

Example recordings: RB24 10-21 16:30 and 11-05 15:49 (strong signal, long still stretches, flashes and looms, survive the control-spot test); RB22 10-23 13:14.

## Before building the figures

1. **One recording list**, with inclusion decided from behaviour and recording quality only, never from the axon result.
2. **Two signal measures, named in the methods**: brightness change with bleaching drift removed for state contrasts (the +-60 s baseline of V4 absorbs
   sustained changes); V4 dF/F for events.
3. **One definition of "active"**: running from the body video, checked against the ball (RB23 unconfirmed).
4. **Recompute from one script.** `paper_figures` (Fig 1-12) and `cross_session` were built on the old whisking export (`PIPELINE.md` section 8); do not copy their numbers.
5. **Statistics**: show each mouse separately; recording or fibre as the unit, not ROI (accepted ROIs are about 2 per independent unit).
6. **Methods facts**: mouse line, virus, indicator variant, dates (`Recordings_DB/animals.csv` is incomplete).

## For publication (not for the first figures)

More mice; an activity-independent channel (e.g. tdTomato) or z-stacks; a state change made on purpose (air puff, locked wheel); looming with 30+ randomised
trials and a luminance control. State signals in LC axons are already described in cortex (Reimer 2016; Collins 2023). A non-exhaustive search in November found
no LC-axon imaging in the colliculus; check this properly before relying on it.
