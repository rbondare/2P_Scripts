# State-dependent LC-axon activity across RB23 / RB24 (2026-11-19)

> Current definitions, thresholds, validation and caveats of the whole pipeline: `axon analysis/PIPELINE.md` (page with the annotated videos: `plots/pipeline_summary/index.html`).

Code: `axon analysis/state_trends/state_trends.py` (reads the per-recording pickles of `plots/rb24_recordings/cache`, 27 usable recordings = RB23 x9, RB24 x18 of `plots/recording_pages/INDEX.md`).
Files: `state_trends_overview.png/pdf` (figure), `state_trends_table.csv` (one row per recording), `state_trends_results.pkl`, `state_trends_old_new.csv`, `state_trends_stim_split.csv`, `state_trends_label_change.csv`; `before_fine_rule/` = the pages as they were with the 1 s smoothing.

**2026-11-30: the quiet cut-off changed** where the face picture is flat (see "What quiet and active mean"). Checked against video and adopted; since 2026-12-01 the figures and all numbers below use it alone.

**2026-12-01: the still / moving labels changed** (user checked 30 s of half-speed video and chose the rule). The 1 s smoothing called short movement bursts "quiet" (33 of 94 hand-labelled movements; now 0 of 94, and 7 instead of 3 of 53 still clips called moving). All numbers below use the new labels (`quiet_check/README.md`).
What it changed (`compare_label_rules.py`, `state_trends_label_change.csv`): quiet time a little lower in RB24 up to 11-05; quiet vs active dF/F, within-active coupling, coupling table, bursts and the stimulus split (unchanged by construction) essentially as before; **the quiet -> active transitions lost most of their data** (finding 4).

## Findings (descriptive; recordings of one animal / day are not independent)
1. **The quiet face state decides the coupling.** Quiet = face motion below the recording's cut-off (below). RB24 up to 11-05: quiet 6-55 % of the time (median 21 %); RB24 from 11-06: 0-3 %; RB23: 0-8 % (only its first day).
   Across the 27 recordings: Spearman quiet fraction vs peak r(axon, face) = 0.77; 5th percentile of face motion vs r = -0.83. H.264 is not the cause (7 H.264 RB24 recordings up to 11-05 have quiet time).
2. **Coupling table** (peak r of the signal-like mean): RB24 up to 11-05 face 0.54-0.85 (median 0.65), pupil 0.37-0.75 (0.58, lag +0.8..+1.6 s in 9/11, face leads by 0-0.8 s); RB24 from 11-06 face -0.15..+0.23 (median -0.11), pupil -0.09..+0.48 (0.15); RB23 face 0.23-0.65 (0.31), pupil -0.03..+0.69 (0.19), RB23 whisking index points the opposite way (-0.18 median within active).
3. **Not only a quiet/active step:** within the active state (frames >= 8 s from any quiet frame) RB24 up to 11-05 still couples (face 0.47, whisking 0.44, pupil 0.58 median; 10 recordings, 1630 has too little such time) and RB24 from 11-06 does not (face -0.04, whisking -0.03, pupil 0.14).
4. **Axon mean is ~half in quiet vs active** (ratio median 0.45, 0.26-0.60, lower in all 12 recordings with > 5 % quiet).
   **Quiet -> active transitions: now thin.** A transition needs 6 s quiet then 6 s active without a break, which the fine labels rarely give: 24 transitions, 2 recordings with >= 4 (RB23 10-21 1747, RB24 10-23 1538), against 112 and 11 before. In those two the rise is there (mean peak +0.66 dF/F, +0.44 at 10-20 s). Exploratory, tried after seeing this (`transition_periods.py`): the rise appears in every recording with >= 4 transitions whatever counts as a period, and its size depends on it:

   | what a 6 s period is | transitions | recordings (all rise) | mean peak | at 10-20 s |
   |---|---|---|---|---|
   | 1 s smoothing, all steps (until 12-01) | 112 | 11 | +0.56 | +0.36 |
   | fine labels, all steps (**pages now**) | 24 | 2 | +0.66 | +0.44 |
   | fine labels, >= 90 % of the steps | 48 | 3 | +0.68 | +0.32 |
   | fine labels, >= 80 % of the steps | 106 | 8 | +0.48 | +0.31 |
   | fine labels, >= 70 % of the steps | 194 | 13 | +0.37 | +0.24 |

   **Open:** which definition of a quiet / active period panel D should use.
5. **Axon bursts (0.15-1.0 / min in every recording, incl. the late ones) come with pupil dilation and face movement**: pupil z > 2.5 vs circular-shift null in 9/11 RB24 early, 4/6 RB24 late (size roughly halved), 3/9 RB23; face 9/11, 3/6, 7/9. So the arousal link is not gone after 11-06, only much weaker and mostly carried by the pupil.
6. **Stimulus responses split by pre-stimulus state are NOT stimulus-specific:** quiet-start trials rise more than active-start trials in 14/15 stimulus x recording comparisons with >= 5 trials of each kind (`state_trends_stim_split.csv`; 12/13 with the old cut-off), but quiet-start spontaneous control times (same pre-state, no stimulus within -10..+6 s) rise too; stimulus minus control = +0.025 dF/F mean over 11 recordings, 6/11 positive, 3/11 p < 0.05 uncorrected (1630 +0.11, 1538 +0.14, 1744 +0.06; with the old cut-off 2/11, 1538 was +0.10, p = 0.07). A result that crosses 0.05 only after a cut-off change is not evidence of a stimulus response. Responses of active-start trials are ~0.
7. Late RB24 recordings (11-06+) and RB23 cannot be used for quiet-vs-active comparisons (< 5 trials in the quiet state).

## What "quiet" and "active" mean
Face movement only. Whisker-pad motion energy of every camera frame (gray levels), smoothed over 60 ms (SD); at or above the cut-off = moving; pauses shorter than 0.3 s are joined, then bouts shorter than 0.3 s dropped (`quiet_cut.moving_frames`). A 0.2 s analysis step is quiet when most of its frames are still (agrees with the per-frame labels in 99.5 % of frames); inside a short camera pause a step takes the label of the nearest step with video. Active = all other steps with video. Pupil, ball and stimuli are not part of it. The stimulus split (finding 6) is different: its state is the mean of the 3 s before onset.

**Cut-off = the smaller of 1.65 and 1.10 x pad contrast** (gray levels; `state_trends/quiet_cut.py`). Pad contrast = edge strength of the whisker-pad box, from the picture only. A flat picture makes the same movement read smaller. Lowered in four recordings; why and how it was tested: `quiet_check/README.md`.

| recording | cut-off | quiet time old -> new | active - quiet dF/F old -> new |
|---|---|---|---|
| RB24 10-21 1630 | 1.28 | 71 -> 55 % | +0.48 -> +0.52 |
| RB24 10-23 1538 | 1.23 | 31 -> 18 % | +0.16 -> +0.27 |
| RB24 11-09 1506 | 1.58 | 3.3 -> 3.2 % | (hardly any quiet) |
| RB24 11-12 1408 | 1.26 | 0.2 -> 0 % | (no quiet) |

The other 23 recordings are unchanged. The figures show the new cut-off only; the old values are listed in `state_trends_old_new.csv` and `state_blebs_table.csv` (`cut` = old), and `SHOW_OLD = True` in `state_trends.py` draws them back as black dashed lines. The 1.10 was fitted on the same labelled video clips used to score it, and the form of the rule was chosen after seeing earlier results, so the clip scores are somewhat optimistic. The change also makes the 1538 quiet / active difference larger.
Resolution: movements and pauses shorter than about 0.3 s are ignored. The box registers any movement in it, not only whisking. The pipeline's separate whisking on / off trace (`whisk_on`) is another measure and misses many of these short bouts; it was not changed.

## Control blebs (2026-11-30, `state_trends/state_blebs.py`)
Files: `state_trends_overview_blebs.png/pdf` (the overview page with blebs in B-D and a strip defining quiet), `state_blebs_table.csv`. Five recordings have picked blebs: RB24 1630, 1538, 1423 (11-05, added when the page was remade), 1520, 1549.
- 1423: active - quiet +0.21 (blebs -0.09..+0.06), 87 % of axon ROIs above the largest bleb, 85 % left after the removal test.
- Single blebs correlate with face motion with both signs (up to |r| 0.4-0.6): the image does change with movement. Compare single blebs, not their mean, which cancels.
- Quiet -> active rise: only 1630 (3 transitions) and 1538 (10) have enough: axon mean +0.81 / +0.51, median bleb about 0; 95 / 92 % of axon ROIs rise more than every bleb.
- Active minus quiet (1630 / 1538 / 1520 / 1549): +0.52 / +0.27 / +0.17 / +0.34. In 1538 77 % of axon ROIs exceed the largest positive bleb.
- Axon mean after removing what 5 bleb components predict (held out), % left: active - quiet 92 / 36 / 74 / 93; rise (1630 / 1538) 74 / 57. **1538: most of the quiet / active difference can still be predicted from the blebs.** With every bleb as a regressor: 1630 keeps 64 / 35 %, 1538 keeps 29 / 56 % (active - quiet / rise).
- The removal test can also take out real movement-related signal (blebs follow movement). Blebs are brighter than the axon ROIs, so they are not a perfect match.
- More recordings: pick with `v4_bleb_pick`, read traces with `v4_bleb_extract_all` (MATLAB), re-run `state_blebs.py` with a Python that has h5py (miniforge3 base).

## Not tested / caveats
- Whether the loss of the quiet state is the animal or the video (what changed on 11-06?). Independent checks that agree with "animal / state": the pupil still links to bursts; face-quiet moments have a smaller pupil in 18 of the 19 recordings that have > 50 quiet frames (incl. 3 of the 4 late ones that have any; exception 1626).
- Population mean of signal-like ROIs only; per-ROI / per-axon heterogeneity not looked at.
- 2P image shift rises with bursts in almost every recording (z +2..+7): motion contamination of the dF/F is not excluded here (see earlier rejected-ROI controls).
- Burst threshold (3 robust SD) is circular for burst amplitude; only burst rate and the behaviour around them are interpreted.
