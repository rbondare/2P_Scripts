# State-dependent LC-axon activity across RB23 / RB24 (2026-11-19)

Code: `axon analysis/state_trends/state_trends.py` (reads the per-recording pickles of `plots/rb24_recordings/cache`, 27 usable recordings = RB23 x9, RB24 x18 of `plots/recording_pages/INDEX.md`).
Files: `state_trends_overview.png/pdf` (figure), `state_trends_table.csv` (one row per recording), `state_trends_results.pkl`, `state_trends_old_new.csv`, `state_trends_stim_split.csv`.

**2026-11-30: the quiet cut-off changed** where the face picture is flat (see "What quiet and active mean"). Checked against video and adopted; since 2026-12-01 the figures and all numbers below use it alone.

## Findings (descriptive; recordings of one animal / day are not independent)
1. **The quiet face state decides the coupling.** Quiet = face motion below the recording's cut-off (below). RB24 up to 11-05: quiet 6-66 % of the time (median 24 %); RB24 from 11-06: 0-3 %; RB23: 0-8 % (only its first day).
   Across the 27 recordings: Spearman quiet fraction vs peak r(axon, face) = 0.75; 5th percentile of face motion vs r = -0.83. H.264 is not the cause (7 H.264 RB24 recordings up to 11-05 have quiet time).
2. **Coupling table** (peak r of the signal-like mean): RB24 up to 11-05 face 0.54-0.85 (median 0.65), pupil 0.37-0.75 (0.58, lag +0.8..+1.6 s in 9/11, face leads by 0-0.8 s); RB24 from 11-06 face -0.15..+0.23 (median -0.11), pupil -0.09..+0.48 (0.15); RB23 face 0.23-0.65 (0.31), pupil -0.03..+0.69 (0.19), RB23 whisking index points the opposite way (-0.18 median within active).
3. **Not only a quiet/active step:** within the active state (frames >= 8 s from any quiet frame) RB24 up to 11-05 still couples (face 0.46, whisking 0.43, pupil 0.56 median) and RB24 from 11-06 does not (face -0.02, whisking -0.03, pupil 0.15).
4. **Axon mean is ~half in quiet vs active** (ratio median 0.46, 0.23-0.65, lower in all 12 recordings with > 5 % quiet); quiet -> active transitions give a rise within ~2 s that stays up (mean peak +0.56 dF/F, +0.36 at 10-20 s, 11 recordings with >= 4 transitions).
5. **Axon bursts (0.15-1.0 / min in every recording, incl. the late ones) come with pupil dilation and face movement**: pupil z > 2.5 vs circular-shift null in 9/11 RB24 early, 4/6 RB24 late (size roughly halved), 3/9 RB23; face 9/11, 3/6, 7/9. So the arousal link is not gone after 11-06, only much weaker and mostly carried by the pupil.
6. **Stimulus responses split by pre-stimulus state are NOT stimulus-specific:** quiet-start trials rise more than active-start trials in 14/15 stimulus x recording comparisons with >= 5 trials of each kind (`state_trends_stim_split.csv`; 12/13 with the old cut-off), but quiet-start spontaneous control times (same pre-state, no stimulus within -10..+6 s) rise too; stimulus minus control = +0.025 dF/F mean over 11 recordings, 6/11 positive, 3/11 p < 0.05 uncorrected (1630 +0.11, 1538 +0.14, 1744 +0.06; with the old cut-off 2/11, 1538 was +0.10, p = 0.07). A result that crosses 0.05 only after a cut-off change is not evidence of a stimulus response. Responses of active-start trials are ~0.
7. Late RB24 recordings (11-06+) and RB23 cannot be used for quiet-vs-active comparisons (< 5 trials in the quiet state).

## What "quiet" and "active" mean
Face movement only: ln(whisker-pad motion energy, gray levels per video frame), 0.2 s grid, Gaussian-smoothed (SD 1 s). Quiet = below the recording's cut-off; active = all other frames with video. Pupil, ball and stimuli are not part of it.

**Cut-off = the smaller of 1.65 and 1.10 x pad contrast** (gray levels; `state_trends/quiet_cut.py`). Pad contrast = edge strength of the whisker-pad box, from the picture only. A flat picture makes the same movement read smaller. Lowered in four recordings; why and how it was tested: `quiet_check/README.md`.

| recording | cut-off | quiet time old -> new | active - quiet dF/F old -> new |
|---|---|---|---|
| RB24 10-21 1630 | 1.28 | 83 -> 66 % | +0.51 -> +0.55 |
| RB24 10-23 1538 | 1.23 | 38 -> 21 % | +0.15 -> +0.26 |
| RB24 11-09 1506 | 1.58 | 3.4 -> 2.9 % | (hardly any quiet) |
| RB24 11-12 1408 | 1.26 | 0 -> 0 % | (no quiet) |

The other 23 recordings are unchanged. The figures show the new cut-off only; the old values are listed in `state_trends_old_new.csv` and `state_blebs_table.csv` (`cut` = old), and `SHOW_OLD = True` in `state_trends.py` draws them back as black dashed lines. The 1.10 was fitted on the same labelled video clips used to score it, and the form of the rule was chosen after seeing earlier results, so the clip scores are somewhat optimistic. The change also makes the 1538 quiet / active difference larger.
Resolution: the 1 s smoothing absorbs movements or pauses shorter than about 1 s and can shift a boundary by up to about 1 s.

## Control blebs (2026-11-30, `state_trends/state_blebs.py`)
Files: `state_trends_overview_blebs.png/pdf` (the overview page with blebs in B-D and a strip defining quiet), `state_blebs_table.csv`. Five recordings have picked blebs: RB24 1630, 1538, 1423 (11-05, added when the page was remade), 1520, 1549.
- 1423: active - quiet +0.20 (blebs -0.07..+0.05), 87 % of axon ROIs above the largest bleb, 87 % left after the removal test. It has fewer than 3 transitions, so no rise value and no blebs in panel D; the next three bullets' numbers are for the other four (order 1630 / 1538 / 1520 / 1549).
- Single blebs correlate with face motion with both signs (up to |r| 0.4-0.6): the image does change with movement. Compare single blebs, not their mean, which cancels.
- Quiet -> active rise: axon mean +0.69 / +0.49 / +0.33 / +0.70, median bleb about 0; 92-100 % of axon ROIs rise more than every bleb.
- Active minus quiet: +0.55 / +0.26 / +0.14 / +0.31. In 1538 77 % of axon ROIs exceed the largest positive bleb (46 % with the old cut-off).
- Axon mean after removing what 5 bleb components predict (held out), % left: active - quiet 92 / 32 / 81 / 88; rise 84 / 56 / 104 / 77. **1538: most of the quiet / active difference can still be predicted from the blebs** (old cut-off: 12 % left). With every bleb as a regressor: 1630 keeps 58 / 53 %, 1538 keeps 25 / 54 %.
- The removal test can also take out real movement-related signal (blebs follow movement). Blebs are brighter than the axon ROIs, so they are not a perfect match.
- More recordings: pick with `v4_bleb_pick`, read traces with `v4_bleb_extract_all` (MATLAB), re-run `state_blebs.py` with a Python that has h5py (miniforge3 base).

## Not tested / caveats
- Whether the loss of the quiet state is the animal or the video (what changed on 11-06?). Independent checks that agree with "animal / state": the pupil still links to bursts; face-quiet moments have a smaller pupil in 18 of the 19 recordings that have > 50 quiet frames (incl. 3 of the 4 late ones that have any; exception 1626).
- Population mean of signal-like ROIs only; per-ROI / per-axon heterogeneity not looked at.
- 2P image shift rises with bursts in almost every recording (z +2..+7): motion contamination of the dF/F is not excluded here (see earlier rejected-ROI controls).
- Burst threshold (3 robust SD) is circular for burst amplitude; only burst rate and the behaviour around them are interpreted.
