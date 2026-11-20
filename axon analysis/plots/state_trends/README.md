# State-dependent LC-axon activity across RB23 / RB24 (2026-11-19)

Code: `axon analysis/state_trends/state_trends.py` (reads the per-recording pickles of `plots/rb24_recordings/cache`, 27 usable recordings = RB23 x9, RB24 x18 of `plots/recording_pages/INDEX.md`).
Files: `state_trends_overview.png/pdf` (figure), `state_trends_table.csv` (one row per recording), `state_trends_results.pkl`.

## Findings (descriptive; recordings of one animal / day are not independent)
1. **The quiet face state decides the coupling.** Quiet = log face motion < 0.5 (active mode 1.0-1.5 everywhere). RB24 up to 11-05: quiet 7-83 % of the time (median 27 %); RB24 from 11-06: 0-3 %; RB23: 0-8 % (only its first day).
   Across the 27 recordings: Spearman quiet fraction vs peak r(axon, face) = 0.74; 5th percentile of face motion vs r = -0.83. H.264 is not the cause (7 H.264 RB24 recordings up to 11-05 have quiet time).
2. **Coupling table** (peak r of the signal-like mean): RB24 up to 11-05 face 0.54-0.85 (median 0.65), pupil 0.37-0.75 (0.58, lag +0.8..+1.6 s in 9/11, face leads by 0-0.8 s); RB24 from 11-06 face -0.15..+0.23 (median -0.11), pupil -0.09..+0.48 (0.15); RB23 face 0.23-0.65 (0.31), pupil -0.03..+0.69 (0.19), RB23 whisking index points the opposite way (-0.18 median within active).
3. **Not only a quiet/active step:** within the active state (frames >= 8 s from any quiet frame) RB24 up to 11-05 still couples (face 0.48, whisking 0.41, pupil 0.59 median) and RB24 from 11-06 does not (face -0.03, whisking -0.03, pupil 0.15).
4. **Axon mean is ~half in quiet vs active** (ratio median 0.50, 0.23-0.65, lower in all 12 recordings with > 5 % quiet); quiet -> active transitions give a rise within ~2 s that stays up (mean peak +0.54 dF/F, +0.35 at 10-20 s, 11 recordings with >= 4 transitions).
5. **Axon bursts (0.15-1.0 / min in every recording, incl. the late ones) come with pupil dilation and face movement**: pupil z > 2.5 vs circular-shift null in 9/11 RB24 early, 4/6 RB24 late (size roughly halved), 3/9 RB23; face 9/11, 3/6, 7/9. So the arousal link is not gone after 11-06, only much weaker and mostly carried by the pupil.
6. **Stimulus responses split by pre-stimulus state are NOT stimulus-specific:** quiet-start trials rise more than active-start trials in 12/13 stimulus x recording comparisons, but quiet-start spontaneous control times (same pre-state, no stimulus within -10..+6 s) rise too; stimulus minus control = +0.02 dF/F mean over 11 recordings, 6/11 positive, 2/11 p < 0.05 (1630 +0.10, 1744 +0.06). Responses of active-start trials are ~0.
7. Late RB24 recordings (11-06+) and RB23 cannot be used for quiet-vs-active comparisons (< 5 trials in the quiet state).

## Not tested / caveats
- Whether the loss of the quiet state is the animal or the video (what changed on 11-06?). Independent checks that agree with "animal / state": the pupil still links to bursts; face-quiet moments have a smaller pupil in 18 of the 19 recordings that have > 50 quiet frames (incl. 3 of the 4 late ones that have any; exception 1626).
- Population mean of signal-like ROIs only; per-ROI / per-axon heterogeneity not looked at.
- 2P image shift rises with bursts in almost every recording (z +2..+7): motion contamination of the dF/F is not excluded here (see earlier rejected-ROI controls).
- Burst threshold (3 robust SD) is circular for burst amplitude; only burst rate and the behaviour around them are interpreted.
