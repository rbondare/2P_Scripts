# Is "face quiet" measured correctly? (2026-11-30)

## Decision (user agreed 2026-11-30; replaces the candidate rules further down)
**Quiet = face motion below the smaller of 1.65 and 1.10 x pad contrast** (`state_trends/quiet_cut.py`), used by the state-trend and bleb pages.
Labelled clips: moving called quiet 12 -> 1 of 136; still called active 17 of 85, unchanged. Balanced accuracy 0.85 -> 0.89 (optimistic: 1.10 fitted on these clips).
Lowered in RB24 1630 (1.28), 1538 (1.23), 11-09 1506 (1.58), 11-12 1408 (1.26); quiet time changes much only in 1630 and 1538.

Also rejected: **optical flow** (how far pad pixels move; Farneback, mean length). 19 clips wrong (held out), best cut differs between the two label families (0.80 / 0.29 px), and it is more sensitive to a poor picture: 1549's moving clips dimmed and blurred fell to 39 % of their value (frame difference: 68 %). **z-score within a recording**: removes real behaviour differences (recordings with ~0 % quiet get 19-47 %).

## Does the trace agree with the video? (`trace_videos.py`, folder `videos/`)
Three 20 s examples at real time (1549 unchanged cut-off; 1538 and 1630 where old and new rule disagree most): `<session>.mp4`, `<session>_stills.png`, and `RB24_261021_1630_frame_by_frame.png`.
- Trace and picture agree: high where the whiskers / face move, low where they are still.
- 1630, a stretch the old cut-off called quiet: raw frames 60 ms apart show the whiskers sweeping back and forth. The background box does not rise with the pad (0.31 vs 0.39 gray levels), so it is not light flicker.
- Limits: the 1 s smoothing absorbs bursts or pauses shorter than about 1 s; anything moving in the box counts (paw, mouth), not only whiskers. These are three picked examples; the unbiased check is the labelled clips.

Code: `axon analysis/state_trends/quiet_check/` (`video_survey.py`, then `label_check.py`, then `check_figures.py`; dlc-tf python).
Files here: `all_distributions.png`, `stillest_10s.png`, `survey.csv`, `quiet_time.csv`, `label_check.txt`, `stillest_10s.txt`, `thresholds.npz`.
All 31 usable recordings (the state-trend page uses the 27 of RB23 / RB24). No axon data was read.

## The signal
- The pad box sits on the whisker pad in all 31 recordings (`stillest_10s.png`, left images).
- Frames decoded again from the videos reproduce the saved values (r >= 0.97). The analysis cache differs from the video trace only by 1-2 dropped frames (181 at the end of RB23 10-27 1306).
- Within a recording, pad motion separates still from moving video clips almost perfectly (AUC 0.98-1.00).

## The cut-off (1.65 gray levels, the same for all) is not comparable between recordings
- The strong-movement level (95th percentile) follows the picture contrast of the pad box: r = 0.92 over 31 recordings (edge strength 1.1-2.4).
- RB24 1630 and 1538 have dim, flat pictures; there the cut-off calls 11 of 27 clips the user saw moving "quiet".

## Candidate rule: quiet = below 0.51 x the recording's own 95th percentile
Chosen by a rule fixed before scoring (best balanced accuracy, threshold learned on other recordings, against the user's blind clip labels; 221 windows, 27 recordings).
| | current 1.65 | relative to p95 | relative to contrast |
|---|---|---|---|
| wrong windows of 221 (relative rules: held-out) | 29 | 14 | 18 |
| 1630 + 1538, moving called quiet (of 27) | 11 | 1 | 1 |

Limits: the held-out score is 0.92 against 0.89 for raw gray levels, 95 % interval of the difference -0.02..+0.11, so the labels alone do not prove the gain overall.
In the label family chosen without the pad box ("whisking y/n") a re-fitted single gray-level cut does as well (0.94, p95 0.91; the current 1.65 gives 0.83 there); the other family was sampled with a per-recording relative pad rule, which favours relative measures.
In favour of the relative rule: its best cut agrees between the two families (0.49 / 0.53), the gray-level one does not (1.95 / 1.40).
The p95 rule depends on the mouse moving at least 5 % of the time (true in all recordings). The contrast rule does not, and scores the same within noise.

## Quiet time (%), current -> p95 rule (contrast rule)
1630 84 -> 63 (67), 1538 39 -> 19 (21), 1744 24 -> 40 (48), 1752 35 -> 44 (44), 1423 10 -> 18 (18), 1549 47 -> 52 (54). Full table in `quiet_time.csv`.
The pattern of panel A holds: quiet time in RB24 up to 11-05, 0-3 % from 11-06 and in RB23 after day 1 (one exception under the contrast rule: RB23 10-28 1714, 8 %).

## Why no quiet time from 11-06 and in RB23: the mouse, not the video
The RB24 11-06 and 11-11 videos have the same brightness, contrast, codec and background noise as 11-04 / 11-05 (11-09 1506 and 11-12 1408 are dimmer).
In `stillest_10s.png` the face is still visibly moving in the stillest 10 s of RB23 (after day 1) and RB24 from 11-06, in many of them with the whiskers sweeping; the earlier recordings are still or nearly still there.
Not known: why the behaviour changed.

## Do the camera pictures differ between recordings? (all 51 RB22-24 videos)
Code: `picture_check.py`, then `picture_summary.py`. Files: `pictures_all.png`, `faces_compare.png`, `picture_check.csv`, `picture_summary.txt`.
- All videos are 1856 x 1020. Saved camera settings exist for 22 (the H.264 ones) and are identical (exposure 5000 us, gain 7.86, gamma 0.5, black level 1.5, auto off). The 29 older ones saved none.
- Whole-picture brightness is similar (only 4 of 51 more than 10 % from the median).
- A plain background patch splits cleanly: 41 recordings at 65-72 gray levels, 10 at 47-60: RB22 10-27 1138; RB23 11-12 1746; RB24 10-21 1630, 10-23 1453 / 1527 / 1538, 11-09 1506, 11-12 1408 / 1501 / 1525.
- The face is darker in the same 10. Pad contrast is 1.1-1.5 in nine of them (1.8 in 1453) against 1.7-2.4 in the other 41. After allowing for brightness only 1630 and 1538 are still > 20 % flatter.
- 1630: face visibly out of focus, headplate clamp unusually sharp. 1538 and 11-12 1408: face softer, clamp looks normal; cause unknown. No dependable focus number for every recording.
- Whole days: all four 11-12 recordings (both mice) are darker; on 10-23 only RB24's three.

Labelled clips judged wrongly (moving called quiet, still called active):
| | 25 normal usable recordings | 6 darker ones |
|---|---|---|
| current 1.65 | 13 (1 of 91, 12 of 52) | 16 (11 of 45, 5 of 33) |
| contrast rule, held out | 12 (9 of 91, 3 of 52) | 6 (1 of 45, 5 of 33) |

So the correction is needed only in the darker group, and there it changes quiet time only for 1630 (84 -> 67 %) and 1538 (39 -> 21 %).
Current suggestion (replaces the rules above): keep 1.65 everywhere except 1630 and 1538, which get 1.10 x pad contrast (about 1.28 and 1.24 gray levels).

## Status (2026-12-01)
Checked by the user against the video and adopted. Used by:
- the state-trend and bleb pages (see `../README.md`);
- the recordings database, `face_still_pct` (`brightness_qc/qc_all.py`);
- the brightness comparison (`brightness_qc/events_pair.py`): the cut-off only, with its own 1 s running mean. Its limit was 2.0 before.

**The smoothing matters when counting short events.** Brightness comparison 14:56 / 15:34, calcium bumps per minute while still, same cut-off 1.65: 1.2 / 2.2 with a 1 s running mean, 4.5 / 4.0 with the state pages' Gaussian (SD 1 s), which folds short movement bursts into "still".

Not affected: analyses that define quiet relative to the recording itself (thirds, medians, share of its range) or from the whisking index.

**A new recording** needs its pad contrast first: `python video_survey.py RB24_YYMMDD_HHMM` (dlc-tf). RB22 10-28 1503, RB24 10-28 1826 and 11-23 1410 were added this way (all 1.65).

The check pages in this folder still show the old cut-off against the candidate rules, on purpose.
