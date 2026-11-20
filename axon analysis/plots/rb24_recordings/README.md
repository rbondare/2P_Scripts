# RB24: per-recording analysis, no averaging (2026-11-19)

**The one-page-per-recording figures (RB22 / RB23 / RB24, with the lick-category panel) now live in `../recording_pages/` (INDEX.md, all_recordings.pdf).  The old RB24-only pages were deleted.**

Question: do the individual RB24 recordings of the same tag agree with each other (is it safe to average them), and where they do not, what differs?
Everything here is **per recording**; nothing is pooled.  Code: `axon analysis/rb24_recordings/` (uncommitted).

## What is in this folder
| file | content |
|---|---|
| `Compare_A_agreement.png` | per group: axon-behaviour cross-correlation of every recording (face / whisking / pupil), peak r, ROI x ROI correlation, share of coupled ROIs |
| `Compare_B_events.png` | per group: event-locked average of every recording (square, lick bout, pump, flash, loom, bar), one line per recording |
| `Compare_C_table.png`, `rb24_metrics.csv` | recordings x metrics (the numbers behind A / B) with the suggestion |
| `Compare_D_date_and_range.png` | what separates the recordings: date and behavioural range (not task tag / codec) |
| `rb24_flags.csv`, `FLAGS.md` | automatic flags per recording (EXCL = probably should not enter an average, WARN = caveat, INFO = fact) with the reason |
| `cache/` | per-recording analysis pickles; `analyse_log*.txt` |

## Reading a page
Header: tags (group, spout, codec = MPEG-4 / H.264, level, planes), counts, flags.  **a** raster of ALL accepted ROIs (signal-like on top; common colour scale 0 - 2.2 dF/F on every page) + stimulus blocks,
mean trace, face / whisking / jaw / pupil / ball (/ licks).  **b** ROI x ROI correlation (band-passed 1-30 s, clustered; blue strip = signal-like, amber = other; control = random sets of rejected ROIs).
**c** axon mean vs behaviour cross-correlation (peak r, lag, grey = rejected-ROI control, dashed = 95% of the circular-shift null).  **d** per-ROI r at the population lag (axons / noise-like / rejected).
**e** event-locked averages: blue = raw, teal dashed = after removing face / whisking / ball movement (stimuli only; lick / pump panels are raw), lower strip = behaviour (z).

## Groups and codec
Group = task type (user's choice): lick task with spout (9), passive square without spout (4), open-loop visual (8).  Spout == lick/reward task in all RB24 data.  Codec = marker (blue MPEG-4 until 10-29,
orange H.264 from 10-30 = new recording software, ~2x bitrate; whisking index recalibrated per codec on 11-10, ON/OFF threshold conservative in H.264, so only the continuous index is shown).

## Data
Fresh `xs` exports of the CURRENT aggregated files (`C:\Users\rbondarenko\2P_cache\xs_rb24`, recalibrated whisking + JawME); the older xs caches of the other analyses were not touched.  Lick-bout / pump tables:
`2P_cache\xs_v2` (task deep dive) and `2P_cache\xs_rb24_task` (1540, 1626 exported now).  Not available for 1452 (task stopped after 69 of 120 trials; the task script needs >= 3 complete subsessions).
Dropped-camera-frame check = `frames.csv` ticks (interval 1.5-10 x median = drop; > 10 x = deliberate pause between stimulus blocks).  1630 ... 1752 have no frames.csv.

## Flags (thresholds in `flags.py`, written down before looking at the results except where noted)
short (< 8 min), partial / interrupted blocks, fewer than 3 (EXCL) / 8 (WARN) signal-like ROIs, ROIs marked unusable, default-iscell backup exists, tracking channels disagree (face-whisk r < 0.5, face-pupil r < 0),
video / pupil coverage, whisking ON > 95%, ball not used / reads running > 70%, projector red-frame sync missing (stimulus times from the PC clock), camera frame drops, dim, neuropil-limited ROIs,
**little behavioural range** (5-95% span of log face motion < 1.0: this threshold sits in the gap seen in these data, 1.19 vs 0.67 - it describes the split, it was not set beforehand), robust-z outliers within a group.

## Re-run
```
python run in suite2p_venv:  axon analysis/rb24_recordings/analyse_rb24.py [session ...] [--force]   # ~25 min for 21 sessions (4 workers)
                              refresh_frames.py ; flags.py ; fig_recording.py ; fig_compare.py        # ~3 min
MATLAB: run_export_rb24.m (part / nparts) makes the xs files; a new session = add it to SESSIONS in rb24_common.py and to run_export_rb24.m
```
