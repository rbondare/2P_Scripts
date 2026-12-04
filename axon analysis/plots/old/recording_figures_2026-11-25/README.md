# Per-recording figure set: single events / single trials as heatmaps + every ROI outline (2026-11-20)

> Saccade events on these pages and in `INDEX.md` use onsets ~100 ms early (detector fixed 2026-11-25, caches not rebuilt). Current definitions, thresholds, validation and caveats of the whole pipeline: `axon analysis/PIPELINE.md` (page with the annotated videos: `plots/pipeline_summary/index.html`).

One folder per usable RB22 / RB23 / RB24 recording (31, the same list as `plots/recording_pages`), `<recording>.pdf` = all pages of that recording (vector), `all_recordings.pdf` = everything in one file (138 pages, 1300 px wide),
`INDEX.md` = table with links, ROI counts, number of events / trials and flags. Nothing is pooled across recordings.

## Pages (same analyses and colours as the summary figures `plots/summary_figures`)

| page | content | summary figure |
|---|---|---|
| 1 overview | raster of all accepted ROIs + face / whisking / jaw / pupil / ball / licks, ROI x ROI correlation, axon-behaviour cross-correlation against time-shifted behaviour (panel c, changed 2026-11-25: grey = 95% of 1000 shifts of >= 120 s at every lag, dashed = 95% of the highest \|r\| of a shift; before, grey was random sets of rejected ROIs), per-ROI sign (panel d, grey = rejected ROIs) | Fig 1, 2, 9 |
| 2 outlines | FOV with **every suite2p ROI outline** (accepted: blue signal-like, amber noise-like, purple Fc <= 0; other ROIs thin grey), max projection with the accepted ROIs numbered, ROIs coloured by their coupling with face motion, ROI table (r with face / whisking / pupil, class), r vs distance, PCA, tuning curves | Fig 3 (tuning), 4, 12 |
| 3 events | face-motion bouts, whisking bouts, pupil dilations, locomotion onsets (ball), saccade-like eye movements: **every single event as a heatmap**, the behaviour that defines it (heatmap), mean +- SEM with circular-shift null, all behaviours, ROI x time average, response per event vs time in the recording | Fig 3 |
| 4 stimuli | each stimulus type present (flash, full-field flash, bar, expanding / receding loom, square): **every single trial as a heatmap** (axon mean) and the same trials of face motion, ROI x time, mean raw / movement removed, behaviour, ROI x trial response matrix, trial-by-trial scatter of axon response vs evoked behaviour | Fig 5, 10 |
| 5 lick task | lick-task recordings: spontaneous lick (wait), spontaneous lick (grey break), hit, hit aligned to the first lick, miss: **every single event as a heatmap**, mean, behaviour, lick rate, movement-matched difference | Fig 6, 11 |

## Conventions
- Colour scales are **common to all recordings** (axon dF/F +-0.5 for trials, +-1 for behavioural events, ROI averages +-0.4 / +-0.6, behaviour z +-2.5), so a pale heatmap = small response, not rescaled.
- Single events / trials are in **chronological order** (first on top); white lines in trial heatmaps = block boundaries, so drift and block effects stay visible.
- dF/F = BestDFF recipe (Fc = F - 0.5 Fneu, running 10th-percentile baseline +-60 s); trial / event traces 30 s high-passed (stimulus, lick) or baseline-subtracted (behavioural events), same as `cross_session/stim_response.py` and `paper_figures/event_triggered.py`.
- Flags of `rb24_recordings/flags.py` are printed on every page (red = probably exclude, amber = caveat, grey = info); recordings with a CAVEAT are included, the usable rule is the one of `recording_pages`.
- Outlines: accepted ROIs are matched to suite2p footprints by position (all but one ROI of RB24_261029_1752 matched); constituents of merged ROIs are not drawn; RB24_261106_1604 has only its 160 curated ROIs stored in suite2p (no "other" ROIs).
- Behavioural events need quiescence before the onset (>= 5 s, pupil 8 s): recordings in which the mouse is nearly always moving have few or no bouts (RB24_261030_1744: 5 face bouts, RB24_261105_1549: none); saccade-like events are detection-limited.
- Square sessions have one stimulus column; the free columns of page 4 show the trial-by-trial scatter against whisking and pupil.

## Rebuild
`axon analysis/recording_figures/`: `rec_data.py [session ...] [--force]` (data cache `cache/`, ~4 min for all, 4 processes) then `rec_figures.py [session ...]` (~4 min for all; without arguments it also writes INDEX.md and all_recordings.pdf).
Run with `miniforge3\envs\suite2p_venv\python.exe`. Needs the caches `plots/rb24_recordings/cache` (state, stimulus averages, movement-removed responses) and `plots/lick_classes/cache` (lick classes), Z: for the suite2p footprints and images.
Checked: trial counts of every stimulus type equal the earlier cached analysis, and the signal-like mean of the ROI-level trial matrices reproduces the cached population trials (max difference < 0.02 dF/F).
