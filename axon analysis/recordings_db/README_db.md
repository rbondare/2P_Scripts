# RB22-24 recordings database

> Current definitions, thresholds, validation and caveats of the whole pipeline: `axon analysis/PIPELINE.md` (page with the annotated videos: `plots/pipeline_summary/index.html`).

One row per recording, linked tables, plain CSV (opens in Excel, `readtable` in MATLAB, `csv` in Python, diffable in git).
Master copy: `Z:\Group Members\Rima\Recordings_DB\`   Code: `2P_Scripts\axon analysis\recordings_db\`   Browse: open `index.html` (filter box, sortable, FOV pictures).

## Tables
| File | One row per | Key columns |
|---|---|---|
| `sessions.csv` | recording (every `DATA_2P` folder of RB22-24) | `session` (= `AnimalRB24_261105_1423`), `status`, `task_type`, `stimuli` (readable summary, see below), `spout`, `task_level`, `n_roi_accepted`, `pool`, `flag_reason`, `all_tags`, `stale`, acquisition + FOV geometry, behaviour / timing QC |
| `blocks.csv` | stimulus block (`stim*.mat`) | `session`, `block`, `key` (flash / fff / bar / loom_expand / loom_recede / square / spont / alleyCL), `stim_desc` (one readable line), `n_trials`, `interrupted`, `t_start_2p`, `red_sync_ok`, `params`; square blocks also the task columns below |
| `rois.csv` | suite2p ROI, accepted AND rejected | `session`, `roi` (suite2p index), `accepted`, `agg_row` (row in the aggregated `CaData`), `class` (signal / noise / neuropil), `y_um`, `x_um`, `master_axon` |
| `axons.csv` | master axon matched across RB24 sessions | `master`, position in the common um frame, `sessions` (tentative, see caveats) |
| `animals.csv` | animal | genotype, sex, dates, indicator, virus: **hand-filled** |
| `notes.csv` | session | **hand-edited**: `pool`, `flag_reason`, `curation`, `tags`, `quality`, `visible_activity`, `comments` + `notion_*` columns |
| `fov\<session>.png` | session | mean image with accepted ROI outlines (cyan = signal-like, yellow = noise-like, red = neuropil-limited, green = not classified) |
| `pages\<session>.png` | session | one page: mean image on one photon scale for all recordings and on its own contrast, the recording among all others (photons, noise, slow rises), dF/F of the mean and of the 8 ROIs that reach highest, face motion |
| `traces\<session>_dff.mat` | session with ROIs | `dFF` (ROI x frame), `t` (s, 2P clock), `roi` (suite2p index as in `rois.csv`), `plane`, `roi_class`, `block_key`, `block_t0`, `block_t1`, `source`, `note` |

**dF/F in `traces\`** is the pipeline `CaData.Ca_dFF`: copied from the aggregated file; for recordings without one, the same function (`estimate_continuous_dff`, same settings; time = frame / frame rate) on the suite2p traces of the accepted ROIs. It divides by the running median of (F - baseline), not by the baseline, so it is in noise-scaled units: noise looks the same size at any brightness.
```matlab
D = load('Z:\Group Members\Rima\Recordings_DB\traces\AnimalRB24_261027_1456_dff.mat');  plot(D.t / 60, mean(D.dFF, 1))
```
Both folders are written by `brightness_qc\save_outputs.py` (with `save_dff_traces.m`) during the build, only for new or changed recordings (`--no-files` skips it). The grey dots on a page are the recordings that were in the database when the page was drawn; `save_outputs.py --force` redraws everything.

## Stimuli: what is saved per block
`blocks.csv` has `stim_desc` (full) and `stim_short` (what `sessions.stimuli` is built from) for every block, e.g.
`square | 100% contrast | centre | size 1 | level 2.5 adaptive (L2 59 / L3 61) | reward mode 1 (reward delay 1.5 s) | lick window 0.1-3 s | wait 8-13 s before the square | spout (4734 lick entries in 114 trials)`.
`sessions.stimuli` then reads e.g. `square 100% | centre | level 2.5 adaptive (L2 59 / L3 61) | spout x120` (x = completed trials) or `spont; flash x32; loom_expand (+grey) x10`. `(+grey)` = the loom block asks for 120 s of grey before / after (recorded outside the stimulus frames).
Square (training) blocks, read from the raw `stim*.mat` (so also for sessions that are not aggregated), have their own columns; blank for all other stimuli:
| Column | Meaning |
|---|---|
| `stim_shape`, `stim_contrast_pct`, `stim_size`, `stim_location` | stimulus type: `stimulusType` (square), `StimulusContrast` (30 / 100 %), `StimSize`, `locationMode` (centre) |
| `gui_level` / `level_mode` | the level set in the GUI: 1, 2, 3 or **2.5 = adaptive** (`level_mode = adaptive`: every trial runs level 2 or 3, drawn from the agent state). `specParams.level` in the file is only the level of the LAST trial, so it is not used |
| `n_L1`, `n_L2`, `n_L3` | trials per level: from `levelHistory` in adaptive blocks, all `trials_logged` at the GUI level in fixed blocks |
| `reward_mode`, `reward_delay_s`, `lick_window_s`, `wait_range_s` | `RewardMode` (0 = square shown without reward, 1 = spout + reward), `RewardDelay`, lick window min-max, wait before the square min-max |
| `spout` | **yes = at least one lick is in `lickData` of the block, no = none at all** (rig convention: no spout / reward mode 0 leaves `lickData` empty). Decided by the licks only, not by `reward_mode`; a disagreement is written to `spout_note` |
| `n_lick_entries`, `n_trials_with_licks`, `lick_log_trials` | raw lick-log entries (duplicates not removed, so slightly more than the lick count of the task analysis), trials with at least one, and trial columns in the log (can be one short: 1506) |
`sessions.csv` carries the summary (`spout` yes / no / mixed, `task_level`, `level_mode`, `level_counts`, `n_lick_entries`, `spout_note`); `spout` and `no_spout`, `adaptive_level` are also auto tags. Sessions without a square block have `spout` blank (unknown, not "no").
Before 2026-11-11 `sessions.reward_level` held `specParams.level`, which is wrong for adaptive sessions (3 or 2 instead of 2.5); it is now `task_level`.

## Select recordings
```matlab
names = recdb_select('animal', 'RB24', 'has_block', 'loom_expand', 'min_rois', 10, 'pool', true);   % cellstr of session names
names = recdb_select('task_type', 'lick task', 'spout', true, 'level', 2.5);                       % adaptive-level sessions with a spout
[names, T] = recdb_select('tags', {'task'}, 'exclude_tags', {'stale'}, 'date_from', '2026-10-27');   % T = matching sessions.csv rows
R = recdb_load('rois');   B = recdb_load('blocks');
```
```python
import sys; sys.path.insert(0, r'C:\Users\rbondarenko\projects\2P_Scripts\axon analysis\recordings_db'); import recdb
sel = recdb.select(animal='RB24', has_block='loom_expand', min_rois=10, pool=True); recdb.show(sel)
```
Filters: animal, status, task_type, pool, spout, level, tags / any_tags / exclude_tags, has_block (+ min_trials), min_rois, min_minutes, date_from / date_to, aggregated (Python also `where=lambda row: ...`).

## Image and signal quality (in `sessions.csv`, added 2026-11-30)
Measured by `..\brightness_qc\qc_all.py` to tell a worse recording from a weaker signal. Medians over accepted ROIs, all planes. "Photons" are photon-equivalents (raw counts / detector gain), scaled to the pixel dwell time of a 512-pixel line, so 512- and 1024-pixel recordings compare.
| Column | Meaning |
|---|---|
| `det_gain`, `dark_counts` | detector counts per photon-equivalent (mean-variance of raw frames) and dark level |
| `det_gain_512` | the same per 512-pixel dwell. ScanImage does not log the PMT gain; this measured value was ~31 on 10-17, ~55 on 10-21 to 10-27, ~95 on 10-28 to 10-30, 70-95 from 11-04 on |
| `frames_summed`, `sample_hz` | raw frames added into one analysed frame (5 = five planes summed); analysed frames per second |
| `img_counts`, `img_photons` | mean image above dark, per raw frame |
| `n_roi_qc`, `roi_counts`, `roi_photons`, `roi_contrast` | ROIs measured; their brightness; (ROI - surround) / surround |
| `roi_photons_frame` | photons one ROI collects in one analysed frame (what limits the noise) |
| `noise_pct`, `noise_smooth_pct` | frame noise and the noise left after 0.25 s smoothing, % of ROI brightness |
| `bumps_per_min`, `bumps_chance` | peaks rising at least 5 x the smoothed noise, per ROI; the same for pure noise |
| `bump_size_pct` | median rise of those peaks, % of brightness |
| `slow_rise_pct` | fluctuations of several seconds shared between ROIs (sqrt of the mean pairwise covariance), % of brightness, median of 5-min windows |
| `roi_corr`, `motion_px` | median correlation between ROIs; registration jitter |
| `face_still_pct`, `face_cut` | time with the face still, by the rule of `state_trends\quiet_cut.py` (pad motion below min(1.65, 1.10 x pad contrast) grey levels, still smoothed over 1 s here: the state pages use the 60 ms rule since 2026-12-01 and this column has not been switched, see PIPELINE.md caveat B3), and the cut used |
| `qc_note` | anything that makes the row special |

Read with care:
* **Compare signal with `slow_rise_pct`, not `bump_size_pct`.** Bump size follows noise by construction (the threshold is 5 x noise, so noisier recordings keep only bigger bumps; rank correlation 0.8 across recordings).
* A change in `det_gain_512` changes counts, not the photons collected: compare brightness between days with the photon columns.
* **Noise and bumps depend on the frame rate** (summed 5-plane and 2-plane recordings smooth fewer frames); compare within one kind.
* A bigger ROI selection with more non-axon ROIs lowers the medians; uncurated recordings are noted.
* The traces are suite2p's weighted `F` / `Fneu`. Percentages are about 1.3 x those of the pair analysis (`brightness_qc\events_pair.py`, plain ROI means from the movie); compare rows with each other.
* `face_still_pct`: the cut is lowered where the face video is flat (1630, 1538, 11-09 1506, 11-12 1408); recordings that are not in the `quiet_check` survey use 1.65 and say so in `qc_note` (add one with `state_trends\quiet_check\video_survey.py <session>`, dlc-tf python, then rebuild).
* A shared fluctuation can be activity or brain movement.

## Rebuild
Run `build_recdb` (MATLAB; `.mlx` or `.m`). It runs `export_session_meta.m` (stimulus blocks and the QC that lives in the aggregated files; only sessions whose files changed) and then `build_recdb.py` (suite2p / TIFF header / FOV pictures / joins / image and signal quality of new or changed recordings). Takes ~1 min when nothing changed, plus about a minute for each new or changed recording (`--no-qc` skips that).
Re-run after: aggregating a session, curating `iscell.npy`, a new recording, or editing `notes.csv` (so that `sessions.csv` / `index.html` pick it up).

## What is automatic and what is yours
* **Automatic (overwritten every build):** everything in `sessions.csv` / `blocks.csv` / `rois.csv` / `axons.csv` except the columns copied from `notes.csv`.
* **Yours (never overwritten):** `notes.csv`, `animals.csv`. New sessions get a seeded row (values taken once from the lists that used to be hard-coded in `paper_figures/fig_common.py`: `FLAG` -> `pool=no` + `flag_reason`, `TASK_SESSIONS` / `GREY_SESSIONS` -> `tags`). Edit freely; existing cells are never touched.
* `pool`: `yes` = goes into pooled statistics, `no` = drawn but not pooled, blank = not decided / not analysed.
* `tags` (yours) are merged with `auto_tags` (derived from the data) into `all_tags`, which is what the filters use.
* The Notion table: export it to CSV and run `import_notion.py <csv>`; its columns land in the `notion_*` columns of `notes.csv`.

## Caveats (read before trusting a column)
* Blank = unknown, never a guess. `class` (signal / noise / neuropil, drawn cyan / yellow / red in the FOV pictures) is computed for every aggregated, non-stale session from its cross-session export (`2P_cache\xs\<session>_xs.mat`; 13 of these files still hold the pre-2026-11-10 two-box whisking, harmless for `class`, see PIPELINE.md section 8, same criterion as `cross_session/xs_common.py`). The build makes a missing xs file itself (`export_session_meta.m`, option `xs`); an existing xs file is never re-made, so after re-aggregating a session with the SAME ROI count delete its xs file. Green outlines = no class available (not aggregated / stale / xs export failed). `master_axon` and `pose_*` only for RB24 (FOV matching 2026-11-09).
* `stale = yes`: the aggregated file was made from a different ROI selection than the current `iscell.npy` (different ROI count, or `iscell.npy` newer). `agg_row` and `class` are left blank then, re-aggregate first.
* `master_axon` ids come from `fov_matching`: no reference channel, so "silent" and "absent" axons cannot be told apart, and 1640's ROIs are junk bands. Treat as tentative.
* `AnimalInfo` inside the aggregated files holds the dialog defaults (Ai148 / Rorb, GCaMP6f, placeholder dates), so animal facts come only from `animals.csv`.
* `AnimalRB24_261028_1826` was first saved as `261021_1826` (date typo). The `DATA_2P` folder was renamed on 2026-11-30; the TIFF file names inside still say `261021`.
* `n_trials` = completed trials found in the data (same onset logic as `cross_session/export_xs.m`); raw-only sessions have it for loom / bar / fff blocks only. `trials_requested` is what the stimulus script was asked for.
* `ball_*` columns are what the aggregated file contains; whether the ball log is usable is in `ball_note` (from `session_qc.csv`, 20 sessions) and `ball_sync_ok` (training sessions only).
