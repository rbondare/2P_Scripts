# Lick-task activity by lick class, per recording (RB22 / RB23 / RB24), 2026-11-19

Code: `axon analysis/lick_classes/` (uncommitted): `lick_classes.py` (analysis, reuses task_deep_dive + cross_session/matched_behaviour), `select_lick.py` (include / exclude rules),
`fig_lick_classes.py` (figures), `export_task_patched.py` (task-table export with per-session patches).  Run with `suite2p_venv`; ~3 min analysis for 14 sessions, ~1 min figures.

## Classes (user's choices)
| class | definition |
|---|---|
| spontaneous lick (wait) | lick bout in the pre-square wait, > 3 s before the end of the wait (task_deep_dive class wait_early); bout = >= 3 licks, gaps < 0.5 s, aligned to the bout onset |
| spontaneous lick (grey break) | lick bout in the long grey breaks between sub-sessions and after the last trial, >= 20 s after the break began (earlier seconds still hold post-trial licking); nothing is rewarded |
| hit | square trial with a lick in the session's response window after the onset (RB24: 0.1-3 s): aligned to the square ONSET and, second panel, to the first lick |
| miss | square trial without such a lick, aligned to the square onset.  Level 1 / 2: a miss still gets the free pump; level 3: no lick, no pump (page header gives the share) |

## What the lick panel shows (now part of the one-page summaries in `../recording_pages/`)
Row 1 population dF/F (signal-like mean, 30 s high-passed best dF/F, baseline -3..-0.5 s) +- SEM and the noise-like control; row 2 face / jaw / whisking / pupil / ball (z); row 3 lick rate;
row 4 MOVEMENT-MATCHED: event minus its matched controls (paired difference +- SEM; yellow = 0-3 s test window; numbers: matched effect, shift-null z / p, raw naive difference, matched / total events, noise-like effect);
Matching = the cross_session/matched_behaviour engine (same face / whisking / jaw / lick rate / ball in the window, same pupil state
before it, controls from a 1 s grid outside square periods; 2 controls per event; null = whole design circularly shifted).

## Other files
The per-recording pages of this folder were replaced by `../recording_pages/` (same panel inside the full page).  `Lick_A_overview.png` every recording one line (raw, matched, window effect) | `Lick_B_forest.png` one estimate per recording with heterogeneity (Q p, I2) of the recommended ones |
`Lick_C_selection.png`, `lick_selection.csv`, `SELECTION.md` include / exclude with every check and reason (rules fixed in `select_lick.py`) | `cache/` per-session pickles.

## Facts found
* RB22_261028_1539: lick sensor stuck (every inter-lick interval exactly 101 ms, 205 "licks" per trial, 1 bout) -> no lick information.  RB22_261029_1516: aggregated file has only CaData / TimeCa (no Stimuli / Triggers / Behav) -> not analysable until re-aggregated.
  So RB22 has no usable lick-task recording.
* 10-28 sessions (RB22 1539, RB23 1714): only trial 1 has a red-frame anchor in the lick log -> lick clock from the lick-triggered face motion (precision ~0.2 s); RB23_1704 the same (10-29).
* RB23_261030_1546 (3 of 4 planned subsessions) and RB24_261111_1452 (69 of 120 trials) needed the task script's sanity asserts relaxed; RB23_261112_1746 is a partial session (crop_to_valid).
* Matched coverage is low for the spontaneous lick classes (30-40 % of the events find equal-movement controls); the matched effect then refers to the matched subset.  The inclusion threshold was first 50 %, changed to 30 % after seeing this.
