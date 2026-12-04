# Analysis pipeline of the LC-axon recordings (RB22, RB23, RB24): steps, exact definitions, validation, caveats

Status 2026-12-01. Written from the code, the stored result files and the score files of your blind checks; every number in
section 3 is compared with the code by `pipeline_summary/check_pipeline_doc.py`. A page with all figures and the annotated
mouse videos is built from this file: `plots/pipeline_summary/index.html` (`pipeline_summary/build_summary.py`).

**Where evidence comes from** (marked in the tables): **V** = verified on 2026-12-01 by running code on stored data; **C** = read in the code,
not run; **N** = from earlier session notes, not re-checked today.

**Status words:** VALIDATED = compared with your labels (n given) · ADOPTED = decided and used, not validated · OPEN = needs your decision · STALE = produced
with an older definition.

Contents: 1 data flow · 2 steps · 3 definitions · 4 videos and figures · 5 parallel definitions · 6 validation · 7 caveats · 8 stale results · 9 clean-up manifest (separate file).

---

## 1. Data flow

```
 rig                         per recording                                    on Z: / C:
 ---------------------------------------------------------------------------------------------------------------
 2P tifs (ScanImage, 30 Hz   suite2p (single plane, nonrigid, sourcery)        DATA_2P\<s>\suite2p\plane0
  or 5 planes at 5 Hz)   -->  manual curation (iscell) + merge of axon         Fall.mat (padded for partial runs)
                              segments
 Basler camera 50 Hz     -->  DLC eye + body (RB_DLC_analysis.py)              DLC\work\<s>\eye_results, body_results
 (MPEG-4 to 10-29,            DLC face model, nose tip (analyze_face.py)       DLC\work\<s>\face_samples
  H.264 from 10-30)           face_motion.py: ME of 5 nose-anchored boxes      DLC\work\<s>\whisker_results  (csv, json, qc.png)
                              -> whisking index / on / amplitude / artifact    + copies in Z:\...\preCamera and \Camera
 ball (4 sensor columns),     run_aggregation_batch -> save_preprocessed       Z:\...\Aggregated\<s>_preprocessed.mat
 projector / camera / lick    (dF/F, triggers, stimulus sync, video-to-2P      (CaData, Behav, Triggers, Stimuli,
 triggers, stimulus logs      alignment, ball calibration, DLC + whisker       Locomotion*, VideoParams ...)
                              import)
                                          |
                  export_xs.m  /  v4 export  /  export_v4_extras.py            C:\Users\rbondarenko\2P_cache\
                                          |                                       xs_rb24, xs_v2, xs_lick, v4, v4_extras, xs (STALE)
        axon_analysis_V4 / task_analysis_V2 / pooled (MATLAB, .mlx)            axon analysis\plots\V4, task_V2, pooled_V4
        state_trends, brightness_qc, saccade_valid, pupil_dilation ... (Python) axon analysis\plots\<topic>
        recordings_db (build_recdb)                                              Z:\...\Recordings_DB (csv, pages, traces)
```

Time bases: video frames 50 fps (rows of `Behav`, one per video frame that got a 2P-clock time); 2P frames 30 Hz (single plane) or 5 Hz
(5-plane sessions, suite2p frame = sum of 5 planes); analysis grid 0.2 s (V4 `P.dt`, Python 5 Hz).

---

## 2. Step by step

| # | step | code | output | key parameters | ev. |
|---|---|---|---|---|---|
| 1 | acquisition | rig software (not in this repo) | tifs, mp4, ball / trigger logs, stimulus logs | camera 1856 x 1020 at 50 fps; MPEG-4 ~24 Mb/s until 2026-10-29, H.264 ~50 Mb/s from 10-30 (the recording software changed that day); ball sensor 2 dead; lick sensor = TIFF aux3, camera frame triggers aux1, projector aux0 | N |
| 2 | suite2p | `suite2p_analysis/run_suite2p_RB_axons_V2.py` | `suite2p\plane0\*` | fs 30, nonrigid registration (block 128, maxregshiftNR 5), sourcery detection, diameter 20, threshold_scaling 1.0, custom axon classifier (RB6), extraction neuropil coefficient 0.7 | C |
| 3 | curation | suite2p GUI (manual), then `merge_suite2p_rois.py`, `pad_suite2p_for_aggregation.py`, `export_suite2p_to_mat.py` | `iscell`, merged ROIs (originals kept as `suite2p_unmerged`), Fall.mat | merge when r >= 0.3 after removing the top population PC and nearest pixels <= 10 px apart; padded with NaN for partial runs | C |
| 4 | DLC eye / body | `DLC/run_dlc_to_drive.py` -> `RB_DLC_analysis.py` | `eye_results`, `body_results` (csv + cropped videos) | eye model iteration 3 (snapshot 1,090,000); pupil = 8 points, ellipse from the best 7 (jackknife, radial R2); likelihood >= 0.8; median filter 3; eyeball radius 1.5 mm, 23.4 px/mm | C |
| 5 | DLC face + whisker motion | `analyze_face.py --sample 5 --clip-s 20`, then `face_motion.py` | `whisker_results\<s>_whisker.csv/.json/_qc.png` | section 3.1-3.4 | V |
| 6 | whisker results copies | `run_dlc_to_drive.py`, rollout scripts | DLC\work, `Z:\...\preCamera\<animal>\<s>`, `Z:\...\Camera\<s>` (three copies, see caveat F1) | -- | N |
| 7 | aggregation | `newAggregation/run_aggregation_batch.m` -> `save_preprocessed.m` | `Aggregated\<s>_preprocessed.mat` | iscell from Fall.mat; dF/F = (Fc - p8) / movmedian(Fc - p8) - 1, Fc = F - 0.5 Fneu, p8 = 8th percentile and median window +-15 s; header cache `S2Presult.mat` (delete after re-curation) | C |
| 8 | video to 2P time | `save_preprocessed.m`, `match_camera_ticks_to_triggers.m` | `Behav` rows = video frames with a trigger time; `Triggers.CameraMatch` | frame k <-> trigger k when the counts differ by <= 1; otherwise frames are matched to triggers with the camera hardware ticks (`*_frames.csv`), dropped frames skipped | C |
| 9 | behaviour import | `import_video_behavior.m`, `add_whisker_data.m` (refresh: `refresh_whisker_behavior.m`) | `Behav.PupilArea/PupilBad/PupilAzEl*`, `EyeLid*`, body points, `WhiskIndex/WhiskAmp/WhiskOn/WhiskArtifact`, `JawME`, `FacePadME`; `VideoParams.Whisker` = the json | PupilBad: any of 8 pupil points < 0.8, or eyelid opening < 0.75 x median, or NaN, widened by +-5 frames | C |
| 10 | ball, stimuli, licks | `save_preprocessed.m`, `transform_locomotion.m` | `LocomotionCal`, `Stimuli(k).TimeStimulusFrame`, `Stimuli.lickData` | calibration = latest `CalibrationModel.mat` entry not newer than the recording; stimulus times from red-frame pulses (fallback: stimulus-PC clock, flagged) | C |
| 11 | cache export | `cross_session/export_xs.m`, `v4_functions/export_v4_extras.py`, `v4_load.m` | `2P_cache\xs_rb24`, `xs_v2`, `xs_lick`, `v4`, `v4_extras` | `xs` (old default) is STALE for 13 sessions, section 8 | V |
| 12 | analyses | `axon_analysis_V4.m`, `axon_analysis_task_analysis_V2.m`, `axon_analysis_pooled.m` (+ `v4_functions`, all defaults in `v4_defaults.m`) | `plots\V4`, `task_V2`, `pooled_V4` | pool = yes in the recordings database `notes.csv`; section 3.11 | C |
| 13 | state and QC pages | `state_trends/`, `brightness_qc/`, `recordings_db/build_recdb.py`, `rb24_recordings/`, `saccade_valid/`, `pupil_dilation/`, `lc_in_sc/` | `plots\<topic>`, `Z:\...\Recordings_DB` | section 3.5 | C |

---

## 3. Exact definitions

All constants below are read from the code by `pipeline_summary/facts.py` (`plots/pipeline_summary/facts.json`).

### 3.1 Motion energy and the nose anchor  (`DLC/face_model/face_motion.py`)  **V**

* Anchor: the face-DLC `noseTip`, frames with likelihood >= 0.9. Full-video track: 10 s rolling median. Production tracks are 5 sampled clips of 20 s: the clip medians are interpolated over
  the video (a clip needs >= 25 confident frames). All boxes are placed relative to this anchor, in full-resolution pixels (frame 1856 x 1020, x right, y down).
* Motion energy (ME) of a box = mean over its pixels of |frame t - frame t-1|, after a 1 px Gaussian blur, 8-bit gray levels, per frame at 50 fps; both frames are cropped at the same absolute position (the
  anchor of frame t). Frame 0 and boxes narrower or lower than 20 px give NaN.
* Codec noise: the keyframe (every 12th frame) and the frame after it carry codec noise, not motion; these two frames per 12 are linearly interpolated in every trace (intra-only video is left alone).

| box | (dx0, dy0, dx1, dy1) from the nose, px | what it holds | used for |
|---|---|---|---|
| `front_top` | (-260, -110, 60, 0) | whisker shafts in front of and above the snout, above the lick spout | **whisking index** |
| `fan_down` | (60, 80, 300, 300) | chin, lower jaw, tongue, shafts hanging below the pad | `Behav.JawME` (jaw / lick motion, not whisking) |
| `pad` | (60, -100, 260, 60) | whisker-pad skin right of the nose | `Behav.FacePadME` ("face motion": moves with whisking, chewing, breathing) |
| `fan_front` | (-260, -110, 60, 200) | whole fan in front of the snout; its lower part holds the spout tip | csv only, artifact flag |
| `ctrl` | (-320, -300, -200, -180) | background without face or body | noise reference (csv only) |

![the five boxes in an MPEG-4 session, an H.264 session and a spout session](plots/pipeline_summary/figures/fig_boxes.png)

### 3.2 Whisking index, on/off, amplitude  **V**

* **WhiskIndex** = Gaussian-smoothed (SD 3 frames = 60 ms) ME of `front_top` divided by REST of the video's codec. REST (gray levels / frame): **MPEG-4 0.473, H.264 0.952** = median over the sessions of that codec
  that have a clear rest period (10th percentile within 15 % of the 3rd) of the per-session 3rd percentile of the smoothed ME (`DLC/face_model/calibrate_rest.py`; 14 of 29 MPEG-4 sessions, range 0.30-0.58; 9 of 14 H.264
  sessions, range 0.84-1.65). Index 1 = whiskers at rest.
* **WhiskOn** = hysteresis on the index, then cleaned:

| codec | switches on above | switches off below | in ME gray levels |
|---|---|---|---|
| MPEG-4 | 1.76 | 1.44 | 0.83 / 0.68 (= 1.6 x REST +-10 %) |
| H.264 | 1.45 | 1.40 | 1.38 / 1.33 |

  Then off-periods shorter than 0.3 s inside a bout are closed, on-periods shorter than 0.3 s are dropped, and artifact frames are set off. WhiskOn is NaN on artifact frames in the saved csv / `Behav`.
* **WhiskAmp** = max(index - 1, 0) (NaN on artifact frames): 0 = rest, 1 = twice the resting motion. ME follows the speed of the moving structures, not the whisker angle.
* The threshold is a convention: a continuum lies between "held back" and "clearly whisking"; WhiskAmp / the continuous index carry the graded information.
* The H.264 levels were set from your 51 blind clips (section 6) and then re-checked against the axon coupling of the binary state in 6 sessions (`whisking_lick_check/fix2_rollout/h264_blind_check/coupling_check.py`, N).

Examples (half speed, overlay = stored csv; the clips decode to exactly the csv motion energy, correlation 1.0000, sync offset 0 frames):

**Video** [V1 whisking on/off, MPEG-4, no spout, RB24_261027_1456](plots/pipeline_summary/media/v1_whisking_mpeg4_RB24_1456.mp4)

**Video** [V1b whisking on/off, MPEG-4, RB22_261027_1138 (the recording you rated)](plots/pipeline_summary/media/v1b_whisking_mpeg4_RB22_1138.mp4)

**Video** [V2 whisking on/off, H.264, no spout, RB24_261105_1549](plots/pipeline_summary/media/v2_whisking_h264_RB24_1549.mp4)

**Video** [V2b gentle whisking the H.264 index misses (your blind clip 02 of set 1, RB24_261106_1317 at 240-245 s)](plots/pipeline_summary/media/v2b_gentle_whisking_missed_h264_RB24_1317.mp4)

![index distributions with the on/off levels](plots/pipeline_summary/figures/fig_index_distribution.png)

### 3.3 Artifact (grooming, paw at the face)  **V**

A frame is flagged when the smoothed whisking index > 2.0 x its own 95th percentile, **or** the whole-face motion (mean of ME(`fan_front`)/0.447 and ME(`fan_down`)/0.450, smoothed) > 2.0 x its own 95th percentile (the
second criterion is the former two-box index: grooming mostly shows in the jaw and pad boxes, hardly in `front_top`). Flags are widened by 0.5 s on both sides. Flagged frames are empty in WhiskAmp / WhiskOn
(WhiskIndex itself stays filled; V4 does not mask it).

**Video** [V4 artifact: paw at the face, RB24_261105_1549 at 219-222 s](plots/pipeline_summary/media/v4_artifact_grooming_RB24_1549.mp4)

### 3.4 Jaw and lick motion  **V**

`Behav.JawME` = ME of `fan_down`, raw gray levels. The jaw box is not part of the whisking index because licking drives it: with the independent lick line of RB24_261109_1506 (4,734 licks, N) licking explained 45 % of the
variance of the former index (93 % of its running-vs-still contrast, 87 % of that through the jaw box) and 0.2 % of `front_top`. Today's check on RB24_261105_1423 (all 5,232 sensor licks, running and still together):

![lick-triggered motion of the three boxes](plots/pipeline_summary/figures/fig_lick_triggered.png)

The jaw box carries a lick-locked wave of 52 % of its typical level, the pad box 22 %, the whisker box 10 %: smaller, not zero. ME cannot separate jaw from whisking when both move (jaw box at its rest level in
only 0-1.5 % of whisking time, N), so a "jaw movement" class by ME alone does not exist in the pipeline. A tracked-jaw rhythm (DLC jaw height, 4-9 Hz band, level 2.58 px^2) exists only as an extra for the no-spout pool
recordings (`v4_extras`, `movement_classes.py jaw`).

**Video** [V3 jaw and licking vs the whisker box, RB24_261105_1423 (spout, H.264)](plots/pipeline_summary/media/v3_jaw_and_licking_RB24_1423.mp4)

### 3.5 Face still / moving state (state pages, recordings database)  **V**

Signal: `FacePadME` per camera frame (gray levels, not log). Smoothed with a Gaussian of SD 60 ms. **Moving** = smoothed value >= cut-off; pauses shorter than 0.3 s are joined, bouts shorter than 0.3 s are dropped;
a camera gap longer than 0.25 s splits the trace. **Quiet / still** = every other frame. State pages use 0.2 s steps: a step is quiet when fewer than half of its frames are moving
(`state_trends/quiet_cut.py`: `moving_frames`, `grid_state`; `state_trends.face_state`).

* Cut-off = min(1.65, 1.10 x pad contrast) gray levels (in the code the 1.65 is e^0.5 = 1.6487); pad contrast = edge strength of the pad box (mean gradient after a 1 px blur, median over 40 frames; `quiet_check/video_survey.py` ->
  `plots/state_trends/quiet_check/survey.csv`). It is lowered only where the picture is flat: RB24_261021_1630 **1.28**, RB24_261023_1538 **1.23**, RB24_261109_1506 **1.58**, RB24_261112_1408 **1.26**; every other recording 1.65.
* Scored against your blind labels (213 of 221 windows scored): 1 s clips moving called still 0 of 94, still called moving 7 of 53 (the rule until 12-01: 33 of 94 and 3 of 53).

**Video** [V5 face still / moving, RB24_261023_1538 (dim picture, lowered cut-off 1.23; the old fixed 1.65 shown for comparison)](plots/pipeline_summary/media/v5_face_still_moving_RB24_1538.mp4)

**Video** [V5b face still / moving, RB24_261105_1549 (cut-off 1.65)](plots/pipeline_summary/media/v5b_face_still_moving_RB24_1549.mp4)

### 3.6 Movement starts in V4 / task V2 (`v4_functions/v4_movement.m`)  **C**

moving = `me_pad` (Gaussian 60 ms) above 20 % of its 1st-99th percentile range (artifact frames left out of the range). Chewing / paw = rhythmic tracked-jaw movement (4-9 Hz power above the calibrated level) or
artifact flag; stretches >= 1.5 s are kept, gaps < 0.5 s closed. A **start** = a moving run longer than 1 s after 1 s without movement or chewing, with no chewing in its first 3 s. Passed your start check in 5 recordings
(45 of 49 starts, section 6); the class scheme (`movement_classes.py`: twitch / whisking / chewing) failed its check and is **not adopted**.

### 3.7 Pupil  **C / V**

* Pupil area (px^2) = pi x semi-axes of the DLC pupil ellipse; bad frames (section 2, step 9) are NaN. Pupil diameter for events = 2 sqrt(A/pi) as % of the recording's 99.5th percentile; bad stretches <= 1 s interpolated,
  longer ones split the trace; 0.2 s median filter (`pupil_dilation/pupil_events.py`).
* Dilation event = rise >= 5 % from a local low to the next high; start = last sample at or below low + 10 % of the rise; duration (start to peak) >= 0.5 s, > 10 s flagged slow. Classes: spontaneous (in a grey period, >= 10 s after its start),
  time-locked (0-3 s after looming / 0-6 s after bar ...), screen luminance, other (`v4_defaults.m`).
* Axon windows in V4: baseline -3..-2 s, response 0..2 s (since 2026-11-30, chosen after looking at RB24_261023_1538 only), pupil lag 1.2 s in the tuning curves.

### 3.8 Saccades  **V**

`detect_saccades` (`paper_figures/event_triggered.py`): eye position (az, el) from the DLC pupil, 5-sample median filter; displacement over 100 ms; threshold = max(4 deg, median + 8 x 1.4826 MAD of that displacement);
blink / bad frames excluded (0.5 s window); crossings at least 0.5 s apart; onset = the fastest frame-to-frame step inside the 100 ms window, walked back while the step stays >= 25 % of it (until 2026-11-25 the window start,
~100 ms early, was returned). In V4 a saccade is used only if no stimulus onset lies from 12 s before to 3 s after it. Reproduced today: 703 events in RB24_261105_1423 (the number of your blind check).

**Video** [V6 eye: DLC pupil, dilation events, saccade onsets, RB24_261105_1423](plots/pipeline_summary/media/v6_eye_pupil_saccade_RB24_1423.mp4)

### 3.9 Locomotion (ball)  **C**

Ball speed = hypot(sum of forward, sum of side movement over 0.2 s) / 0.2 s (mm/s), calibrated with `CalibrationModel.mat`. The ball trace of a recording is used when coverage >= 0.7 and the share of time above 50 mm/s < 0.7.
Running onset: >= 5 s below 10 mm/s median, crosses 30, reaches 50 within 3 s. Sensor 2 is dead on the rig; sync is verified by the counter pattern only in some sessions (`Locomotion.SyncInfo.ok`; 0 in RB24_261105_1423).
A video-based proxy exists for one session only (RB24_261023_1527).

### 3.10 Licks and the lick task  **C**

Lick times = lick sensor (TIFF aux3, `Stimuli.lickData`). A bout = licks <= 0.5 s apart, >= 3 licks; isolated bout = >= 1.5 s without a lick before. Classes (spontaneous wait / grey-break / hit / miss): `v4_defaults.m` section "lick task".
Reward rule `after_first_lick` is your statement and not confirmed in the rig code (OPEN).

### 3.11 dF/F, ROIs, statistics  **C**

* In the aggregated file (`CaData.Ca_dFF`): Fc = F - 0.5 Fneu; baseline = 8th percentile in a +-15 s window; dF/F = (Fc - baseline) / movmedian(Fc - baseline, +-15 s) - 1. This is **noise-normalised**, not (F - F0)/F0 (noise-only traces have SD ~0.7).
* V4 "best" dF/F (`v4_dff.m`): (Fc - F0) / max(F0, 5), F0 = running 10th percentile over +-60 s, Gaussian-smoothed 10 s, on the 0.2 s grid. Both exist; the recordings database traces use the pipeline version.
* Signal-like ROI (`v4_signal_like.m`): not neuropil-like (Fc <= 0 in <= 1 % of frames), slow variance >= 4 x the white-noise expectation, >= 2 x as many upward as downward events (+-3 SD of the lower half).
* Null: 1000 circular shifts of the behaviour (>= 120 s) for correlations; shifted onsets within their block for stimuli (1000) and events (500); control blebs (picked bright round spots that are not axons) as the motion control.

### 3.12 Brain movement (in-plane image shift)  **V**

Rigid suite2p shift (`xoff`, `yoff`, averaged over planes). "Image moved" (viewer, `brightness_qc/movement_states.py`): distance of the frame's shift from the shift the image has while the face is still (running mean of
face-still frames, 300 s window), 1 s mean; limit = 95th percentile of that distance while the face is still. Depth (z) is **not** measured. Several other shift definitions are in use (section 5).

![registration shift and image-moved classes of RB24_261027_1456](plots/pipeline_summary/figures/fig_brain_motion.png)

In RB24_261027_1456 the limit is 1.09 px and 52 % of the recording is classed "image moved", 26 % "face moving, image steady", 22 % still (suite2p shifts are whole pixels, maximum +-7 px).

---

## 4. Videos and figures

| name | what it shows | recording and window | source of the overlay |
|---|---|---|---|
| V1, V1b, V2 | whisking on/off, index, amplitude, jaw / pad traces | 1456 (MPEG-4), 1138 (MPEG-4, RB22), 1549 (H.264); 15 s windows with >= 2 whisking bouts and >= 2 rest periods, chosen automatically | whisker csv |
| V2b | gentle whisking the H.264 index misses | 1317, 233-248 s (your blind clip 02) | whisker csv |
| V3 | jaw / lick box vs whisker box during lick bouts | 1423, window with the clearest contrast of 15 s windows with >= 3 lick bouts (selected on purpose; the all-licks average is the figure above) | whisker csv + sensor licks |
| V4 | artifact | 1549, 214-229 s | whisker csv |
| V5, V5b | face still / moving | 1538 (cut-off lowered), 1549 | pad csv + `quiet_cut` |
| V6 | eye, pupil dilation, saccades | 1423, 111-126 s | eye csv, aggregated pupil, production detectors |
| V8a, V8b | **known problem**: you called these RB23 stretches still, the index says whisking | RB23_261022_2004 (index 5-6 x rest for all 15 s), RB23_261023_1642 | whisker csv |
| figures | boxes, index distribution, validation dots, lick-triggered, image shift, four rules, one-axis overview | see the page | stored results |

A brain-movement **video** was not made: suite2p data.bin is registered (the shift is removed) and decoding raw tifs was not attempted; the image-shift classes are shown as a figure instead.

![every measure on one time axis](plots/pipeline_summary/figures/fig_one_axis_overview.png)

---

## 5. Parallel definitions of "moving", "whisking" and "brain movement" (which output uses which)

| name | definition | used by | status |
|---|---|---|---|
| `whisk_on` | front_top index above 1.76 (MPEG-4) / 1.45 (H.264) | `Behav.WhiskOn`; V4 pupil "still", saccade groups, loom, example traces; task V1 | VALIDATED (74 blind clips, section 6) |
| face quiet / moving | pad ME (60 ms) vs cut-off min(1.65, 1.10 x contrast), 0.3 s rules, 0.2 s steps | state pages, bleb pages, DB `face_still_pct` (still the old 1 s smoothing), brightness viewer (old 1 s mean) | ADOPTED (213 windows) |
| V4 "moving" / start | pad (60 ms) > 20 % of its 1st-99th pct range; 1 s still before | V4, task V2 movement starts | start check 45/49 |
| paper-figure bouts | z-scored 5 Hz trace, 1 s smoothing, hysteresis at the 35th / 50th / 65th percentile, 5 s / 3 s | `paper_figures/*`, cross-session pages | STALE (built on pre-fix `xs`) |
| "image moved" | shift distance above the 95th pct at rest | brightness viewer | ADOPTED |
| image shift (others) | `RigidShift` = distance from the session median (V3, V4 native); grid shift = excursion from a ~100 s running mean (`xs_common`, V4 grid); 60 s running mean (`events_pair.py`); 0.93 um (6 px) mask (`ag_data.py`); non-rigid spread (V3) | respective scripts | OPEN: pick one |

![the four "moving" rules on the same 90 s](plots/pipeline_summary/figures/fig_four_rules.png)

On the 90 s shown (RB24_261027_1456) the whisking rule is on 34 % of the time, face moving 54 %, V4 moving 60 %, image moved 20 %; the first two agree on 74 % of 0.1 s steps.

---

## 6. Validation: what has been checked, against what

| definition | evidence | result | ev. |
|---|---|---|---|
| whisk_on, MPEG-4 | your 23 decided blind clips (5 s), stored `whisk_on` > 50 % of the clip | 21 agree; 0 whisking clips called still; **2 still clips called whisking, both RB23** (clip 13 RB23_261022_2004, index 5.7; clip 12 RB23_261023_1642, index 1.6); window-mean AUC 0.909 | V |
| whisk_on, H.264 | your 51 blind clips (21 + 30 stratified by index, 9 RB24 sessions) | 48 agree; 2 gentle whisking clips called rest (index 1.28, 1.29), 1 still clip called whisking (1.40); window-mean AUC 0.978; the rule used when the clips were made (1.6 x REST) was wrong on 6 | V |
| REST per codec | calibrate_rest.py over the sessions with a plateau | MPEG-4 0.473 (14 of 29), H.264 0.952 (9 of 14) | N |
| front_top vs licking | RB24_261109_1506, independent lick line | lick explains 0.2 % of variance; lick effect 4 % of the running contrast (CI 0-9 %) | N |
| front_top vs licking, today | RB24_261105_1423, all sensor licks | lick-locked wave 10 % of the typical level (jaw 52 %, pad 22 %) | V |
| face quiet / moving rule | 213 of 221 blind-labelled windows (1 s and 3-5 s clips) | moving called still 0 of 94 and 0 of 38; still called moving 7 of 53 and 9 of 28 | V (file) |
| movement starts | start check, 5 recordings x 10 starts | 45 of 49 right; quiet clips only 5 of 15 (9 "nose only" = still by your decision) | V (file) |
| class scheme quiet / twitch / whisking / chewing | 84 clips, 2 recordings | quiet 16/20 PASS; twitch 6/20, whisking 14/20, chewing 9/20 FAIL; not adopted | V (file) |
| saccade detector | RB24_261105_1423, your marks | precision 47 of 48 clips; continuous video recall 36 of 48 (75 %), onset error median 0 ms; 703 events reproduced today | V |
| eye pupil fit | aggregated pupil area vs eye csv area of the same frame | r 0.998, ratio 1.000 (RB24_261105_1423) | V |
| image shift classes | none by you | -- | OPEN |
| ball, brain-motion regressions, dF/F | not validated against a ground truth | -- | -- |

![index vs your blind labels](plots/pipeline_summary/figures/fig_validation_blind_clips.png)

---

## 7. Caveats, assumptions, things that need fixing

Ranked by how much they can change a conclusion. **Fix** = I would change this before final figures; **Decide** = your call; **Know** = keep in mind when reading.

### A. Whisking and face definitions

The two MPEG-4 blind clips the index gets wrong, shown as video (you called both still, the index says whisking; the overlay is the stored result):

**Video** [V8a known problem: RB23_261022_2004, index 5-6 x rest for the whole stretch (your blind clip 13 = seconds 5-10 of this video)](plots/pipeline_summary/media/v8a_known_problem_RB23_2004.mp4)

**Video** [V8b known problem: RB23_261023_1642, index 1.6 (your blind clip 12 = seconds 5-10 of this video)](plots/pipeline_summary/media/v8b_known_problem_RB23_1642.mp4)

| # | caveat | consequence | action |
|---|---|---|---|
| A1 | ME measures the speed of anything that moves inside a fixed box, not whisker angle; head motion, image shift, lighting flicker and lick-coupled whisking all enter | RB23: index 5-6 x rest for the whole 15 s of V8a although you judged the stretch still; the cause is not established | **Decide**: RB23 whisking from this index is not interpretable (90-100 % "on" in all 11 RB23 sessions with whisker results, 9 of 11 >= 96 %; V) |
| A2 | Index and amplitude are not comparable across the codec boundary 10-30: H.264 keeps ~2x the sensor noise (REST 0.952 vs 0.473), its index range is compressed (RB24 H.264 p95 ~1.9-2.1 vs 2.1-3.4) | absolute WhiskIndex, WhiskAmp and fraction whisking differ between early and late RB24 sessions | **Know**: use the z-scored index within a session, not absolute values, across the boundary |
| A3 | H.264 hysteresis is only 0.05 (1.40 / 1.45): effectively one threshold; gentle whisking at index 1.0-1.5 cannot be separated from rest | 2 of 51 blind clips missed (V2b); 11-06+ sessions are 93-99 % "on" | **Know**; a lower level fixes at most half of the misses (N) |
| A4 | Conflicting MPEG-4 evidence: the 23 binary clips show no whisking clip called off at 1.76; the graded rating of RB22_261027_1138 (score 0-3, 32 clips) suggested ~1.24 (9 of 23 clips scored 2-3 called off at 1.76) | the MPEG-4 level may be conservative in RB22 | **Decide**: keep 1.76 or make a new binary check for RB22 (video V1b is that recording) |
| A5 | RB22 and RB23 have no H.264 blind set and RB23 never rests (index p5 3.2 in 10-22 1908) so REST is not applicable there | per-animal whisking statements for RB22 / RB23 are weaker than for RB24 | **Know** |
| A6 | Artifact flag is relative to the recording's own 95th percentile: it misses paw-licking in lick sessions (RB24_261105_1423 blind clip 13: jaw 1.5 x median, never 2 x p95) and flags a fixed-ish share in clean sessions | grooming can leak into whisking | **Fix** (lick-session flag) or **Know** |
| A7 | Boxes are fixed pixel offsets from the nose (no scaling with zoom or head size); spout tip height varies between sessions (y ~115 px in 1744, 170-200 px in 1506); front_top is assumed spout-free (checked visually in every session where it is visible, no independent lick line for RB22 / RB23) | a spout reaching into front_top would add lick motion | **Know** |
| A8 | "Face motion" (`FacePadME`, pad box) includes whisking skin; your definition of face movement is nose + jaw, which no trace measures. "Nose only" movement is treated as still by your decision | pad-based "moving" is not "face movement" in your sense | **Decide** whether to rename the Behav field / pages |
| A9 | Jaw cannot be separated from whisking by ME; jaw rhythm tracking exists only for the no-spout pool recordings | no jaw class for spout sessions | **Know** |

### B. State rules

| # | caveat | action |
|---|---|---|
| B1 | The factor 1.10 of the quiet cut-off was fitted on the same labelled clips (optimistic); the cut-off differs in only 4 recordings | **Know** |
| B2 | Five different moving rules (section 5); `whisk_on` misses short bouts that the state rule keeps; V4 has no port of the 12-01 state rule | **Decide** which rule each figure should use |
| B3 | Recordings database `face_still_pct` and `brightness_qc/events_pair.py` still use the old 1 s smoothing; their cache (`brightness\qc\*_face.json`) will not invalidate itself | **Fix** |
| B4 | Panel D (quiet to active transitions) rests on 2 recordings under the 60 ms rule (11 before); the transition-period definition is still open | **Decide** |
| B5 | From 11-06 the RB24 mice never rest (index p3 1.13-1.40 vs 0.84-0.98 earlier, ctrl ME unchanged): behaviour or floor shift, unresolved; quiet time 0-3 % | **Know**: state analyses only on RB24 <= 11-05 |

### C. Brain movement

| # | caveat | action |
|---|---|---|
| C1 | In-plane only; depth movement is not measured; 5-plane z-alignment failed (Suite3D), only rigid y / x shifts usable | **Know** |
| C2 | V4 stimulus regressions remove pad, whisking and ball, not the image shift; "image moved" is 52 % of RB24_261027_1456 by its 95th-percentile-at-rest limit of 1.09 px (whole-pixel shifts) | **Decide** whether shift should be a regressor and whether the class is too sensitive |
| C3 | Five different shift definitions (section 5) | **Fix**: pick one |
| C4 | Detector gain changed between days (~31 on 10-17, ~55 on 10-21..27, ~95 on 10-28..30, 70-95 from 11-04) although "fixed" (N, no answer yet) | **Ask** the rig |
| C5 | A flash on the screen leaks into the detector (0.24 counts on the 10-17 flyback frames for 0.5 s): measure responses from 0.7 s (N) | **Know** |

### D. Eye and saccades

| # | caveat | action |
|---|---|---|
| D1 | The saccade detector was checked on one recording (precision 47/48, recall 75 %); 28 of 31 recordings run on the 4 deg floor; 9 of the 12 missed saccades were 1.7-3.7 deg; a 3.0 deg / 0.2 s setting would find 92 % (optimistic, same labels) | **Decide** (offered 11-25, not changed) |
| D2 | Saccades are not specific in the LC axons beyond the behaviour regressions (+0.052 SD after body motion, onset-specific part not clearly > 0) | **Know** |
| D3 | Pupil windows were chosen after seeing RB24_261023_1538; other recordings are the test. The pre-onset "dip" is an analysis result, there is no dip definition in the code | **Know** |
| D4 | Two pupil-dilation definitions exist: `pupil_events.py` / V4 (diameter, 5 %, 0.5 s) and `paper_figures` (z-scored area, 2 s smoothing, percentile crossings) | **Fix**: retire the second |

### E. Data and timing

| # | caveat | action |
|---|---|---|
| E1 | Frame drops (11-12 sessions): tick matching has a one-trigger blind spot (a wrong first pairing is invisible without a 2P stop). Checked today: RB24_261112_1408 (13,879 of 124,079 triggers = 11 % have no frame, residual SD 0.04 ms) and RB23_261112_1746 (1,341) are aggregated with `Triggers.CameraMatch`; RB24_261112_1525 and 1501 have no aggregated file | **Know** (V) |
| E2 | Aggregated dF/F is noise-normalised, V4 uses another baseline; neuropil factor 0.7 (suite2p extraction), 0.5 (aggregation, V4), 0.7 (`compute_dff_from_fall`) | **Know** |
| E3 | Ball: sensor 2 dead, several training logs truncated, RB23 ball not believable, RB24_261105_1423 sync flag 0 | **Know** |
| E4 | Reward rule of 11-05 and which sessions share it unconfirmed | **Ask** |
| E5 | One-recording evidence: lick contamination (1506), saccade check (1423), pupil windows (1538), flash excess (10-17) | **Know** |

### F. Operational

| # | caveat | action |
|---|---|---|
| F1 | Three copies of every whisker result (DLC\work, `preCamera`, `Camera`) must stay in sync; the Camera copies of 21 unaggregated sessions once held the original version (fixed 11-10, N) | **Know** |
| F2 | MPEG-4 jsons store the legacy `threshold_x_rest`; `whisk_on_above_index` exists only in the 2026-11-10 H.264 jsons | **Know** |
| F3 | `refresh_whisker_behavior.m` defaults to backup tag `v1`, and its header says a backup file is never overwritten: a run without a new `'backup_tag'` therefore cannot back up the version it replaces (header read, not run) | **Know**: always pass a new tag |
| F4 | `export_session_meta.m` never overwrites an existing xs; `export_xs.m` defaults to the stale `xs` folder | **Fix** |
| F5 | `.mlx` settings differ from the `.m` (V4 `save_figs`; pooled `save_figs`, `force_recompute`; V3 `session`) | **Know** |
| F6 | `RB22_261008_1813` has no whisker results; `RB_DLC_analysis.py` needs numpy < 1.24; `ops.npy` needs numpy 2 (suite2p env) | **Know** |

---

## 8. Stale results (not re-run, by your decision)

| what | why stale | regenerate by |
|---|---|---|
| `2P_cache\xs` for 13 sessions (RB24 1630, 1527, 1538, 1456, 1534, 1752, 1744, 1651, 1423, 1520, 1317, 1529, 1604) | no `JawME`, WhiskIndex is the original two-box index, WhiskOn ~100 % | re-export with `export_xs.m` or point `xs_common.XS_DIR` to `xs_rb24` (verified today) |
| everything built from `xs` by default: `cross_session/*`, `paper_figures/*` (Fig 1-12), `matched_behaviour` without `MB_XS`, `axon_groups`, `axon_factors`, task V1 `_task.mat` | read the old whisking | re-run after the re-export |
| `xs_v2` for 7 sessions older than their aggregated file | re-aggregated 11-19 (ROI count may differ; whisking fields unchanged) | re-export |
| saccade onsets ~100 ms early (before 11-25): `rb24_recordings/cache` (all but the 3 recordings added 12-03), `summary_figures/cache` and the pages / `INDEX.md` saccade counts; the archived `plots/old/recording_figures_2026-11-25` (`plots/recording_figures` was rebuilt 12-03 with the fixed onsets) | fixed `detect_saccades` | rebuild the pages |
| `face_still_pct` in the database and `brightness_qc/qc_all.py`, `events_pair.py` | 1 s smoothing instead of the 60 ms rule | rebuild the DB |
| `plots/state_trends/before_fine_rule`, `plots/matched_behaviour/backup_*_old_whisking` | kept on purpose | -- |

---

## 9. Clean-up manifest

Listed, nothing changed: see [CLEANUP_MANIFEST.md](CLEANUP_MANIFEST.md) (tick the rows you want removed or archived).
