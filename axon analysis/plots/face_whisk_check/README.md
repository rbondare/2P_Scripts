# Why "face motion" and "whisking" disagree in the camera data (RB22-24)

> Current definitions, thresholds, validation and caveats of the whole pipeline: `axon analysis/PIPELINE.md` (page with the annotated videos: `plots/pipeline_summary/index.html`). (The on-level of 1.76 discussed in section 8 is the MPEG-4 level; see PIPELINE.md caveat A4.)

Check of 2026-11-25. The rest test (section 3b) covers 35 of 36 videos (RB24_261111_1452 was still running).

## 1. Short answer

- The two traces measure **different movements**. "Face motion" follows movement of the head and facial skin. "Whisking" follows the whiskers in front of the snout.
- They agree in most recordings because both jump up when the mouse goes from **rest to movement**. Within movement alone they mostly run opposite (27 of 35 recordings).
- A recording with (almost) **no rest** therefore shows a negative correlation.
- The figures plot the right data. Their labels invite the wrong reading, and one row is mislabelled.

| Name in figures | Field | What it is |
|---|---|---|
| face motion | `Behav.FacePadME` | frame-to-frame motion energy of a box on the whisker-pad skin beside the nose |
| whisking | `Behav.WhiskIndex` | motion energy of a box above and in front of the snout, divided by a fixed resting level |

## 2. How widespread

Whole-recording r between the two (36 recordings with both traces; 0.2 s bins, 1-30 s band-pass):

| r | recordings |
|---|---|
| negative (-0.34 to -0.71) | 6, all RB23: 1022_1908, 1027_1306, 1028_1714, 1029_1704, 1030_1546, 1112_1746 |
| weak (0.30 to 0.45) | 5: RB22 1027_1138, RB23 1023_1642, RB24 1106_1317, 1111_1452, 1112_1408 |
| 0.5 or higher | 25 |

## 3. What causes it

### 3a. Two kinds of movement

Per-pixel motion maps of the two extreme states (RB23_261022_1908; green = whisking box, orange = face box):

![maps RB23](maps_AnimalRB23_261022_1908.png)

- **Whisking high, face low:** head steady, whiskers spread forward and sweeping.
- **Face high, whisking low:** the whole snout is displaced, and the front whiskers move little. In full frames of 1908 they also look held back ([frame strip](frames_two_states_AnimalRB23_261022_1908.png)).
- The same two states appear in RB23_261030_1546, RB23_261021_1747 and RB24_261027_1456 ([RB24 map](maps_AnimalRB24_261027_1456.png)), including two recordings whose overall correlation is positive.

Whole-video check in four recordings, with measures that do not use the two boxes (1 s bins):

| recording | r (face, whisking) | face box vs eye-region displacement | whisking box vs amount of whisker shafts in front | r (face, whisking) with eye-region displacement removed |
|---|---|---|---|---|
| RB23_261022_1908 | -0.58 | 0.81 | 0.88 | -0.33 |
| RB23_261030_1546 | -0.52 | 0.73 | 0.88 | -0.44 |
| RB23_261021_1747 | 0.62 | 0.91 | 0.89 | 0.53 |
| RB24_261105_1423 | 0.73 | 0.88 | 0.80 | 0.38 |

Head movement accounts for only part of the negative relation. The whiskers themselves also behave differently.

### 3b. The sign depends on whether there is rest

150 one-second windows per video; rest = forepaw motion in the video close to background (no ball sensor used).

"(first x%)" = the long H.264 video could only be read that far, so the windows cover only that part.

| recording | share of windows at rest | r, all windows | r, movement only | r, rest only |
|---|---|---|---|---|
| RB22_261023_1314 | 0.31 | 0.49 | -0.72 | 0.89 |
| RB22_261023_1427 | 0.24 | 0.48 | -0.41 | 0.72 |
| RB22_261027_1138 | 0.26 | 0.14 | -0.69 | 0.54 |
| RB22_261028_1503 | 0.27 | 0.43 | -0.54 | 0.88 |
| RB22_261028_1539 | 0.33 | 0.66 | -0.68 | 0.88 |
| RB22_261028_1631 | 0.32 | 0.65 | -0.51 | 0.86 |
| RB22_261029_1516 | 0.05 | -0.09 | -0.74 | - |
| RB23_261021_1747 | 0.16 | 0.77 | -0.24 | 0.85 |
| RB23_261022_1908 | 0.01 | -0.64 | -0.63 | - |
| RB23_261023_1642 | 0.03 | 0.18 | -0.62 | - |
| RB23_261027_1306 | 0.00 | -0.48 | -0.48 | - |
| RB23_261027_1423 | 0.04 | 0.68 | -0.07 | - |
| RB23_261028_1714 | 0.00 | -0.60 | -0.60 | - |
| RB23_261029_1704 | 0.01 | -0.48 | -0.66 | - |
| RB23_261030_1546 (first 32%) | 0.00 | -0.62 | -0.62 | - |
| RB23_261112_1746 (first 54%) | 0.13 | -0.74 | -0.77 | - |
| RB24_261023_1527 | 0.52 | 0.56 | -0.49 | 0.62 |
| RB24_261023_1538 | 0.23 | 0.64 | -0.05 | 0.76 |
| RB24_261027_1456 | 0.34 | 0.85 | 0.28 | 0.90 |
| RB24_261027_1534 | 0.13 | 0.72 | -0.44 | - |
| RB24_261029_1752 | 0.54 | 0.91 | 0.01 | 0.94 |
| RB24_261030_1744 | 0.36 | 0.87 | 0.55 | 0.93 |
| RB24_261104_1540 (first 38%) | 0.34 | 0.88 | -0.10 | - |
| RB24_261104_1640 | 0.70 | 0.92 | 0.40 | 0.92 |
| RB24_261104_1651 | 0.81 | 0.97 | -0.28 | 0.96 |
| RB24_261105_1423 | 0.38 | 0.77 | -0.07 | 0.85 |
| RB24_261105_1520 (first 36%) | 0.17 | 0.60 | -0.26 | - |
| RB24_261105_1549 | 0.75 | 0.94 | -0.23 | 0.95 |
| RB24_261106_1317 (first 17%) | 0.08 | 0.82 | -0.13 | - |
| RB24_261106_1529 (first 95%) | 0.07 | 0.46 | -0.28 | - |
| RB24_261106_1555 | 0.20 | 0.67 | -0.20 | 0.83 |
| RB24_261106_1604 | 0.15 | 0.46 | -0.37 | 0.86 |
| RB24_261109_1506 | 0.35 | 0.81 | -0.21 | 0.93 |
| RB24_261111_1626 (first 57%) | 0.09 | -0.35 | -0.41 | - |
| RB24_261112_1408 (first 65%) | 0.10 | 0.17 | 0.15 | - |

- With rest windows removed, r is negative in 27 of 35, near zero (within 0.1) in 4, and **positive in 4** (RB24 1027_1456 0.28, 1030_1744 0.55, 1104_1640 0.40, 1112_1408 0.15). So "opposite within movement" is the common case, not a rule.
- Within rest only, r is 0.54 to 0.96.
- RB23_261027_1423 shows that a few rest windows (4%) are enough to make the overall r positive.
- r values here differ from section 2 (different windows, no band-pass).

![rest test](rest_vs_agreement.png)

### 3c. What goes along with "face high, whisking low" in RB23

Top and bottom 10% of seconds by (whisking minus face), in the five negative recordings checked:

| recording | brain motion in the 2P image, px (whisking high -> face high) | mean axon dF/F (same) |
|---|---|---|
| 1022_1908 | 0.97 -> 1.52 | 0.13 -> 0.27 |
| 1028_1714 | 0.79 -> 0.92 | 0.09 -> 0.16 |
| 1029_1704 | 1.19 -> 2.11 | 0.19 -> 0.27 |
| 1030_1546 | 0.87 -> 0.97 | 0.11 -> 0.17 |
| 1112_1746 | 2.26 -> 3.57 | 0.17 -> 0.22 |

So in these recordings the axons go up with the face box and down with the whisking box (1908: r = +0.38 and -0.39). The same moments have more brain motion, so **a motion artefact in the RB23 face-axon coupling is not ruled out**.

## 4. Does the detection work?

| check | result |
|---|---|
| Traces used by the figures = whisker CSVs | Yes, in all 35 recordings checked (some shifted by one frame, 20 ms) |
| Boxes sit on the intended parts | Yes in the four recordings viewed |
| Camera / codec noise explains the negative sign | No: r stays -0.47 to -0.75 with the background box regressed out (six negative recordings) |
| Face box measures face / head movement | Yes |
| Whisking box measures the front whiskers | Yes, but it mixes how much they sweep with whether they are in the box |
| Whisker speed confirmed independently | Only in the two MPEG-4 videos (r 0.85, 0.90 with frame-to-frame angle change). Not in the two H.264 videos (-0.31, 0.27), where that measure is probably too noisy |
| "Index 1 = rest" usable | Not where there is no rest: in 1908 the index is 3-6 for 90% of the recording |
| RB23 ball sensor | **Not believable** (1908, 1546): median 739 and 660 mm/s, r with forepaw motion -0.15 and 0.10 (RB24_261105_1423: 38 mm/s, r 0.68) |

## 5. Why it shows up so clearly in the recording figures

- **Page 1:** the two traces are autoscaled log values on separate rows, so face spikes and whisking dips look like mirror images.
- **Page 3, row b:** each column shows its own trigger behaviour, but only the first column has a y label ("face motion (z)"). The other columns are not face motion.
- **Page 3, "behaviour (z)":** z-scoring blows up small fluctuations in recordings with a narrow behavioural range.
- **Header flag** "one of the video measures is unreliable": not correct. Both respond to real movement; they are different movements.

## 6. Suggested changes (none made yet)

1. Rename "face motion" to "snout-pad motion" and "whisking" to "front-whisker motion".
2. Give every column of page 3 row b its own label.
3. Reword the flag, for example "face and whisker boxes anti-correlated: little or no rest in this recording".
4. Do not use whisking on/off or "index above rest" where there is no rest.
5. Optional: add eye-region displacement as a separate head-movement trace. Separating whisker sweep from whisker position would need whisker tracking, which we do not have.

## 7. Limits

- Maps and whole-video scans cover a handful of recordings, not all.
- The rest threshold (forepaw motion below background + 2 gray levels) was set by looking at a few recordings and has no hand-labelled check. "Rest" means forepaws at rest.
- "Whiskers held back" is a visual impression from 1908, supported by fewer shafts crossing the front arc. There is no whisker tracking.
- In RB23_261112_1746 the windows counted as rest are not lower on either box, so the threshold probably misfires there (H.264 noise).
- Seven H.264 videos were only partly readable in the rest test (marked in the table). The `maps` command skips unreadable windows without saying so, so the RB23_261030_1546 map probably also comes from the early part of that video.
- Ball-based comparisons for RB23 made during this check were discarded (see section 4). Nothing above uses the RB23 ball.

## Files

- Code: `axon analysis/face_whisk_check/face_whisk_check.py` (commands `survey`, `rest`, `rest-summary`, `maps`, `scan`; usage at the top of the file). Run in the `dlc-tf` environment.
- Here: `box_survey.csv`, `rest_test.csv`, `scan_*.csv/.png`, `maps_*.png`. Per-frame caches: `C:\Users\rbondarenko\2P_cache\face_whisk_check`.
- Sections 2, 3c, the export check, the noise regression, the ball check and the frame strip came from one-off scripts that are not kept in the repo.

## 8. Blind rating test (RB22_261027_1138, 32 different clips, 4 repeated)

Definitions used by the rater: **whisking** = active back-and-forth sweeping of the whiskers, including pad skin that moves because of it. **Face movement** = nose and jaw movements, not the whisker pad.

| finding | numbers (rank correlation: 1 = same order, 0 = no relation) |
|---|---|
| Current "face motion" box (pad) does not measure the face score | -0.05 |
| Current whisking index follows the whisker score moderately | 0.52 (95% interval 0.15 to 0.78) |
| The on level is too high for this definition | of 23 clips scored 2-3 the code called 9 off; a level near 1.24 instead of 1.76 gives 3 errors instead of 11 (fitted to these clips) |
| A level near 1.24 would change much of the session | share of time called whisking 46% -> 76%; resting index is about 1.2 |
| Lower whisker fans do not follow the whisker score better than the current box | front-lower 0.20, under chin 0.42, current box 0.53 |
| No box of motion energy follows the face score positively | nose box 0.12, jaw box -0.56 |
| Tracked nose-tip movement relative to the head does | 0.58 (0.30 to 0.76) |

Cautions: one recording; many regions and measures were tried on the same clips, so the best ones look better than they are; the repeated clips got the same score in 2 of 4 cases (largest difference 1); eye-region (head) movement alone follows the whisker score at 0.68, so part of every whisker correlation is general activity.

Files: `rating_AnimalRB22_261027_1138.txt/.png/.csv` (`rating_test.py score`), `regions_*` (`region_test.py`), `nose_track_*.csv` (`nose_track_test.py`). Ratings: `C:\Users\rbondarenko\DLC\rating_AnimalRB22_261027_1138\my_ratings_2026-11-25.csv`.

![regions](regions_map_AnimalRB22_261027_1138.png)
