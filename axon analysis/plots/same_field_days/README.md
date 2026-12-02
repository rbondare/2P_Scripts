# Same field, different days: why does the same axon's activity differ?  (Stage 1: matching, image brightness, axon brightness)

Code: `axon analysis/same_field_days/` (`sets.py`, `match.py`, `brightness.py`, `figs_stage1.py`), run with `miniforge3\envs\suite2p_venv\python.exe -B`.
Built 2026-12-01. Z: is only read; nothing in the database, in `fov_matching` or in any existing script was changed; nothing committed.
Stage 2 (signal in photons, drift) and Stage 3 (behaviour tests, final scorecard) are not done yet.

Rerun order: `match.py` (3 min) -> `brightness.py` (first time ~40 min: reads 100 frames per 5-min window from every `data.bin`, cached in `C:\Users\rbondarenko\2P_cache\same_field_days`; `--axons` redoes only the axon part) -> `figs_stage1.py` (1 min). `match.py --similarity` writes `fov_similarity.csv` (every pair of recordings of one animal).

## Sets (each: recordings of one field)
| set | recordings | shared ROIs | on separate fibres | matched ROIs of the smaller set (chance) |
|---|---|---|---|---|
| `rb24_1104_1106` | 11-04 15:40, 11-05 14:23 (ref), 11-05 15:20, 11-06 13:17 | 32 | 8 | 0.67 / 0.85 / 0.75 (0.12-0.15) |
| `rb24_1109_1123` | 11-09 15:06 (ref), 11-11 16:26, 11-23 14:59 (+ 11-23 14:10 as same-day extra) | 21 | 3 | 0.54 / 0.78 (extra 0.85) (0.11-0.16) |
| `rb24_1111_1112` | 11-11 14:52 (ref), 11-11 16:26, 11-12 14:08 | 54 | 11 | 0.68 / 0.72 (0.10-0.16) |
| `rb22_1023_1029` | 10-23 13:14 (ref), 10-27 11:38, 10-28 15:39, 10-29 15:16 | 8 | 7 | 0.56 / 0.55 / 0.72 (0.06-0.08) |
A shared ROI = accepted in every recording of the set and its matched ROIs overlap each other. **Neighbouring ROIs of one fibre are not independent**: 32 ROIs are 8 fibres, 21 are 3 fibres. Treat the fibre as the unit for any statistics.

## What was found
1. **Matching.** The earlier registration (`fov_matching`, 11-09) was decided by one very bright blob. With bright pixels capped at 3 SD the shift moves by 1-2 um and matches rise (11-05 14:23 vs 11-12 14:08: 12 of 61 -> 31 of 59). After that the local misalignment is small (median 0.5 um or less, max 1.1 um, measured on the image tiles without using ROIs), so plain shifts are enough; the affine correction in `match.py` is only kept when it increases matches and never was. `fov_matching` results for recordings after 11-06 and the database `master_axon` column were made with the old shift and may be less reliable; they were not changed.
2. **Raw counts mislead; photons do not.** The detector gain is not logged and differs between recordings (RB24 11-04..06: 194 / 153 / 142 / 165 counts per photon), so counts differ by 30 % although the field is equally bright in photons per pixel (0.332-0.336 on all three days). Gain is stable inside a recording (checked at 8 times in each of 4 recordings: within about 7 %).
3. **The field gets darker with imaging time, toward a common floor (RB24).** In every long RB24 recording the field falls from 0.43-0.59 to 0.23-0.33 photons per pixel within about 40-60 min (11-09: raw counts 38.9 -> 10.7 over 93 min), with constant gain. Each day starts bright again (0.43-0.54), a recording that starts later in a day starts lower (11-11 16:26 and 11-23 14:59: 0.24-0.28 in their first 20 min; 11-09, 11-12: 0.46-0.51), and a recording that starts at the floor stays flat (11-11 16:26). The last 20 min of long recordings agree (0.23-0.33); the first 20 min differ by up to 2x. Whole-recording medians therefore mostly say where on this curve a recording sits and how long it is. RB22 declines too (10-27 0.57 -> 0.34, 10-29 0.65 -> 0.43) but to a higher level, and 10-23 13:14 is flat at 0.33.
4. **Noise relative to brightness rises as the field darkens** (axon trace noise / brightness 0.09-0.13 at the start -> 0.15-0.19 later): the same axon is noisier later in a recording and in a recording that follows an earlier one.
5. **Axons follow the field in RB24, not in RB22.** RB24 11-11/12: axons 0.86x and 1.60x vs whole field 0.83x and 1.70x. RB22: 10-29 field 1.56x but axons 1.08x, contrast to surround 0.63 vs 0.82 (8 ROIs only).
6. **The image itself changes on some days.** Vessel-scale contrast +58 % and image similarity 0.79 on 11-06 (11-05 15:20: 0.97), similarity 0.62 on 11-12, RB22 vessel contrast 0.086 -> 0.116 -> 0.120 -> 0.177 and similarity 0.88 / 0.81 / 0.72 across 10-27/28/29: plausibly a different focal plane or tissue appearance. **Spots of the reference recording (> 0.1 photons above surround, blob left out) that have no accepted ROI in the other recording, brightness there relative to the reference:** days that look like the reference (similarity >= 0.81): 11-04 0.74x, 11-05 15:20 0.80x, 11-11 16:26 (vs 14:52) 0.66x, RB22 10-27 1.20x, 10-28 0.97x, about the same as the accepted spots (0.75-1.21x); days that do not (similarity <= 0.79): 11-06 0.25x (n=6), 11-23 14:59 0.33x (n=20), 11-11 16:26 vs 11-09 0.11x (n=27), 11-12 0.07x (n=19), RB22 10-29 0.14x (n=5) against 0.60-1.06x for the accepted spots; 11-23 14:10 0.80x vs 1.46x. So an axon without an accepted ROI is mostly just as visible when the field looks the same, and dim or gone when it does not: on those days the missing axons are a focal-plane / visibility effect, not (only) curation or silence. Spot numbers are small (5-34).
7. **Laser % and zoom do not explain the differences**: laser 60 % in every recording, zoom 1.7-2.6 (the pixel size changes the number of pixels per ROI, which is why brightness is quoted per pixel). Detector counts differ only through the gain (point 2).

## Definitions
photons per pixel = (counts - dark level) / detector gain x (pixels per line / 512); gain and dark level per recording from `signal_qc.csv`. The whole-image value of this recipe reproduces the database column `img_photons` (0.332-0.336 vs 0.344-0.345; the database value contains the bright blob).
Image rows are measured on the same physical pixels in every recording (common field after registration, 2 um in from the border). Field = bright blob left out (RB24); background = also away from every accepted ROI. Contrast = SD of the structure image / field brightness, with photon noise removed by correlating two independent mean images (even / odd sampled frames). Axon rows are from each recording's own suite2p F / Fneu of the shared ROIs. A change counts only if it exceeds 2 x the spread between 5-min windows and 5 % of the reference value (`compare_pair.py` rule).

## All pairs
`fov_similarity.csv`: every pair of single-plane recordings of one animal (342 pairs): image correlation r after the clipped shift, shift, overlap, and (r >= 0.6) matched ROIs vs chance. 17 pairs have r >= 0.9; most are same-day pairs, besides the four sets also 10-27 14:56/15:34, 10-23 14:53/15:27, 11-05 14:23/15:49, 11-06 15:29/15:55/16:04, RB22 10-23 13:14/14:27, RB23 10-27 13:06/14:23.

## Files per set (`<set>/`)
`check_overlays.png` (matched outlines and alignment, look at this first), `1_image.png`, `2_axon_brightness.png`, `3_brightness_over_time.png`, `scorecard_stage1.png/.csv`, `axons.csv` (fibre and suite2p ROI index in every recording), `registration.csv`, `image_measures.csv`, `axon_brightness.csv`.

## Limits
Stimulus and task differ between recordings; the decline of the field is a photon count without a reference channel (bleaching of the indicator, tissue or focus cannot be separated here); 11-12 14:08 has data for its first ~20 min only; 11-23 14:10 is a 21-min extra; 3-11 fibres per set; the dataviz colour validator could not be run (no node on this machine), the blue / orange pair of the earlier pair figures was reused.

# Stage 2 (2026-12-02): bleaching, signal of the shared axons, drift

PMT gain setting: the user states it was never changed, so the measured counts per photon of Stage 1 (142-194) is unexplained (it is stable inside a recording while brightness changes 3.6x). Everything below uses RAW COUNTS above the dark level and ratios, which do not need the gain; photons (Stage 1) are only as reliable as that estimate.
Code: `bleaching.py`, `figs_bleaching.py`, `signal_drift.py`, `figs_stage2.py`. Files: `bleaching/` (`1_bleaching.png`, `bleaching.csv`, `bleaching_day_model.csv`) and per set `4_signal_vs_brightness.png`, `5_drift.png`, `scorecard_stage2.png`, `signal_windows.csv`, `signal_summary.csv`.

## Bleaching (all 43 single-plane recordings with traces; neuropil of the accepted ROIs, 30 s bins; fit floor + A exp(-t / tau))
- From 11-04 on (zoom 2.2-2.6, 1024-pixel lines) recordings lose a median 40 % of the start level (range 5-78 %), October recordings a median 13 % (0-81 %; recordings of at least 20 min, 5-plane sums left out); zoom alone does not explain it.
- First recording of an RB24 November day: start 44-51 counts, floor 11-33, tau 12-45 min (11-04: 50 -> 11, tau 42; 11-06: 51 -> 27, tau 16; 11-09: 44 -> 15, tau 35; 11-11: 48 -> 20, tau 26; 11-12: 50 -> 33, tau 12 over 23 min; 11-23: 50 -> 18, tau 20; 11-05 starts at 34 -> 25, tau 8). One day curve on cumulative imaging time fits single-recording days with R2 0.94-0.99.
- Gaps of 4-36 min with the laser off give partial recovery: level at the start of the next recording / end of the previous one median 1.10 (0.87-1.46), unrelated to gap length.
## Signal
- Event size follows the brightness: size ~ brightness^0.88 / 1.27 / 0.97 / 0.69 (sets 1-4); frame noise ~ brightness^0.54 / 0.50 / 0.54 / 0.63 (photon statistics: 0.5). Bleaching therefore shrinks events in proportion (dF/F stays about the same) and lowers the SNR with the square root of the brightness loss in sets 1-2.
- Set 1: 11-06 13:17 has 39 % smaller and 37 % rarer events than 11-05 14:23 at the same brightness (SNR -42 %, corrected SNR 0.80 vs 1.14-1.39); 11-04 and 11-05 15:20 equal the reference. Set 3 (11-11/12): same SNR (4.3, 4.3, 3.6; corrected 1.03, 1.06, 0.85). Set 2: later recordings dimmer and SNR 3.6-5.0 vs 7.0 (corrected 0.80-0.94 vs 1.35 of the reference). RB22: events 37-74 % larger on later days than 10-23 (SNR +24..+63 %).
## Drift inside recordings (structure similarity of window w to window 0, 1 = as similar as two halves of window 0)
- 11-04 15:40 drifts out of its first plane: 0.53 after 30 min (all other RB24 recordings 0.86-0.99 at the end; 11-06 13:17 falls to 0.79 only after 95 min; RB22 10-29 ends at 0.81). Registration jitter is stable.
Limits: 3-11 fibres per set (intervals are wide); events counted with a local 4 x noise threshold on even frames, heights read from odd frames; bleaching cause (indicator, tissue, focus) not separable without a reference channel.
