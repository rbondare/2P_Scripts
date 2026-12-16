# Why do all four RB24 11-06 recordings show no link between axons and behaviour?

Recordings: 11-06 13:17 (lick task, spout), 15:29 (passive square, no spout), 15:55 (looming, 4 min), 16:04 (looming).  Reference days: 11-05 14:23 / 15:20 / 15:49.
Code (all in `axon analysis/state_by_field/`, run with `miniforge3\python.exe -B`; Z: is only read; nothing committed):
`why_1106.py` (ROI level), `why_1106_blocks.py` + `why_1106_blocks_analysis.py` (ROI-free 16 px blocks), `why_1106_fibre_coupling.py`, `why_1106_images.py` (max projection / mean image).
Written 2026-12-14.

## 1. Signal and segmentation  (`roi_level.csv`, `blocks.csv`, `results.txt`, `blocks_maps.png`, `blocks_results.txt`, `fibre_coupling.*`)
- Suite2p ROIs on 11-06 are fragmented: median 150-190 px, rounder, about twice as many (11-05: 250-300 px).
- Not photon noise: odd/even-frame reliability of fibre slow traces 0.81-0.95 (other days 0.86-0.98); fibre SD 7-14 % of brightness (11-05: 9-16 %).
  But fibre-to-fibre correlation is 0.01-0.04 (11-05: 0.2-0.4), also among the largest third of fibres, and single fibres do not follow the behaviour state with mixed signs either.
- ROI-free test (16 px block traces, first 20 min): 15:29 has no block that follows the state, 16:04 almost none. The test is **weak**: 11-05 15:20, which clearly follows at fibre level, is as weak
  at block level as 13:17, so segmentation is excluded for 15:29 (and mostly 16:04) but not for 13:17.
- Not bleaching: 13:17 fibre sharing is 0.02-0.04 in every 10-min block from minute 0 while brightness falls 70 -> 43; 16:04 is as bright as 13:17 and also about 0.
- The same measures in all four recordings, task / no spout / stimulus alike: only the looming disc evokes a response (+2.6 %).
- Behaviour: the mouse hardly ever rested (face still 0.3-1.3 % of the time; ball median 260-330 mm/s, rests 3-8 %; 11-05: 40-136 mm/s, 30-67 % rest). Across 22 RB24 recordings fibre-fibre
  correlation follows the share of quiet-face time (rho 0.87); 11-11 14:52 and 11-12 14:08 also have almost no rest and near-zero correlation.
- The rig was unchanged (user, 12-14). Video frames (body camera, 1 s spacing, 5 recordings): same headbar, objective, camera view; spout absent only in 15:29 / 16:04 as intended; awake mouse,
  whiskers forward, forepaws stepping at the bottom of the frame in all recordings. Still frames cannot quantify movement (the numbers above do).

## 2. Is the field itself different?  (`images/`)
Method (`why_1106_images.py`): suite2p `max_proj` (= `Img_max` of the aggregated files) and `meanImg`, resampled to 0.5 um, z-scored (median / MAD, clipped at +-3 SD), shifted onto each other by the peak of the masked
normalised cross-correlation, then correlated and subtracted. Bands: fine 0.5-2 um (axon width), medium 2-6, coarse 6-20 (vessel shadows, haze). Same-day pairs are the "no change" baseline.
- **Coarse structure is the same** (mean image, coarse band r >= 0.95 between any two recordings): same vessels, same place. The registration shifts are 6-8 um in y between 11-05 and 11-06 and 1.7 um in y and in x between 13:17 and the afternoon recordings.
- **Axon-scale structure is different** (mean image, fine band): same-day pairs 0.79 (11-05 15:20 vs 15:49) and 0.92 (11-06 15:55 vs 16:04); 11-05 15:20 vs 11-06 13:17 0.75, vs 15:29 0.35, vs 16:04 0.27; 13:17 vs 15:29 0.49.
  Max projection: whole-image r 0.97 (11-05 pair), 0.94 (11-06 pair), 0.77 / 0.76 / 0.74 (11-05 15:20 vs 13:17 / 15:29 / 16:04), 0.88 (13:17 vs 15:29) (`images_pairs.csv`, `3_bands.png`).
- **What the subtraction shows** (`2_differences_*.png`): long bright fibres of 11-05 (top centre, centre) are weaker on 11-06; a new cluster of small round bright spots appears in the upper right; the large landmark
  blob at the right looks bigger; many single spots are lost and others gained. That is the picture of a different focal plane (axial shift of a few um) with the vessel pattern unchanged. (Visual reading, not measured; there is no z-stack.)
- **The field moves inside 13:17** (`4_inside_recordings.png`, `windows_similarity.csv`; 5-min window images, even/odd reliability 1.00): fine-band similarity to 11-06 16:04 rises from 0.01 (first 10 min) to 0.52 (last window),
  similarity to 11-05 15:20 stays 0.64-0.74 and falls to 0.52 in the last 15 min. 15:29-16:04 are stable (0.85-0.99 to 16:04). On 11-05 the windows sit at 0.84-0.99 to the reference.
- **But the image change does not track the loss of sharing.** In 13:17 fibre-fibre correlation is 0.017-0.043 in every 10-min block (no trend) while the fine-band similarity to the afternoon pattern goes 0.01 -> 0.52.
  October recordings are completely different fields (image similarity to 11-05 15:20 0.39-0.51, `fov_similarity.csv`) and still share 0.31-0.77 (database `roi_corr`); 11-09 15:06 (similarity 0.68) shares 0.28.
  A different field alone does not remove the sharing. Which layer the plane is in on 11-06 (whether it leaves the layer with LC fibres) cannot be decided from the images.

## Reading
Two things are different on 11-06 and cannot be separated with the data at hand: the mouse never rested (the best-supported link to the missing sharing, across 22 recordings) and the imaged plane differs from 11-05 and drifts during 13:17.
Segmentation fragmentation, photon noise and bleaching do not explain it. A z-stack at the start of a session (or a second channel) would decide the plane question.
