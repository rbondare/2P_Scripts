# LC axons in the SC: follow-up analyses (2026-11-20)

Code: `axon analysis/lc_in_sc/` (`make_all.py` rebuilds; each `lc_*.py` caches per session in `plots/lc_in_sc/cache`). Reuses the dF/F recipe, 0.2 s grid, event definitions and matched-behaviour engine of
`cross_session/`, `paper_figures/`, `recording_figures/`. Regime: clean = recordings up to 2026-11-05 (pooled, animal-clustered bootstrap, unflagged only); 11-06 and later and flagged recordings are drawn hollow and never pooled
(the 11-06 question is left to the experimenter). Only 3 mice: every pooled number describes these 3 mice.

| figure | question | file |
|---|---|---|
| A | is the shared / stimulus-locked axon signal calcium (screen light, neuropil subtraction, non-axon common mode)? | `A_reference_checks.png` |
| B | visual responses: habituation, what is left after the spontaneous movement relation, latency, expanding vs receding loom | `B_stimulus_responses.png` |
| C | saccade-like eye movements: axon activity beyond the accompanying behaviour | `C_saccades.png` |
| D | heterogeneity: independent units, number of shared signals, does an axon keep its coupling across sessions | `D_axon_heterogeneity.png` |

## A  Reference-channel substitutes (no activity-independent channel was recorded)
* **Screen light**: flash response in absolute counts (F - 0.5 Fneu, 30 Hz). Signal-like ROIs +6.5 counts (F ~ 35, ~ +19 % dF/F) in RB24 10-21 1630; their neuropil annulus +0.9, dimmest third of the rejected ROIs +0.4, brightest third +3 (contains unaccepted axon fragments).
  Ratio to the signal-like ROIs over recordings with a clear response (> 1.5 counts): flash annulus 0.03 (0.00-0.05, n = 4), dim rejected 0.02, bright rejected 0.19; expanding loom annulus 0.06 (n = 8), dim rejected 0.04, bright rejected 0.27.
  An additive light leak would give ~ 1 in every group; the response is proportional to the indicator. The first two frames (33 ms) show a step of <= ~ 1 count in all groups (3 % of F), the ROI response builds over 70-200 ms (GCaMP kinetics).
* **Neuropil coefficient** (c = 0 .. 1): the sign of r(face) of an accepted ROI changed between c = 0 and c = 1 in a median 1.2 % (max 7.9 %) of ROIs per recording; the ROIs that are anti-coupled at c = 0.5 stay so at every c (1540: 12 ROIs). The neuropil annulus itself is coupled to face motion less than the ROI (median r 0.09 vs 0.32).
* **Non-axon pixels**: rejected suite2p ROIs couple with face motion at median r ~ 0.0-0.1 (two recordings 0.23 / 0.28) vs 0.2-0.6 for the signal-like ROIs: hemodynamic absorption / motion common-mode does not dominate.
* Not excluded: lateral motion is checked per analysis (see C), axial motion is not measured, no GFP-only / tdTomato control animal exists.

## B  Visual responses
* **No habituation within a block** (flash; rho of response vs position in block, pooled over 8 recordings): axon -0.12, face motion -0.07, pupil reflex +0.15. With ~ 16 flashes per block, 2-3 blocks, only a large effect would be seen.
* **Trials lie on the spontaneous relation**: per-trial axon response vs evoked face motion for flash / expanding-loom trials falls on the same curve as spontaneous windows (RB24 1630). Residual after the spontaneous regression on evoked face motion, whisking and brain shift
  (pooled, dF/F): flash +0.042 [0.003, 0.098] (10 recordings, 3 animals), expanding loom +0.024 [-0.002, 0.065] (7), receding loom +0.009 [-0.001, 0.023] (5). Raw means are 0.1-0.22 in the RB24 flash recordings: most of it is the accompanying movement, a small flash-specific part remains (RB24 1630 +0.14, 1549 +0.17, 1538 +0.07; RB23 +0.03; RB22 ~ 0).
* **Latency** (25 % of peak, 30 Hz): axon onset is after face / whisking onset in 16 of 22 comparisons, median +0.04 s. No sign that axons lead the movement; GCaMP kinetics alone could explain a delay of this size, so simultaneous drive is not excluded.
* **Expanding vs receding**: behaviour-matched difference -0.002 [-0.038, 0.040] (4 pooled recordings): no shape specificity (matched flash +0.01, expanding +0.037, receding +0.034).
* Flagged earlier idea dropped: comparing "quiet" trials with quiet pseudo-onsets is biased (conditioning on behaviour <= median selects falling-behaviour windows in the null); replaced by the regression residual.

## C  Saccade-like eye movements (behaviour-matched; `lc_saccade.py`)
Saccade = eye displacement > 4 deg in 100 ms (detection-limited, 100-1300 per recording). Every saccade window (0-1.6 s after onset) is paired with control windows of the same recording that have the same face motion, whisking, ball speed and
pre-window pupil state and contain no saccade / stimulus (Hungarian matching, caliper 0.5 SD; null = all events circularly shifted; effect in SD of the axon mean).
* **Default matching**: +0.227 SD [0.133, 0.329] (21 clean unflagged recordings, 3 animals), positive in 20 of 21; 78 % of the saccades find a match. The window BEFORE the saccade is also elevated (+0.153 [0.080, 0.232], 19 / 21), post - pre = +0.074 [0.037, 0.108]:
  most of it is a state around the saccade, a smaller part follows it.
* **Stricter matching**: also matching the pupil inside the window and within-window dynamics: +0.187 [0.082, 0.316] (18 / 21, 64 % matched). **Brain shift is larger in saccade windows than in controls** in about two thirds of the recordings (0.1-0.77 SD of the shift,
  `lc_saccade_shift.py`; RB24 1630 +0.77, 1549 +0.65, RB23 1747 +0.69, none in 1540 / 1506 / 1520); matching on the shift as well: +0.167 [0.097, 0.237] (18 / 21, 61 % matched), window before +0.084 [0.016, 0.148]: the part that survives is mostly AFTER the saccade.
* **By type**: small and large saccades, both horizontal directions, give the same effect (0.20-0.25); saccades during quiet face / whisking (below the session median) +0.121 [-0.019, 0.269] (14 / 19 positive, few events, not distinguishable from 0 nor from the other strata).
* Reading: LC axon activity in the SC is higher around saccades than the measured behaviour and brain motion predict, with a post-saccadic component that survives all the controls tried. Not excluded: unmeasured arousal (e.g. head / body movement not in the face-pad ROI), axial motion,
  eye-tracking errors that correlate with pupil size. Needs saccade detection that is independent of pupil size (eye-camera corneal reflex or a second tracker) before it is called a saccade signal.

## D  Heterogeneity
* **Independent units** (axon_groups, residual correlation after PC1, footprints <= 5 um): accepted ROIs -> units, median ratio 0.52 over 17 recordings. The ratio depends on ROI density: recordings with >= 50 accepted ROIs (56-122 ROIs) give 14-31 units (1423 63 -> 20, 1520 85 -> 25, 1540 122 -> 31, 1651 103 -> 31),
  recordings with ~ 11 ROIs give ~ 11 units (little redundancy to remove): the number of non-redundant signal sources per field of view seems to saturate at ~ 20-30. A unit is a co-active set, not proven to be one neuron.
* **Shared signals** (axon_factors, cross-validated factor analysis, k*): 1-6 per recording; factor 1 carries 22-72 % of the variance (1630 72 %, RB24 Oct/Nov 29-69 %); RB22 / RB23 with weaker behaviour tracking have k* = 1-6 without a state factor.
  1423 and 1520 (same field of view) replicate their first two loading subspaces (cosine 0.98, 0.94) but not the third (nuisance-like).
* **Does an axon keep its coupling?** (RB24, 11-04 / 11-05, 10 recording pairs, 15-33 shared signal-like axons per pair, master axon ids from fov_matching): Spearman rho across axons of r(face) 0.53 (0.30-0.81) for the same axon vs 0.29 for the nearest different axon;
  r(whisking) 0.54 vs 0.27; r(pupil) 0.47 vs 0.34; 7 / 10 pairs significant against an identity shuffle. Controlling ROI signal-to-noise (V3 slow-variance ratio) and brightness of both ROIs: 0.54 / 0.56 / 0.48, i.e. it is not a signal-quality effect.
  The pupil-minus-face preference (0.21 vs 0.16; 2 / 10 significant) and the face-bout response amplitude (0.12 vs 0.16) are NOT stable. Axons in the weakest third of r(face) in one session have median r 0.43 in the other, the strongest third 0.58.
* No signal-like axon is anti-coupled in the shared set, so persistence of anti-coupling could not be tested (the anti-coupled ROIs of 1540 are noise-like / weak; 1630 ROI 20 is a single, unreplicated example).

## Not done
* **Reward without licking**: all trials of the RB22 / RB23 level-1 sessions (1539, 1714, 1546) get the pump at the square onset regardless of licking (rew_kind 1 on every trial), and in RB24 adaptive sessions the free pumps are the level-2 trials (7-10 per session); this is predictable reward, not an unexpected-reward test.
  Whether level-2 trials can be told apart from level-3 trials by the mouse is a rig fact that is not settled by the data.
* 11-06 regime: left to the experimenter.
