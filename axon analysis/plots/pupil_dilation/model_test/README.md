# Pupil model test: can dilations be pooled?

**PILOT, no verdict yet**: 3 recordings analysed, 3 count (>= 5 clean min, >= 30 dilations, full-model R2 >= 0.05 and above other recordings).

Rules and definitions: `pupil_dilation/pupil_models.py`.

| recording | counts | clean min | dilations | R2 size | R2 rate | R2 dilation only | R2 size+dil | R2 full | start-size gain (p) | duration gain (p) |
|---|---|---|---|---|---|---|---|---|---|---|
| RB22_261023_1314 | yes | 27 | 208 | 0.272 | 0.160 | 0.106 | 0.288 | 0.290 | -1.7 % (0.373) | -1.7 % (0.477) |
| RB23_261028_1714 | yes | 9 | 113 | 0.032 | 0.060 | 0.055 | 0.097 | 0.061 | -22.9 % (0.828) | -10.3 % (0.633) |
| RB24_261030_1744 | yes | 22 | 287 | 0.319 | 0.222 | 0.096 | 0.393 | 0.426 | -4.3 % (0.643) | +6.5 % (0.006) |

## Verdict per split (shown for the code check only: needs all recordings)

| split | recordings | median gain RB22 / RB23 / RB24 | recordings above chance (binomial p) | detection of a 10 % gain | verdict |
|---|---|---|---|---|---|
| start size | 3 | -1.7 % / -22.9 % / -4.3 % | 0 (1.000) | 87 % | - |
| duration | 3 | -1.7 % / -10.3 % / 6.5 % | 1 (0.143) | 87 % | - |

Detection of a 10 % gain per recording: start size: RB22_261023_1314 87 %, RB23_261028_1714 38 %, RB24_261030_1744 91 % | duration: RB22_261023_1314 92 %, RB23_261028_1714 6 %, RB24_261030_1744 87 %

## How to read the pages

- **R2** = share of the axon signal's variation predicted in data the model was not fitted to. 0 = nothing, 1 = everything.
- **Step 1** compares one pupil value each (its lag and smoothing chosen on training data) with the full model (all lags).
- **Step 2** gain = how much better the model with one dilation response per class predicts than the model with one response for all dilations.
  Negative gains are normal when there is no difference (the extra settings cost a little on unseen data). The grey histogram shows the gains to expect if one rule were true.
- **Step 3** coherence = how tightly axons and pupil move together at each timescale; phase = by how much of a cycle the axons lead
  (near 0 = follow size, near 90 or more = follow change; compare with the grey lines of the summary figure).
- **Step 4** = a known difference is added to simulated data: how often the step-2 test finds it (x2 = one class drives twice as much axon activity per unit of pupil rise).

## Changes from the agreed plan (all but the last made before any real split result was looked at)

- The comparison model also gets one response for all detected dilations, so the gain measures differences between classes only.
- Each class gets its own presence, rise-since-start and rate response (1 s steps), not just a rate filter: the axons turned out to follow pupil size.
- Single-value predictors choose smoothing as well as lag (the rate of change of single 0.2 s samples is noisy).
- The high-pass baseline is computed from spontaneous samples only.
- Chance level of step 2: simulations of the one-rule model instead of shifted class labels (shifted labels gave 10-16 % false alarms in synthetic data; the simulations give 3-7 %, mean 4 %).
- Step 3: coherence in narrow sub-bands (a full spectrum needs longer uninterrupted stretches than the spontaneous periods give).
- After the pilot: if even the largest injected difference gives under 10 % gain, its detection share counts as a lower bound for 10 % (before, it was left out).
