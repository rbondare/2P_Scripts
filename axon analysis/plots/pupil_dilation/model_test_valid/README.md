# Pupil model test: can dilations be pooled?

Recordings marked pool = yes in the database (notes.csv): 11 recordings analysed, 9 count (>= 5 clean min, >= 30 dilations, full-model R2 >= 0.05 and above other recordings).

Rules and definitions: `pupil_dilation/pupil_models.py`.

**No recording of RB23 counts**: the verdicts below rest on the other mice only, and "split", which needs all three, could not have been reached.

## Which pupil signal predicts the axons? (recordings that count, median R2 per mouse)

| mouse | recordings | size | rate of change | dilation only | size+dil | full | size beats rate | size beats dilation only | size+dil beats size | axons ahead of pupil size (s) |
|---|---|---|---|---|---|---|---|---|---|---|
| RB22 | 1 | 0.272 | 0.160 | 0.106 | 0.288 | 0.290 | 1 of 1 | 1 of 1 | 1 of 1 | 0.6 |
| RB23 | 0 | - | - | - | - | - | - | - | - | - |
| RB24 | 8 | 0.385 | 0.154 | 0.095 | 0.409 | 0.428 | 8 of 8 | 8 of 8 | 7 of 8 | 0.6 |
| all | 9 | 0.350 | 0.160 | 0.096 | 0.393 | 0.426 | 9 of 9 | 9 of 9 | 8 of 9 | 0.6 |

## Every recording

| recording | counts | clean min | dilations | R2 size | R2 rate | R2 dilation only | R2 size+dil | R2 full | start-size gain (p) | duration gain (p) |
|---|---|---|---|---|---|---|---|---|---|---|
| RB22_261023_1314 | yes | 27 | 208 | 0.272 | 0.160 | 0.106 | 0.288 | 0.290 | -1.7 % (0.373) | -1.7 % (0.477) |
| RB23_261027_1423 | no: under 5 clean min | 3 | 37 | 0.436 | 0.054 | 0.046 | 0.343 | 0.487 | -18.6 % (0.657) | -8.7 % (0.571) |
| RB24_261021_1630 | yes | 7 | 48 | 0.588 | 0.365 | 0.270 | 0.736 | 0.758 | -0.3 % (0.054) | -4.2 % (0.970) |
| RB24_261023_1538 | yes | 17 | 152 | 0.420 | 0.299 | 0.233 | 0.529 | 0.467 | +1.2 % (0.032) | -1.3 % (0.497) |
| RB24_261027_1456 | no: under 5 clean min | 4 | 87 | 0.305 | 0.219 | 0.158 | 0.429 | 0.418 | -3.0 % (0.088) | -3.4 % (0.513) |
| RB24_261029_1752 | yes | 14 | 179 | 0.458 | 0.168 | 0.009 | 0.485 | 0.488 | -4.5 % (0.661) | -1.9 % (0.623) |
| RB24_261030_1744 | yes | 22 | 287 | 0.319 | 0.222 | 0.096 | 0.393 | 0.426 | -4.3 % (0.643) | +6.5 % (0.006) |
| RB24_261104_1540 | yes | 28 | 299 | 0.350 | 0.114 | 0.038 | 0.371 | 0.373 | -1.9 % (0.361) | +0.3 % (0.214) |
| RB24_261105_1423 | yes | 33 | 242 | 0.245 | 0.108 | 0.095 | 0.266 | 0.256 | -1.5 % (0.297) | -3.9 % (0.786) |
| RB24_261105_1520 | yes | 14 | 150 | 0.165 | 0.140 | 0.000 | 0.188 | 0.176 | -25.0 % (0.876) | +1.9 % (0.118) |
| RB24_261105_1549 | yes | 13 | 124 | 0.442 | 0.044 | 0.110 | 0.425 | 0.431 | +1.6 % (0.082) | -2.5 % (0.850) |

## Verdict per split

| split | recordings | median gain RB22 / RB23 / RB24 | recordings with gain >= 10 % | recordings above chance (binomial p) | detection of a 10 % gain | verdict |
|---|---|---|---|---|---|---|
| start size | 9 | -1.7 % / - / -1.7 % | 0 | 1 (0.370) | 83 % | pool |
| duration | 9 | -1.7 % / - / -1.6 % | 0 | 1 (0.370) | 88 % | pool |

Detection of a 10 % gain per recording: start size: RB22_261023_1314 87 %, RB24_261021_1630 82 %, RB24_261023_1538 92 %, RB24_261029_1752 77 %, RB24_261030_1744 91 %, RB24_261104_1540 82 %, RB24_261105_1423 83 %, RB24_261105_1520 53 %, RB24_261105_1549 95 % | duration: RB22_261023_1314 92 %, RB24_261021_1630 84 %, RB24_261023_1538 99 %, RB24_261029_1752 68 %, RB24_261030_1744 87 %, RB24_261104_1540 94 %, RB24_261105_1423 87 %, RB24_261105_1520 39 %, RB24_261105_1549 49 %

## Same tests under other settings and controls (recordings that count)

| setting | median R2 size / rate | size beats rate | start size: gain >= 10 % | start size: above chance | duration: gain >= 10 % | duration: above chance |
|---|---|---|---|---|---|---|
| **agreed settings** | 0.35 / 0.16 | 9 of 9 | 0 of 9 | 1 of 9 | 0 of 9 | 1 of 9 |
| pupil from 5 s before the axons | 0.37 / 0.14 | 9 of 9 | - | - | - | - |
| no high-pass | -0.04 / 0.08 | 0 of 9 | 1 of 7 | 2 of 7 | 0 of 7 | 0 of 7 |
| 30 s high-pass | 0.30 / 0.20 | 9 of 9 | 1 of 9 | 3 of 9 | 0 of 9 | 3 of 9 |
| brain shift added | 0.35 / 0.16 | 9 of 9 | 0 of 9 | 1 of 9 | 0 of 9 | 2 of 9 |
| rejected ROIs as signal | 0.04 / 0.04 | 6 of 9 | 1 of 5 | 3 of 5 | 0 of 5 | 1 of 5 |
| dilations of at least 3 % rise | - | - | - | - | 0 of 9 | 2 of 9 |
| dilations of at least 10 % rise | - | - | - | - | 0 of 9 | 3 of 9 |

Split columns count only recordings whose one-rule model reaches R2 0.05 under that setting.

## How to read the pages

- **R2** = share of the axon signal's variation predicted in data the model was not fitted to. 0 = nothing, 1 = everything.
- **Step 1** compares one pupil value each (its lag and smoothing chosen on training data) with the full model (all lags).
- **Step 2** gain = how much better the model with one dilation response per class predicts than the model with one response for all dilations.
  Negative gains are normal when there is no difference (the extra settings cost a little on unseen data). The grey histogram shows the gains to expect if one rule were true.
- **Step 3** coherence = how tightly axons and pupil move together at each timescale; phase = by how much of a cycle the axons lead
  (near 0 = follow size, near 90 or more = follow change; compare with the grey lines of the summary figure).
- **Step 4** = a known difference is added to simulated data: how often the step-2 test finds it (x2 = one class drives twice as much axon activity per unit of pupil rise).

## Changes from the agreed plan (the first six were made before any real split result was looked at)

- The comparison model also gets one response for all detected dilations, so the gain measures differences between classes only.
- Each class gets its own presence, rise-since-start and rate response (1 s steps), not just a rate filter: the axons turned out to follow pupil size.
- Single-value predictors choose smoothing as well as lag (the rate of change of single 0.2 s samples is noisy).
- The high-pass baseline is computed from spontaneous samples only.
- Chance level of step 2: simulations of the one-rule model instead of shifted class labels (shifted labels gave 10-16 % false alarms in synthetic data; the simulations give 3-7 %, mean 4 %).
- Step 3: coherence in narrow sub-bands (a full spectrum needs longer uninterrupted stretches than the spontaneous periods give).
- After the pilot: if even the largest injected difference gives under 10 % gain, its detection share counts as a lower bound for 10 % (before, it was left out).
- After the results of the curated recordings: added the check with the pupil from 5 s before the axons (the best lag of the rate of change sat at the 1 s edge of the window).
