# RB24 recordings - automatic flags

SEV: EXCL = probably should not enter an average, WARN = caveat, INFO = fact. Thresholds: `flags.py` (T).

## lick task (spout)

**RB24 10-29 1752** (mpeg4, 50 min, 12 ROIs / 8 signal-like) - suggestion: **caveats**
- WARN: projector red-frame sync missing in 1 of 1 blocks: stimulus times from the PC clock (possible offset of the event-locked averages)
- INFO: ball not used (coverage 3%, running 0% of covered time)
- INFO: no frames.csv: dropped camera frames cannot be excluded (0 stalls in every session that has one, except 2026-11-12)

**RB24 10-30 1744** (h264, 41 min, 11 ROIs / 8 signal-like) - suggestion: **ok**
- INFO: H.264 video: whisking index recalibrated per codec (2026-11-10), ON/OFF threshold conservative; absolute whisking not comparable with MPEG-4

**RB24 11-04 1540** (h264, 47 min, 122 ROIs / 65 signal-like) - suggestion: **ok**
- INFO: H.264 video: whisking index recalibrated per codec (2026-11-10), ON/OFF threshold conservative; absolute whisking not comparable with MPEG-4

**RB24 11-05 1423** (h264, 53 min, 63 ROIs / 47 signal-like) - suggestion: **ok**
- INFO: H.264 video: whisking index recalibrated per codec (2026-11-10), ON/OFF threshold conservative; absolute whisking not comparable with MPEG-4

**RB24 11-05 1520** (h264, 23 min, 85 ROIs / 44 signal-like) - suggestion: **caveats**
- WARN: a default-iscell backup exists (iscell_newrun_default_20261106.npy): confirm the aggregated ROIs are the curated set
- INFO: H.264 video: whisking index recalibrated per codec (2026-11-10), ON/OFF threshold conservative; absolute whisking not comparable with MPEG-4

**RB24 11-06 1317** (h264, 102 min, 135 ROIs / 34 signal-like) - suggestion: **caveats**
- WARN: flagged earlier (not pooled in the summary figures): 11-06: very little behavioural range, ball reads running 82%
- WARN: face and whisking channels disagree (r 0.36): one of the video measures is unreliable
- WARN: little behavioural range: 5-95% span of log face motion 0.45 (< 1.0; recordings up to 11-05: 1.2-2.2)
- WARN: ball reads running 82% of the time (implausible; little behavioural range or sensor artefact)
- INFO: whisking ON 98% of the time: use the continuous index, not ON/OFF
- INFO: H.264 video: whisking index recalibrated per codec (2026-11-10), ON/OFF threshold conservative; absolute whisking not comparable with MPEG-4
- INFO: ball not used (coverage 100%, running 82% of covered time)

**RB24 11-09 1506** (h264, 93 min, 107 ROIs / 52 signal-like) - suggestion: **caveats**
- WARN: little behavioural range: 5-95% span of log face motion 0.57 (< 1.0; recordings up to 11-05: 1.2-2.2)
- INFO: stimulus log: lick log has 119 trial columns for 120 trials
- INFO: H.264 video: whisking index recalibrated per codec (2026-11-10), ON/OFF threshold conservative; absolute whisking not comparable with MPEG-4

**RB24 11-11 1452** (h264, 89 min, 111 ROIs / 27 signal-like) - suggestion: **caveats**
- WARN: 32% of the accepted ROIs are neuropil-limited (Fc <= 0 in > 1% of frames)
- WARN: face and whisking channels disagree (r 0.45): one of the video measures is unreliable
- WARN: little behavioural range: 5-95% span of log face motion 0.41 (< 1.0; recordings up to 11-05: 1.2-2.2)
- WARN: task stopped after 69 of 120 planned trials (lickData has 69 trial columns); lick / pump-locked panels not built (task script needs >= 3 complete subsessions)
- WARN: ball reads running 71% of the time (implausible; little behavioural range or sensor artefact)
- WARN: outlier within task: share of ROIs coupled to face (+) 0.00 vs group median 0.88 (robust z -12.3)
- INFO: whisking ON 99% of the time: use the continuous index, not ON/OFF
- INFO: H.264 video: whisking index recalibrated per codec (2026-11-10), ON/OFF threshold conservative; absolute whisking not comparable with MPEG-4
- INFO: ball not used (coverage 100%, running 71% of covered time)

**RB24 11-11 1626** (h264, 46 min, 111 ROIs / 35 signal-like) - suggestion: **caveats**
- WARN: little behavioural range: 5-95% span of log face motion 0.51 (< 1.0; recordings up to 11-05: 1.2-2.2)
- WARN: ball reads running 71% of the time (implausible; little behavioural range or sensor artefact)
- WARN: outlier within task: share of ROIs coupled to face (+) 0.00 vs group median 0.88 (robust z -12.3)
- INFO: whisking ON 97% of the time: use the continuous index, not ON/OFF
- INFO: H.264 video: whisking index recalibrated per codec (2026-11-10), ON/OFF threshold conservative; absolute whisking not comparable with MPEG-4
- INFO: ball not used (coverage 100%, running 71% of covered time)

## passive square (no spout)

**RB24 10-27 1456** (mpeg4, 22 min, 11 ROIs / 10 signal-like) - suggestion: **caveats**
- WARN: projector red-frame sync missing in 1 of 1 blocks: stimulus times from the PC clock (possible offset of the event-locked averages)
- INFO: ball not used (coverage 1%, running 1% of covered time)
- INFO: no frames.csv: dropped camera frames cannot be excluded (0 stalls in every session that has one, except 2026-11-12)

**RB24 11-04 1651** (h264, 14 min, 103 ROIs / 50 signal-like) - suggestion: **caveats**
- WARN: outlier within passive: SD of the axon mean 0.47 vs group median 0.11 (robust z +10.3)
- INFO: H.264 video: whisking index recalibrated per codec (2026-11-10), ON/OFF threshold conservative; absolute whisking not comparable with MPEG-4

**RB24 11-06 1529** (h264, 21 min, 144 ROIs / 49 signal-like) - suggestion: **caveats**
- WARN: flagged earlier (not pooled in the summary figures): 11-06: very little behavioural range, ball reads running 79%
- WARN: face motion and pupil anti-correlated (r -0.06): atypical, check the video
- WARN: little behavioural range: 5-95% span of log face motion 0.47 (< 1.0; recordings up to 11-05: 1.2-2.2)
- WARN: ball reads running 79% of the time (implausible; little behavioural range or sensor artefact)
- WARN: projector red-frame sync missing in 1 of 1 blocks: stimulus times from the PC clock (possible offset of the event-locked averages)
- INFO: whisking ON 96% of the time: use the continuous index, not ON/OFF
- INFO: H.264 video: whisking index recalibrated per codec (2026-11-10), ON/OFF threshold conservative; absolute whisking not comparable with MPEG-4
- INFO: ball not used (coverage 100%, running 79% of covered time)

**RB24 11-12 1408** (h264, 23 min, 176 ROIs / 35 signal-like) - suggestion: **exclude?**
- EXCL: partial recording: only 22.8 of 41.4 min usable (data end / water ran out); trials after the cut have no signal
- WARN: face and whisking channels disagree (r 0.30): one of the video measures is unreliable
- WARN: little behavioural range: 5-95% span of log face motion 0.33 (< 1.0; recordings up to 11-05: 1.2-2.2)
- WARN: ball reads running 78% of the time (implausible; little behavioural range or sensor artefact)
- WARN: projector red-frame sync missing in 1 of 1 blocks: stimulus times from the PC clock (possible offset of the event-locked averages)
- WARN: camera dropped 11.2% of the frames (13895); video timing re-matched from the camera ticks at aggregation (aggregated 2026-11-19)
- INFO: user: water in the objective ran out around trial 50; only the first 23 min of the session are imaged
- INFO: H.264 video: whisking index recalibrated per codec (2026-11-10), ON/OFF threshold conservative; absolute whisking not comparable with MPEG-4
- INFO: ball not used (coverage 100%, running 78% of covered time)

## open-loop visual

**RB24 10-21 1630** (mpeg4, 34 min, 27 ROIs / 20 signal-like) - suggestion: **ok**
- INFO: ball not used (coverage 5%, running 1% of covered time)
- INFO: no frames.csv: dropped camera frames cannot be excluded (0 stalls in every session that has one, except 2026-11-12)

**RB24 10-23 1527** (mpeg4, 6 min, 27 ROIs / 22 signal-like) - suggestion: **exclude?**
- EXCL: 9 of 10 stimulus blocks interrupted
- EXCL: short recording (6.1 min): circular-shift null has few independent lags, few stimulus trials
- WARN: flagged earlier (not pooled in the summary figures): interrupted, 6 min: circular null has few independent lags
- WARN: projector red-frame sync missing in 8 of 10 blocks: stimulus times from the PC clock (possible offset of the event-locked averages)
- INFO: ball not used (coverage 7%, running 0% of covered time)
- INFO: no frames.csv: dropped camera frames cannot be excluded (0 stalls in every session that has one, except 2026-11-12)

**RB24 10-23 1538** (mpeg4, 51 min, 14 ROIs / 13 signal-like) - suggestion: **caveats**
- WARN: 1 of 9 stimulus blocks interrupted
- INFO: ball not used (coverage 30%, running 15% of covered time)
- INFO: no frames.csv: dropped camera frames cannot be excluded (0 stalls in every session that has one, except 2026-11-12)

**RB24 10-27 1534** (mpeg4, 42 min, 11 ROIs / 8 signal-like) - suggestion: **ok**
- INFO: ball not used (coverage 3%, running 2% of covered time)
- INFO: no frames.csv: dropped camera frames cannot be excluded (0 stalls in every session that has one, except 2026-11-12)

**RB24 11-04 1640** (h264, 7 min, 51 ROIs / 32 signal-like) - suggestion: **exclude?**
- EXCL: short recording (6.9 min): circular-shift null has few independent lags, few stimulus trials
- EXCL: ROIs marked unusable (suite2p defaults, not curated: iscell_suite2p_default.npy)
- WARN: flagged earlier (not pooled in the summary figures): 7 min, 5-plane: circular null has few independent lags, no recorded grey
- INFO: H.264 video: whisking index recalibrated per codec (2026-11-10), ON/OFF threshold conservative; absolute whisking not comparable with MPEG-4

**RB24 11-05 1549** (h264, 21 min, 68 ROIs / 46 signal-like) - suggestion: **ok**
- INFO: H.264 video: whisking index recalibrated per codec (2026-11-10), ON/OFF threshold conservative; absolute whisking not comparable with MPEG-4

**RB24 11-06 1555** (h264, 4 min, 66 ROIs / 40 signal-like) - suggestion: **exclude?**
- EXCL: short recording (4.2 min): circular-shift null has few independent lags, few stimulus trials
- WARN: little behavioural range: 5-95% span of log face motion 0.67 (< 1.0; recordings up to 11-05: 1.2-2.2)
- WARN: outlier within open-loop: peak r with face motion -0.38 vs group median 0.59 (robust z -4.6)
- WARN: outlier within open-loop: peak r with whisking -0.35 vs group median 0.56 (robust z -3.1)
- WARN: outlier within open-loop: median ROI-ROI r 0.22 vs group median 0.63 (robust z -2.8)
- WARN: outlier within open-loop: PC1 variance share 0.44 vs group median 0.68 (robust z -4.3)
- WARN: outlier within open-loop: share of ROIs coupled to face (+) 0.00 vs group median 0.91 (robust z -7.0)
- INFO: H.264 video: whisking index recalibrated per codec (2026-11-10), ON/OFF threshold conservative; absolute whisking not comparable with MPEG-4

**RB24 11-06 1604** (h264, 20 min, 160 ROIs / 55 signal-like) - suggestion: **caveats**
- WARN: flagged earlier (not pooled in the summary figures): 11-06: very little behavioural range, ball reads running 71%
- WARN: little behavioural range: 5-95% span of log face motion 0.51 (< 1.0; recordings up to 11-05: 1.2-2.2)
- WARN: ball reads running 71% of the time (implausible; little behavioural range or sensor artefact)
- WARN: outlier within open-loop: peak r with face motion -0.15 vs group median 0.59 (robust z -3.5)
- WARN: outlier within open-loop: peak r with pupil -0.09 vs group median 0.44 (robust z -3.4)
- WARN: outlier within open-loop: median ROI-ROI r 0.01 vs group median 0.63 (robust z -4.1)
- WARN: outlier within open-loop: PC1 variance share 0.17 vs group median 0.68 (robust z -9.1)
- WARN: outlier within open-loop: share of ROIs coupled to face (+) 0.00 vs group median 0.91 (robust z -7.0)
- INFO: H.264 video: whisking index recalibrated per codec (2026-11-10), ON/OFF threshold conservative; absolute whisking not comparable with MPEG-4
- INFO: ball not used (coverage 93%, running 71% of covered time)
