# Lick-class analysis: which recordings to include

Include / exclude recommendation for the lick-class analysis, from the data of each recording (rules fixed here, written to SELECTION.md).

```
SESSION GATES (fail -> the recording is excluded for every class)
  G1 lick clock      jaw motion triggered on ALL lick bouts must rise by >= 0.3 SD above its own baseline within -0.2 .. +0.6 s of the bout onset (the lick times on the 2P clock are right)
  G2 rig lick count  the rig's own lick count per wait segment equals the log within +-1 lick in >= 90 % of the segments (Task.check_segments; also tests the segment boundaries / clock)
  G3 recording       no EXCL flag of rb24_recordings/flags.py (short, partial, interrupted, < 3 signal-like ROIs, ROIs unusable ...) and >= 5 signal-like ROIs
CLASS GATES (per recording and class)
  >= 15 events, and the movement-matched estimate exists with >= 30 % of the events matched (else the class has raw numbers only)
REGIME (not a gate; averaging is only recommended inside one regime)
  A 'coupled'   axon mean vs face motion peak r >= 0.4 AND face-motion range (5-95 % span of log ME) >= 1.0    (the regime of every RB24 recording up to 11-05)
  B 'low range' otherwise
CAVEATS (recording kept, but said on its page)  lick clock from face motion (precision ~0.2 s: first-lick latencies and the hit window edge are blurred), stopped early / partial, level-3 misses carry no pump
VERDICT  include = gates pass and regime A, no caveat; include with caveat = gates pass but regime B or a caveat; exclude = a session gate failed.
```

## Per recording

**RB22_261028_1539** - EXCLUDE (lick data)
- G1 lick data invalid: lick sensor stuck: every inter-lick interval of the log is exactly 101 ms (205 "licks" per trial, 16,764 in the session, 1 bout) - a constantly HIGH line sampled every 101 ms, no licking information; lick times cannot be placed on the 2P clock
- G2 rig lick count: only 9% of the wait segments within +-1 lick (needs >= 90%)
- caveat: lick clock from face motion (precision ~0.2 s)
- caveat: misses still get the pump (free reward)
- classes recommended: none

**RB23_261028_1714** - CAVEAT (regime B, face clock)
- regime B (low range): axon-face r 0.28, face range 0.68 - average only with other regime-B recordings
- caveat: lick clock from face motion (precision ~0.2 s)
- caveat: misses still get the pump (free reward)
- classes recommended: hit_on, hit_lick, miss_on

**RB23_261029_1704** - EXCLUDE (few ROIs / quality)
- G3 recording: only 3 signal-like ROIs (needs >= 5)
- regime B (low range): axon-face r 0.31, face range 0.73 - average only with other regime-B recordings
- caveat: lick clock from face motion (precision ~0.2 s)
- caveat: misses still get the pump (free reward)
- classes recommended: none

**RB23_261030_1546** - EXCLUDE (few ROIs / quality)
- G3 recording: only 3 signal-like ROIs (needs >= 5)
- regime B (low range): axon-face r 0.30, face range 0.59 - average only with other regime-B recordings
- caveat: misses still get the pump (free reward)
- classes recommended: none

**RB23_261112_1746** - CAVEAT (regime B, partial)
- regime B (low range): axon-face r 0.41, face range 0.54 - average only with other regime-B recordings
- caveat: partial recording (only the valid first part is analysed)
- caveat: misses still get the pump (free reward)
- classes recommended: hit_on, hit_lick, miss_on

**RB24_261029_1752** - INCLUDE (regime A)
- caveat: misses still get the pump (free reward)
- classes recommended: spont, grey, hit_on, hit_lick, miss_on

**RB24_261030_1744** - INCLUDE (regime A)
- caveat: misses still get the pump (free reward)
- classes recommended: spont, grey, hit_on, hit_lick, miss_on

**RB24_261104_1540** - INCLUDE (regime A)
- caveat: misses still get the pump (free reward)
- classes recommended: spont, grey, hit_on, hit_lick, miss_on

**RB24_261105_1423** - INCLUDE (regime A)
- caveat: misses get no pump (level 3)
- classes recommended: spont, grey, hit_on, hit_lick, miss_on

**RB24_261105_1520** - INCLUDE (regime A)
- caveat: misses get no pump (level 3)
- classes recommended: spont, hit_on, hit_lick

**RB24_261106_1317** - CAVEAT (regime B)
- regime B (low range): axon-face r 0.20, face range 0.45 - average only with other regime-B recordings
- caveat: misses get no pump (level 3)
- classes recommended: spont, hit_on, hit_lick, miss_on

**RB24_261109_1506** - CAVEAT (regime B)
- regime B (low range): axon-face r 0.23, face range 0.57 - average only with other regime-B recordings
- caveat: misses still get the pump (free reward)
- classes recommended: spont, grey, hit_on, hit_lick, miss_on

**RB24_261111_1452** - CAVEAT (regime B, cut short)
- regime B (low range): axon-face r -0.05, face range 0.41 - average only with other regime-B recordings
- caveat: task stopped early
- caveat: misses get no pump (level 3)
- classes recommended: spont, grey, hit_on, hit_lick, miss_on

**RB24_261111_1626** - CAVEAT (regime B)
- regime B (low range): axon-face r -0.15, face range 0.51 - average only with other regime-B recordings
- caveat: misses get no pump (level 3)
- classes recommended: spont, hit_on, hit_lick, miss_on

## Heterogeneity among recommended recordings (fixed-effect Q on the 0-3 s effect; SE = null SD for matched, SEM for raw)

| class | estimate | recordings | k | Q p | I2 |
|---|---|---|---|---|---|
| grey | matched (A) | RB24_261029_1752, RB24_261030_1744, RB24_261104_1540, RB24_261105_1423 | 4 | 0.358 | 7% |
| grey | matched (all) | RB24_261029_1752, RB24_261030_1744, RB24_261104_1540, RB24_261105_1423, RB24_261109_1506, RB24_261111_1452 | 6 | 0.659 | 0% |
| grey | raw (A) | RB24_261029_1752, RB24_261030_1744, RB24_261104_1540, RB24_261105_1423 | 4 | 0.000 | 86% |
| grey | raw (all) | RB24_261029_1752, RB24_261030_1744, RB24_261104_1540, RB24_261105_1423, RB24_261109_1506, RB24_261111_1452 | 6 | 0.000 | 81% |
| hit_lick | matched (A) | RB24_261029_1752, RB24_261030_1744, RB24_261104_1540, RB24_261105_1423, RB24_261105_1520 | 5 | 0.271 | 23% |
| hit_lick | matched (all) | RB23_261028_1714, RB23_261112_1746, RB24_261029_1752, RB24_261030_1744, RB24_261104_1540, RB24_261105_1423, RB24_261105_1520, RB24_261106_1317, RB24_261109_1506, RB24_261111_1452, RB24_261111_1626 | 11 | 0.625 | 0% |
| hit_lick | raw (A) | RB24_261029_1752, RB24_261030_1744, RB24_261104_1540, RB24_261105_1423, RB24_261105_1520 | 5 | 0.000 | 83% |
| hit_lick | raw (all) | RB23_261028_1714, RB23_261112_1746, RB24_261029_1752, RB24_261030_1744, RB24_261104_1540, RB24_261105_1423, RB24_261105_1520, RB24_261106_1317, RB24_261109_1506, RB24_261111_1452, RB24_261111_1626 | 11 | 0.000 | 80% |
| hit_on | matched (A) | RB24_261029_1752, RB24_261030_1744, RB24_261104_1540, RB24_261105_1423, RB24_261105_1520 | 5 | 0.276 | 22% |
| hit_on | matched (all) | RB23_261028_1714, RB23_261112_1746, RB24_261029_1752, RB24_261030_1744, RB24_261104_1540, RB24_261105_1423, RB24_261105_1520, RB24_261106_1317, RB24_261109_1506, RB24_261111_1452, RB24_261111_1626 | 11 | 0.411 | 3% |
| hit_on | raw (A) | RB24_261029_1752, RB24_261030_1744, RB24_261104_1540, RB24_261105_1423, RB24_261105_1520 | 5 | 0.084 | 51% |
| hit_on | raw (all) | RB23_261028_1714, RB23_261112_1746, RB24_261029_1752, RB24_261030_1744, RB24_261104_1540, RB24_261105_1423, RB24_261105_1520, RB24_261106_1317, RB24_261109_1506, RB24_261111_1452, RB24_261111_1626 | 11 | 0.001 | 67% |
| miss_on | matched (A) | RB24_261029_1752, RB24_261030_1744, RB24_261104_1540, RB24_261105_1423 | 4 | 0.020 | 69% |
| miss_on | matched (all) | RB23_261028_1714, RB23_261112_1746, RB24_261029_1752, RB24_261030_1744, RB24_261104_1540, RB24_261105_1423, RB24_261106_1317, RB24_261109_1506, RB24_261111_1452, RB24_261111_1626 | 10 | 0.001 | 69% |
| miss_on | raw (A) | RB24_261029_1752, RB24_261030_1744, RB24_261104_1540, RB24_261105_1423 | 4 | 0.685 | 0% |
| miss_on | raw (all) | RB23_261028_1714, RB23_261112_1746, RB24_261029_1752, RB24_261030_1744, RB24_261104_1540, RB24_261105_1423, RB24_261106_1317, RB24_261109_1506, RB24_261111_1452, RB24_261111_1626 | 10 | 0.005 | 62% |
| spont | matched (A) | RB24_261029_1752, RB24_261030_1744, RB24_261104_1540, RB24_261105_1423, RB24_261105_1520 | 5 | 0.041 | 60% |
| spont | matched (all) | RB24_261029_1752, RB24_261030_1744, RB24_261104_1540, RB24_261105_1423, RB24_261105_1520, RB24_261106_1317, RB24_261109_1506, RB24_261111_1452, RB24_261111_1626 | 9 | 0.076 | 44% |
| spont | raw (A) | RB24_261029_1752, RB24_261030_1744, RB24_261104_1540, RB24_261105_1423, RB24_261105_1520 | 5 | 0.188 | 35% |
| spont | raw (all) | RB24_261029_1752, RB24_261030_1744, RB24_261104_1540, RB24_261105_1423, RB24_261105_1520, RB24_261106_1317, RB24_261109_1506, RB24_261111_1452, RB24_261111_1626 | 9 | 0.005 | 64% |
