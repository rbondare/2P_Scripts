# One page per usable recording (RB22 / RB23 / RB24), 2026-11-19

Usable = analysed and no EXCL flag (rb24_recordings/flags.py: short, partial, interrupted, < 3 signal-like ROIs, ROIs unusable, no camera behaviour).  CAVEAT / info flags are printed on every page.

## Pages (31)

| recording | group | codec | flags |
|---|---|---|---|
| [RB22_261023_1314](RB22_261023_1314.png) | open-loop visual | mpeg4 | - |
| [RB22_261027_1138](RB22_261027_1138.png) | open-loop visual | mpeg4 | W:interrupted, W:tracking |
| [RB22_261028_1539](RB22_261028_1539.png) | lick task (spout) | mpeg4 | W:red_sync |
| [RB22_261028_1631](RB22_261028_1631.png) | open-loop visual | mpeg4 | - |
| [RB23_261021_1747](RB23_261021_1747.png) | open-loop visual | mpeg4 | W:outlier_peak_r_face, W:outlier_sd_P |
| [RB23_261022_1908](RB23_261022_1908.png) | open-loop visual | mpeg4 | W:interrupted, W:tracking, W:low_range |
| [RB23_261023_1642](RB23_261023_1642.png) | open-loop visual | mpeg4 | W:interrupted, W:tracking, W:low_range, W:outlier_pc1 |
| [RB23_261027_1306](RB23_261027_1306.png) | open-loop visual | mpeg4 | W:prior_flag, W:few_signal, W:tracking, W:low_range |
| [RB23_261027_1423](RB23_261027_1423.png) | passive square (no spout) | mpeg4 | W:low_range, W:red_sync |
| [RB23_261028_1714](RB23_261028_1714.png) | lick task (spout) | mpeg4 | W:few_signal, W:tracking, W:low_range, W:red_sync, W:outlier_pc1 |
| [RB23_261029_1704](RB23_261029_1704.png) | lick task (spout) | mpeg4 | W:prior_flag, W:few_signal, W:tracking, W:tracking_pupil, W:low_range, W:outlier_frac_pos_face |
| [RB23_261030_1546](RB23_261030_1546.png) | lick task (spout) | h264 | W:few_signal, W:tracking, W:tracking_pupil, W:low_range, W:ball_run, W:red_sync |
| [RB23_261112_1746](RB23_261112_1746.png) | lick task (spout) | h264 | W:partial, W:tracking, W:tracking_pupil, W:low_range, W:ball_run, W:outlier_peak_r_face |
| [RB24_261021_1630](RB24_261021_1630.png) | open-loop visual | mpeg4 | - |
| [RB24_261023_1538](RB24_261023_1538.png) | open-loop visual | mpeg4 | W:interrupted |
| [RB24_261027_1456](RB24_261027_1456.png) | passive square (no spout) | mpeg4 | W:red_sync |
| [RB24_261027_1534](RB24_261027_1534.png) | open-loop visual | mpeg4 | - |
| [RB24_261029_1752](RB24_261029_1752.png) | lick task (spout) | mpeg4 | W:red_sync |
| [RB24_261030_1744](RB24_261030_1744.png) | lick task (spout) | h264 | - |
| [RB24_261104_1540](RB24_261104_1540.png) | lick task (spout) | h264 | - |
| [RB24_261104_1651](RB24_261104_1651.png) | passive square (no spout) | h264 | W:outlier_sd_P |
| [RB24_261105_1423](RB24_261105_1423.png) | lick task (spout) | h264 | - |
| [RB24_261105_1520](RB24_261105_1520.png) | lick task (spout) | h264 | W:roi_curation |
| [RB24_261105_1549](RB24_261105_1549.png) | open-loop visual | h264 | - |
| [RB24_261106_1317](RB24_261106_1317.png) | lick task (spout) | h264 | W:prior_flag, W:tracking, W:low_range, W:ball_run |
| [RB24_261106_1529](RB24_261106_1529.png) | passive square (no spout) | h264 | W:prior_flag, W:tracking_pupil, W:low_range, W:ball_run, W:red_sync |
| [RB24_261106_1604](RB24_261106_1604.png) | open-loop visual | h264 | W:prior_flag, W:low_range, W:ball_run, W:outlier_peak_r_face, W:outlier_peak_r_pupil, W:outlier_r_med_sig, W:outlier_pc1, W:outlier_frac_pos_face |
| [RB24_261109_1506](RB24_261109_1506.png) | lick task (spout) | h264 | W:low_range |
| [RB24_261111_1452](RB24_261111_1452.png) | lick task (spout) | h264 | W:neuropil, W:tracking, W:low_range, W:stopped_early, W:ball_run, W:outlier_frac_pos_face |
| [RB24_261111_1626](RB24_261111_1626.png) | lick task (spout) | h264 | W:low_range, W:ball_run, W:outlier_frac_pos_face |
| [RB24_261112_1408](RB24_261112_1408.png) | passive square (no spout) | h264 | W:partial, W:tracking, W:low_range, W:ball_run, W:red_sync, W:frame_drops |

## No page

- **RB22_261023_1427**: 1 of 1 stimulus blocks interrupted
- **RB22_261028_1503**: fewer than 3 signal-like ROIs (2 of 46): shown = mean of all accepted ROIs, not comparable with the others
- **RB22_261029_1516**: no camera behaviour (pupil / face / whisking) in the aggregated file: no coupling or behaviour analysis possible
- **RB24_261023_1527**: 9 of 10 stimulus blocks interrupted; short recording (6.1 min): circular-shift null has few independent lags, few stimulus trials
- **RB24_261104_1640**: short recording (6.9 min): circular-shift null has few independent lags, few stimulus trials; ROIs marked unusable (suite2p defaults, not curated: iscell_suite2p_default.npy)
- **RB24_261106_1555**: short recording (4.2 min): circular-shift null has few independent lags, few stimulus trials
