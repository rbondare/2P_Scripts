# First-look figure set (rebuilt 2026-12-03)

One folder and one PDF per aggregated RB22 / RB23 / RB24 recording, for a first judgement of recording quality.
Nothing is pooled across recordings and there is no automatic verdict.

## Where to start

1. [quality_overview.pdf](quality_overview.pdf): every recording on one line, sorted by signal-to-noise of its 10 best ROIs.
2. [quality_overview.csv](quality_overview.csv): the same numbers, with an empty `your_verdict` column. A rebuild keeps what you type there.
3. [INDEX.md](INDEX.md): links to every page.  `all_recordings.pdf`: all pages in one file.

## Page 1, "quality"

**Tiles** (grey ticks = all recordings, blue dot = this one)

| tile | meaning |
|---|---|
| signal-to-noise, 10 best / median ROI | height of a typical bump / frame noise; bumps are found on even frames and measured on odd frames, so pure noise scores 0 (`brightness_qc/rank_signal.py`) |
| signal-like ROIs | ROIs passing the V3 criterion, of all accepted ROIs |
| frame noise, image motion | from the recordings database |
| face still | share of time still by the 60 ms rule (`state_trends/quiet_cut.py`) |
| length | minutes |

**a, traces.** Raster of all ROIs, mean dF/F of the signal-like ROIs, then the 3 best ROIs on the same scale, then behaviour and image shift.
The best 3 have the highest signal-to-noise among accepted ROIs that rise with the others (r >= 0.2) and do not sit on a picked control bleb.
Behaviour plays no part in the choice. The yellow stretch is the 3 minutes where whisking and pupil vary most.

**b, c, whisking and pupil.** Lag curve, whole recording, 3 min zoom. Overlays are z-scored and not shifted in time.
The whole-recording overlay is smoothed over 5 s if the recording is longer than 10 min (else 1 s). r is computed on 1-30 s band-passed traces.

**d** face motion, jaw and ball lag curves.  **e** ROI x ROI correlation and per-ROI r.

### Reading the timing

- "pupil **follows** the axons by 1.2 s": the pupil changes 1.2 s after the calcium signal. "**leads**": before it.
- It is the lag with the largest |r|, in 0.2 s steps. On the curves, positive lag = behaviour after the axons.
- "95%" is the range of that lag when 60 s blocks of the recording are resampled. "(vague)" = wider than 3 s. Recordings under 6 min have no range.
- No timing is given where r is not above chance.
- It is the lag to the **calcium** signal, so the indicator's own delay is inside it.
- With stimuli that drive both, the lag partly reflects how fast each answers the stimulus.

## Pages 2-5

2 field of view with every suite2p outline (best 3 marked) and per-ROI coupling; 3 behavioural events; 4 stimulus trials; 5 lick categories (lick-task recordings).

| event (page 3) | definition | shown / baseline / response (s) |
|---|---|---|
| face movement start | >= 1 s moving after >= 1 s still (`quiet_cut.moving_frames`) | -5..8 / -3..-1 / 0..2 |
| whisking start | >= 1 s `WhiskOn` after >= 1 s off | -5..8 / -3..-1 / 0..2 |
| pupil dilation | `pupil_dilation/pupil_events.py` | -3..5 / -3..-2 / 0..2 |
| locomotion onset | ball speed detector with hysteresis | -10..20 / -8..-3 / 0..5 |
| saccade | `detect_saccades`; no stimulus from 12 s before to 3 s after | -3..4 / -1..-0.2 / 0.2..1.4 |

The other events leave out onsets from 2 s before to 6 s after a stimulus. The grey band is 500 time shifts of at least 60 s.

## Before you trust a number

- **Best 3** is the highest of many ROIs, which favours luck. In some recordings two of them are nearly identical traces; that may be one axon or two sharing a signal.
- **Movement and whisking starts** need only 1 s of stillness before them, so averages dip just before the onset and the response reads small.
- **Rejected ROIs** (panel e): if they follow behaviour as strongly as the axons, in both directions, image movement is likely part of the signal.
- **RB23**: the whisking index is not interpretable (`PIPELINE.md` A1).
- **Under 4 min 20 s** the single-ROI significance test cannot run (panel e says so).
- Videos in H.264 and MPEG-4 give whisking values that are not comparable in size.

## Rebuild

Python: `miniforge3\envs\suite2p_venv`.

For a new recording: add it to `ALL_SESSIONS` in `rb24_recordings/rb24_common.py`, run `analyse_rb24.py` on it (and, for a lick task, the task export and `lick_classes.py`).

    cd "axon analysis\recording_figures"
    python rec_data.py [session ...] [--force]     # data caches
    python rec_figures.py                          # all pages, overview, INDEX.md
    python rec_figures.py <session> [--page1]      # one recording only

Each page ranks its recording among all the others, so after adding recordings run `rec_figures.py` without arguments.

The previous set is in [../old/recording_figures_2026-11-25/](../old/recording_figures_2026-11-25/).
