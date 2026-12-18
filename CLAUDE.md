# Working rules for Claude in this repository

Set by the user on 2026-12-17. They apply to every analysis, figure and number, in Python and MATLAB. (There was no README with rules; this file is the one Claude Code reads at the start of every session.)

## 1. No time shifts unless the user has confirmed that exact shift

- Never move one signal in time relative to another: no advancing or delaying of pupil, whisker pad, running, axon, stimulus or any other trace; no "best lag" search whose
  winner is then reported or plotted; no lagged copies of a regressor; no fixed offset. **Default = lag 0 on the recorded clocks.**
- If a shift looks physiologically justified, do NOT apply it. Say so, show the evidence (the source in the literature, and a check on the data that does not use the result the shift would
  change) and ask. A shift is applied only after the user has written which signal is moved by how much.
- Allowed without asking: a cross-correlation curve over many lags shown as a description (nothing is applied to anything); chance levels made by circular-shifting a trace (that is a null, the
  data stay where they are).
- Every single number or plotted point that goes into a figure is at lag 0. Say in the answer which lag a number is at.
- When existing code contains a shift, say so in the answer, do not copy it into new code, and do not inherit it silently. Found by search on 2026-12-17, not reviewed one by one (legacy):
  - best lag of -2..+3 s: `axon analysis/state_by_field/pauses_look.py` (`LAGS`, `link`) and everything that calls it (`same_axon_three_days.link_stats`, `maxproj_fibre_coupling.py`, `fibre2_summary_paper.py legacy`, `threechecks.py`, `why_1106_*.py`)
  - pupil advanced by 1 s inside the behaviour state: `why_1106_blocks_analysis.state_trace`, `threechecks.py`, `fibre2_first25_figure.py`, and the stored state of `fibre2_three_days_figure.py`
  - pupil lag 1.2 s fixed: `shift_null/shift_null.py` (`LAG_S`), `paper_figures/event_triggered.py` (`BEH_LAG_S`)
  - lag windows / lagged regressors: `paper/fig2_behaviour.py`, `paper/fig6_model.py`, `paper_figures/context_state.py`, `pupil_dilation/pupil_models.py`, `cross_session/matched_validate.py`, `cross_session/loom_vs_grey.py`, `lc_in_sc/lc_saccade_body.py`, `task_deep_dive/dd_fir.py`, `whisking_lick_check/lick_whisk.py`, the V4 / task V2 MATLAB (`v4_functions/v4_encoding*.m`, `v4_corr.m`, `axon_analysis_task_analysis_V2.m` ...)
- Evidence so far for the pupil (2026-12-17, `axon analysis/plots/state_by_field/pupil_timing/`): the pupil follows whisker pad / running / axons by about 0.7-1 s in most recordings, but 3 s in two recordings of 10-21; nothing has been shifted on that basis.

## 2. No averaging by default

- Do not average over ROIs, fibres, recordings, days, animals or trials, and do not bin or smooth in time, as a default step. Show the individual units and the unbinned data.
- If an average, a binning or a smoothing would help (noise, readability, power), SUGGEST it in the answer, say what it hides, and let the user decide.
- Whatever averaging, binning, smoothing, normalisation or pooling is in a figure or number anyway (inherited from older code, or asked for), list it in the answer so the user can remove it.
- This also covers redone figures: do not change the averaging of an existing figure silently, and do not carry it over silently either.
