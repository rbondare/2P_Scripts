function P = v4_defaults()
% V4_DEFAULTS  every threshold of axon_analysis_V4, axon_analysis_task_analysis_V2 and axon_analysis_pooled, in one place.
% Change a value here to change all three scripts; override it in a script's settings block to explore without touching the defaults.

%% paths
P.repo        = 'C:\Users\rbondarenko\projects\2P_Scripts';
P.agg_dir     = 'Z:\Group Members\Rima\Aggregated';
P.data_dir    = 'Z:\Group Members\Rima\DATA_2P';
P.db_dir      = 'Z:\Group Members\Rima\Recordings_DB';
P.video_dirs  = {'Z:\Group Members\Rima\preCamera', 'Z:\Group Members\Rima\Camera'};
P.cache_dir   = 'C:\Users\rbondarenko\2P_cache\v4';
P.extras_dir  = 'C:\Users\rbondarenko\2P_cache\v4_extras';          % written by v4_functions/export_v4_extras.py
P.starts_csv  = fullfile(P.repo, 'axon analysis', 'plots', 'face_whisk_check', 'starts', 'check_answers.csv');   % your clip check of movement starts
P.save_figs   = false;                                              % true: PNG (300 dpi) of every figure
P.fig_root    = fullfile(P.repo, 'axon analysis', 'plots');
P.out_name    = 'V4';           % sub-folder of fig_root (each script sets its own)
P.show_rejected = false;        % add the rejected suite2p ROIs to the per-ROI coupling histograms

%% traces and ROIs
P.dff_source      = 'best';     % 'best' = (Fc - F0)/F0, F0 = running 10th percentile over +-60 s (as the Python figures) | 'pipeline' = CaData.Ca_dFF
P.roi_set         = 'signal';   % ROIs of the population mean: 'signal' (signal-like) | 'all' | a list, e.g. [3 5 8]
P.min_sig         = 3;          % with fewer signal-like ROIs than this, 'signal' falls back to all ROIs
P.dt              = 0.2;        % common grid (s) of the event, matching and cross-correlation analyses
P.neuropil_factor = 0.5;
P.base_prct       = 10;
P.base_win_s      = 60;
P.base_smooth_s   = 10;
P.base_step_s     = 1;          % the running percentile is evaluated every this many s (it is then smoothed over 10 s anyway)
P.dff_floor       = 5;
P.slow_ratio_thr  = 4;          % signal-like: var(smoothed pipeline dF/F) >= this x white-noise expectation
P.sig_smooth_s    = 0.5;
P.hp_s            = 30;         % high-pass of the event-locked and stimulus traces on the grid
P.max_interp_s    = 0.5;        % behaviour gaps up to this long are interpolated
P.pool_no_whisk   = {'RB23'};   % pooled script only: mice whose whisking index is not interpretable (PIPELINE.md A1), left out of its whisking means and panels
% pooled script only: {recording, block number} whose trials are left out of the stimulus responses (the rest of the recording is used as usual).  Trials are
% pooled by stimulus type, so a second version of a stimulus in one recording has to be listed here.  1555 block 1: 4 looming discs at speed 1.4 and another
% position; block 2 (kept) matches the other recordings (speed 1)
P.pool_skip_blocks = {'AnimalRB24_261106_1555', 1};

%% correlations with the shuffled control
P.n_shift        = 1000;        % circular shifts of the behaviour
P.shift_min_s    = 120;         % smallest shift; shorter epochs use a quarter of their length
P.corr_max_lag_s = 3;           % ROI heatmaps: best lag within +- this
P.corr_smooth_s  = 1;           % ROI heatmaps and spontaneous panels: moving mean (V3)
P.corr_min_epoch_s = 30;
P.xc_filter      = [1 30];      % cross-correlation panel: Gaussian band-pass (s). [] = no band-pass, 1 s moving mean as the ROI heatmaps
P.xc_max_lag_s   = 10;
P.grp_r_thr      = 0.8;         % ROI groups of the spontaneous panels (average linkage)
P.tuning_bins    = 10;
P.pupil_lag_s    = 1.2;         % axon(t) against pupil(t + lag) in the tuning curves and per-ROI map
P.odd_drop       = 0.2;         % figures 4 and 6: "odd" ROI = r with the mean of the others more than this below the median of the population ...
P.odd_max        = 3;           % ... labelled: at most this many (lowest first)

%% stimuli
P.stim_dt     = 'native';       % 'native' frame rate (as V3) | 'grid' (0.2 s, as the Python figures)
P.stim_win    = struct('flash', [-2 6], 'fff', [-5 35], 'bar', [-2 8], 'loom_expand', [-3 10], 'loom_recede', [-3 10], 'square', [-5 12]);
P.stim_base   = struct('flash', [-1 0], 'fff', [0 2],   'bar', [-1 0], 'loom_expand', [-2 0],  'loom_recede', [-2 0],  'square', [-3 -0.5]);
P.stim_resp   = struct('flash', [0 2],  'fff', [2 32],  'bar', [0.5 4], 'loom_expand', [0 4],  'loom_recede', [0 4],   'square', [0 3]);
P.stim_min_trials = 3;
P.use_interrupted = false;      % true: also take trials of interrupted blocks
P.n_stim_shift = 1000;          % stimulus response against onsets shifted within their block
P.n_rel        = 200;           % trial reliability against shifted trials
P.n_boot       = 1000;
P.grey_win_s = 100;  P.grey_gap_pre_s = 1;  P.grey_gap_post_s = 2;  P.grey_chunk_s = 10;  P.grey_cov_tol_s = 2;
P.loom_win_s = [0 1; 1 4];      % expanding-vs-receding comparison: disc on screen, then the 3 s after it
P.show_block = 1;               % repeat shown as the continuous example

%% pupil dilations (pupil_dilation/pupil_events.py)
P.pupil_med_s = 0.2;  P.pupil_gap_s = 1;  P.pupil_delta = 5;  P.pupil_onset_frac = 0.10;  P.pupil_min_dur = 0.5;  P.pupil_slow_s = 10;
% baseline -3..-2 s: the pupil is still flat there and it ends well before onset (axons lead the pupil); response 0..2 s: from the start of the dilation, so the
% pre-onset dip is not averaged into it (until 2026-11-30: -2.5..-1.5 and -1..1.5)
P.pupil_win = [-3 5];  P.pupil_base = [-3 -2];  P.pupil_resp = [0 2];  P.pupil_n_shift = 500;
P.pupil_show_z = true;          % pupil figures also show the axon as a session z-score without baseline subtraction

%% pupil dilation classes (v4_pupil)
% spontaneous = the dilation starts inside a dedicated grey period (spontaneous block, recorded grey before / after looming); task pauses are their own class
% (darker screen); after <stimulus> = it starts within this window after an onset of that stimulus; other = everything else
P.pupil_grey_skip_s = 10;       % a grey period / task pause counts from this long after it starts (the pupil is still reacting to what came before)
P.pupil_stim_win = struct('flash', [0 3], 'fff', [0 5], 'bar', [0 6], 'loom_expand', [0 3], 'loom_recede', [0 3], 'square', [0 3]);
P.pupil_chance_n = 200;         % onsets shifted within their block: how many dilations fall in the window by chance

%% control blebs: bright round spots that are not axons (motion control, as Collins et al. 2023)
P.blebs = 'picked';             % 'picked' (your clicked picks) | 'proposed' (automatic proposals, not checked by you) | 'off'
P.bleb_dir = fullfile(P.repo, 'axon analysis', 'blebs');        % your picks, one csv per recording
P.bleb_cache = 'C:\Users\rbondarenko\2P_cache\v4_blebs';        % spot traces read from suite2p data.bin
P.bleb_pick_if_missing = true;  % V4 / task V2: open the picking window when a recording has no picks yet
P.bleb_n_propose = 30;          % brightest candidates selected in the picking window
P.bleb_n_extract = 80;          % brightest candidates whose traces are read (so that changing picks needs no second read)
P.bleb_area_px = [8 150];
P.bleb_max_elong = 1.8;         % major / minor axis
P.bleb_min_solidity = 0.8;
P.bleb_contrast = 3;            % peak above the local background, in units of the local spread
P.bleb_gap_px = 6;              % closest distance to an accepted ROI
P.bleb_activity_prct = 75;      % proposals: mean of the suite2p correlation image below this percentile of the field of view
P.bleb_drop_active = true;      % leave out picked spots whose trace passes the signal-like (calcium transient) criterion
P.bleb_neuropil = [];           % neuropil factor of the blebs; [] = P.neuropil_factor, as the ROIs
P.bleb_min_neu_px = 350;        % neuropil ring (suite2p default size)

%% example traces (v4_fig_traces)
P.trace_win = [];               % [t0 t1] in s from the start of the recording; [] = picked automatically (variable axon trace, quiet and moving)
P.trace_win_s = 180;            % length of the automatic window
P.trace_zoom_s = 20;            % length of the two enlarged stretches
P.trace_n_roi = 5;              % single ROIs shown

%% saccades (paper_figures/event_triggered.detect_saccades, saccade_valid)
P.sacc_deg = 4;  P.sacc_mad = 8;  P.sacc_move_s = 0.1;  P.sacc_refrac_s = 0.5;  P.sacc_onset_frac = 0.25;
P.sacc_free = [-12 3];          % a saccade is used only if no stimulus onset from 12 s before to 3 s after it
P.sacc_win  = [-3 4];  P.sacc_before = [-1 -0.2];  P.sacc_after = [0.2 1.4];  P.sacc_n_shift = 2000;

%% matched comparisons
P.run_matched   = true;
P.match_n_shift = 100;          % chance of the matched comparisons (500 reproduces the Python run, slower)
P.sacc_cal      = 1.5;          % caliper (SD) of the saccade matching, 1:1
P.lick_cal      = 0.5;          % caliper (SD) of the lick-class matching
P.lick_k        = 2;            % controls per event
P.match_min     = 8;

%% movement starts (face_whisk_check: movement_classes.py + start_check.py)
P.move_frac = 0.20;             % pad motion above this fraction of its 1st-99th percentile range = moving
P.still_before_s = 1;  P.bout_min_s = 1;  P.clean_after_s = 3;
P.chew_min_s = 1.5;             % jaw rhythm / paw shorter than this is not counted as chewing
P.other_gap_s = 0.5;
P.start_win = [-5 8];  P.start_base = [-3 -1];  P.start_resp = [0 2];
P.start_pass = 0.8;             % a recording passes your clip check with this share of correct starts

%% ball onsets (event_triggered)
P.ball_lo = 10;  P.ball_mid = 30;  P.ball_hi = 50;  P.ball_quiet_s = 5;  P.ball_rise_s = 3;  P.ball_forbid = [-2 6];
P.ball_win = [-10 20];  P.ball_base = [-8 -3];  P.ball_resp = [0 5];
P.event_n_shift = 500;

%% lick task (task_analysis V1, task_deep_dive, lick_classes)
P.reward_rule = 'after_first_lick';   % how a RewardDelay > 0 acts (your statement; not confirmed in the rig code) | 'copy_of_code'
P.lick_gap_s = 0.5;  P.lick_min_n = 3;  P.lick_quiet_s = 1.5;  P.cons_max_s = 6;
P.spont_margin_s = 1;           % licking start: isolated bout (lick_quiet_s without a lick before) in the wait, at least this long before the square
P.wait_ant_s = 3;               % lick class 'spontaneous wait': bout more than this before the end of its wait
P.grey_min_s = 20;              % grey-break lick: bout at least this long after the break began
P.lick_win = [-5 10];  P.lick_base = [-3 -0.5];  P.lick_resp = [0 3];  P.lick_late = [3 8];
P.licks_n_null = 100;           % chance of the matched lick-class comparison (200 reproduces the Python run)

%% regression model: what explains the axon signal (v4_encoding; ported from axon analysis/paper/encoding.py + fig6_model.py, Figure 6)
% One ridge model per recording on the 0.2 s grid; scored on held-out minutes (chunks of enc_chunk_s dealt round-robin to enc_n_outer folds, enc_gap_s purged).
% Groups of columns: square onset (event kernel), reward / pump (event kernel), licking (lick rate), pupil (size + rate), whisking, face motion, locomotion (ball),
% grey screen vs task (one column).  Analog predictors and the signal: slow drift removed (running median +-enc_detrend_s), smoothed enc_smooth_s.
P.enc_lags        = [-3 4.2];   % analog predictors at t + lag (s): negative = behaviour BEFORE the axon sample (the axon follows it), positive = the axon leads.  The paper's Figure 6 used -1..+4
P.enc_lag_step    = 0.6;        % width of one lag column (s, = 3 grid bins)
P.enc_detrend_s   = 150;        % running median (mean for licks and ball) removed from the signal and the analog predictors
P.enc_smooth_s    = 0.5;
P.enc_fill_s      = 1;          % behaviour gaps up to this long (blinks, bad pupil frames) are interpolated before the model; longer ones drop the rows
P.enc_first_s     = 60;         % the first seconds of a recording are left out (start-up transient)
P.enc_sq_kernel   = [-1 0 0.5 1 1.5 2 2.5 3 3.5 4 5 6 7 8 10];     % square onset: response kernel after the onset (s edges of the boxcar columns)
P.enc_pump_kernel = [-1 0 0.5 1 1.5 2 3 4 6];                      % pump: the same
P.enc_chunk_s     = 60;  P.enc_gap_s = 10;  P.enc_n_outer = 5;  P.enc_n_inner = 4;
P.enc_alphas      = logspace(-5, 1, 13);                           % ridge penalty / rows of the training set, on standardised columns; chosen inside the training data
P.enc_n_null      = 100;        % chance: the population signal shifted >= enc_min_shift_s against the design
P.enc_n_null_roi  = 2;          % chance of the single axons: every ROI shifted this many times (the shifted ROIs are pooled)
P.enc_min_shift_s = 120;
P.enc_n_boot      = 1000;       % interval of the population R2: resampling the 60 s chunks
P.enc_sq_len_s    = 8;          % epoch "square" = 0..this after each square onset;  "between squares" = task time more than -1 / +10 s from an onset
P.enc_min_epoch_s = 60;         % an epoch is scored only with this much usable time
P.enc_min_usable_min = 8;
P.enc_min_rows_base = 150;      % resting baseline of the R2 = mean of the training rows in the stimulus-free epoch; fewer rows than this -> the training mean
P.enc_roi_all     = false;      % false: the signal-like ROIs of the population mean, one by one;  true: every ROI

%% do licks predict the axon activity, bout by bout (v4_lick_predict)
P.lp_n_shift  = 1000;           % all bout times shifted together by a random offset >= lp_min_shift_s: the chance level of every number
P.lp_min_shift_s = 60;
P.lp_prct     = 95;             % a bout "has a response" when its response is above this percentile of the chance responses (below 100 - this: a decrease)
P.lp_min_n    = 8;              % fewest bouts of a class that are analysed
end
