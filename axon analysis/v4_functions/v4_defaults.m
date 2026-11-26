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
P.pupil_win = [-3 5];  P.pupil_base = [-2.5 -1.5];  P.pupil_resp = [-1 1.5];  P.pupil_n_shift = 500;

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
end
