%% axon_analysis_task_analysis_V2
% Square-task recordings (lick task) and passive-square recordings (no spout), with every threshold changeable.  One recording per run.
% Recordings = those marked pool = yes in Recordings_DB/notes.csv (visual / spontaneous recordings: axon_analysis_V4).
% The analysis steps are functions in axon analysis/v4_functions (shared with V4 and axon_analysis_pooled); every default is in v4_defaults.m.
% axon_analysis_task_analysis_V1 stays as it was; its deep-dive parts (reward-consumption tests, trial regression, encoding model) are only there.
%
%   1 load + checks | 2 trials, licks, reward rule | 3 traces and behaviour | 4 overview, trials and licking | 5 ROIs
%   6 correlations with the shuffled control | 7 grey breaks (spontaneous) | 8 square responses (single trials, averages, hit vs miss)
%   9 lick classes | 10 pupil dilations | 11 saccades | 12 licking starts (spout) or movement starts (no spout) | 13 running starts | 14 summary
%   15 regression: how much of the axon signal do whisking, pupil, face, locomotion, licking, square onset, pump, grey vs task explain (held-out R2);
%      do licks predict the axons, bout by bout (share of bouts with a response against shifted bouts, raw and beyond movement)
%
% Passive recordings: the lick parts (4 raster, 9, licking starts) are skipped automatically and movement starts are used instead.
%   (3b control blebs, 4b example traces)
%   Pupil dilations: "task pause" = in the pauses between sub-sessions (darker screen, kept apart), "after square", the rest = other.

%% 0. Settings (edit only this block)
session = '';                      % '' = pop-up list of the pool = yes square recordings; or e.g. 'AnimalRB24_261105_1423'
repo    = 'C:\Users\rbondarenko\projects\2P_Scripts';
addpath(fullfile(repo, 'axon analysis', 'v4_functions'), repo, fullfile(repo, 'analysis_functions'), fullfile(repo, 'axon analysis'));
P = v4_defaults();
P.out_name  = 'task_V2';
P.save_figs = false;               % true: every figure as PNG into axon analysis/plots/task_V2/<session>

% --- traces
P.dff_source = 'best';             % 'best' | 'pipeline'
P.roi_set    = 'signal';
% --- correlations
P.n_shift     = 1000;
P.shift_min_s = 120;
P.xc_filter   = [1 30];
% --- task
P.reward_rule = 'after_first_lick';  % 'after_first_lick' (your statement for RewardDelay > 0) | 'copy_of_code'
P.stim_win.square  = [-5 12];
P.stim_base.square = [-3 -0.5];
P.stim_resp.square = [0 3];
P.lick_resp = [0 3];   P.lick_late = [3 8];   P.lick_base = [-3 -0.5];
P.grey_min_s = 20;     P.wait_ant_s = 3;
% --- pupil dilations
P.pupil_delta = 5;     P.pupil_min_dur = 0.5;
P.pupil_grey_skip_s = 10;          % "spontaneous" = starts in a grey period, from this long after it begins
P.pupil_stim_win = struct('flash', [0 3], 'fff', [0 5], 'bar', [0 6], 'loom_expand', [0 3], 'loom_recede', [0 3], 'square', [0 3]);   % "after <stimulus>", s from onset
% --- saccades
P.sacc_deg = 4;        P.sacc_refrac_s = 0.5;
% --- matched comparisons
P.run_matched   = true;
P.match_n_shift = 100;             % saccades (500 reproduces the Python run)
P.licks_n_null  = 100;             % lick classes (200 reproduces the Python run)
% --- movement starts (recordings without a spout)
P.move_frac = 0.20;    P.chew_min_s = 1.5;
% --- control blebs (bright round spots that are not axons: motion control); picks are saved per recording in axon analysis/blebs
P.blebs      = 'picked';           % 'picked' (your clicks) | 'proposed' (automatic, unchecked) | 'off'
P.bleb_pick_if_missing = true;     % open the picking window when this recording has no picks yet (v4_bleb_pick(session) to change them later)
% --- example traces
P.trace_win  = [];                 % [t0 t1] s from the start of the recording; [] = picked automatically
% --- regression and lick-bout analysis (section 15; every default in v4_defaults.m)
P.enc_lags   = [-3 4.2];           % lags (s) of the behaviour columns: < 0 = the axon follows the behaviour, > 0 = the axon leads it
P.enc_n_null = 100;                % chance of the regression: population signal shifted >= 2 min, this many times
P.lp_n_shift = 1000;               % chance of the lick-bout analysis: all bout times shifted together, this many times
P.lp_prct    = 95;                 % a bout "has a response" above this percentile of the chance responses

%% 1. Load and checks
session = v4_sessions(session, P, 'task');
D = v4_load(session, P);

%% 2. Trials, licks, reward rule
T = v4_task(D, P);

%% 3. Traces, ROI classes, behaviour
G = v4_signals(D, P);
G = v4_lick_signals(D, G, T, P);
%% 3b. Control blebs: pick once per recording, traces read once from the suite2p movie (several minutes the first time)
if strcmp(P.blebs, 'picked') && P.bleb_pick_if_missing && isempty(v4_bleb_picks(session, P)) && usejava('desktop') && ~batchStartupOptionUsed
    v4_bleb_pick(session, P);
end
G = v4_blebs(D, G, P);
% the sub-sessions are the blocks (overview, block borders of the single trials, onsets shifted within a block)
nsub = numel(T.sub_t0);
on_t = T.on;  on_key = repmat("square", T.n, 1);  on_blk = T.sub;
spans = [T.sub_t0, T.sub_t1];
B = struct('a0', T.sub_t0, 'a1', T.sub_t1);
B.blk = table((1:nsub).', repmat("square", nsub, 1), T.sub_t0, T.sub_t1, 'VariableNames', {'blk', 'key', 't0', 't1'});
D.X.on_t = T.on;                  % square onsets = first stimulus frame of every trial

%% 4. Session overview; trials and licking; square against pseudo-onsets
v4_fig_overview(D, G, P, B);
v4_fig_traces(D, G, P, B);                 % example traces: behaviour over the axon dF/F
Qsq = v4_square(D, G, P, T);
v4_fig_task(D, G, P, T, Qsq);

%% 5. ROIs: outlines, correlation structure, coupling, tuning
epochs = struct('name', 'task', 'win', spans);
if ~isempty(T.brk); epochs(2) = struct('name', 'grey', 'win', [[T.brk.t0].', [T.brk.t1].']); end
C = v4_corr(D, G, P, epochs);
v4_fig_rois(D, G, P, C);

%% 6. Correlations with the shuffled control
v4_fig_corr(D, G, P, C);

%% 7. Grey breaks between the sub-sessions (no stimulus): spontaneous activity
if numel(epochs) > 1 && C.roi.ok(2)
    Q = v4_spont(D, G, P, C, 2);
    v4_fig_spont(D, G, P, Q, epochs(2).win);
else
    Q = struct('ok', false);
    fprintf('No grey break of >= 20 s (or too short): no spontaneous panels\n');
end

%% 8. Square responses: single trials and averages
fprintf('\nSquare responses (%s dF/F, %s time base):\n', P.dff_source, P.stim_dt);
Rsq = v4_stim(D, G, P, on_t, on_key, on_blk, spans);
v4_fig_stim(D, G, P, Rsq, B);
if T.has_lick
    hit = isfinite(T.first_lick);
    for grp = {'hit', 'miss'}
        m = hit;  if strcmp(grp{1}, 'miss'); m = ~hit; end
        if sum(m) < P.stim_min_trials; fprintf('%s trials: only %d, no figures\n', grp{1}, sum(m)); continue; end
        fprintf('%s trials:\n', grp{1});
        Rg = v4_stim(D, G, P, on_t(m), on_key(m), on_blk(m), spans);
        v4_fig_stim(D, G, P, Rg, B, grp{1});
    end
end

%% 9. Lick classes
if T.has_lick
    L = v4_lick_classes(D, G, T, P);
    v4_fig_lick(D, G, P, T, L);
else
    L = struct();
    fprintf('No lick data (no spout): lick classes skipped\n');
end

%% 10. Pupil dilations
[pupil_ev, pupil_tr] = v4_pupil(D, G, P, T);
Epup = v4_fig_pupil(D, G, P, pupil_ev, pupil_tr);

%% 11. Saccades
Asacc = v4_saccade_analysis(D, G, P, T.on);
v4_fig_saccades(D, P, Asacc);

%% 12. Licking starts (spout) or movement starts (no spout)
if T.has_lick
    Estart = v4_events(G, P, T.sp_on, struct('win', P.lick_win, 'base', P.lick_base, 'resp', P.lick_resp));
    vtag = 'licking starts (isolated wait bouts)';
    v4_fig_events(D, G, P, Estart, vtag, '12_licking_starts');
else
    Mv = v4_movement(D, P);
    fprintf('Movement starts: %d (%s)%s\n', numel(Mv.t), Mv.check_msg, iff_(isempty(Mv.note), '', [' | ' Mv.note]));
    Estart = v4_events(G, P, Mv.t, struct('win', P.start_win, 'base', P.start_base, 'resp', P.start_resp));
    vtag = ['movement starts - ' iff_(Mv.valid == 1, 'your check: pass', iff_(Mv.valid == 0, 'your check: FAIL', 'NOT VALIDATED'))];
    v4_fig_events(D, G, P, Estart, vtag, '12_movement_starts');
end

%% 13. Running starts on the ball
tball = v4_ball_onsets(G, P, T.on);
if isempty(tball)
    if G.loco_ok
        fprintf('Running starts: none meets the rule (%g s standing before, running > %g mm/s within %g s, no stimulus nearby)\n', P.ball_quiet_s, P.ball_hi, P.ball_rise_s);
    else
        fprintf('Running starts: ball not usable (%s)\n', G.loco_note);
    end
    Eball = [];
else
    Eball = v4_events(G, P, tball, struct('win', P.ball_win, 'base', P.ball_base, 'resp', P.ball_resp));
    v4_fig_events(D, G, P, Eball, 'running starts', '13_running_starts');
end

%% 14. Summary
rows = {'square vs pseudo-onsets', T.n, Qsq.null.obs, Qsq.null.centre, Qsq.null.p};
if isfield(Rsq, 'square')
    r = Rsq.square;
    rows(end + 1, :) = {'square vs onsets shifted within sub-session', r.n, r.null.obs, r.null.centre, r.null.p};
    if ~isempty(r.null_mv); rows(end + 1, :) = {'square, movement removed', r.n, r.null_mv.obs, r.null_mv.centre, r.null_mv.p}; end
end
fk = fieldnames(L);
for i = 1:numel(fk)
    m = L.(fk{i}).matched;
    if ~isempty(m) && isfinite(m.matched); rows(end + 1, :) = {['lick class ' fk{i} ', matched'], m.n_matched, m.matched, m.chance, m.p}; end %#ok<SAGROW>
end
ek = fieldnames(Epup);
for i = 1:numel(ek)
    r = Epup.(ek{i});
    if r.n >= 3; rows(end + 1, :) = {['pupil dilation, ' ek{i}], r.n, r.R, r.R_null, r.p}; end %#ok<SAGROW>
end
if ~isempty(Asacc.events)
    a = Asacc.groups.all.stats.after;
    rows(end + 1, :) = {'saccade, after window (SD)', Asacc.groups.all.n, a.obs, a.chance, a.p};
    if ~isempty(Asacc.match); m = Asacc.match.stats.after; rows(end + 1, :) = {'saccade minus matched moment, after (SD)', Asacc.match.n, m.obs, m.chance, m.p}; end
end
if Estart.n >= 3; rows(end + 1, :) = {vtag, Estart.n, Estart.R, Estart.R_null, Estart.p}; end
if ~isempty(Eball) && Eball.n >= 3; rows(end + 1, :) = {'running start', Eball.n, Eball.R, Eball.R_null, Eball.p}; end
summary_tbl = cell2table(rows, 'VariableNames', {'event', 'n', 'response', 'chance', 'p'});
fprintf('\n%s: population responses against their shuffled control\n', D.short);
disp(summary_tbl);
xc = C.xc;
for b = xc.beh
    if isfield(xc, b{1}); d = xc.(b{1}); fprintf('  axon vs %-7s peak r %+.2f at %+.1f s, shift p %.3f\n', b{1}, d.peak_r, d.peak_lag, d.p); end
end

%% 15. Regression: what explains the axon signal?  Do licks predict it, bout by bout?
% Ridge regression of the population signal and of every signal-like ROI on whisking, pupil, face motion, locomotion (ball, where usable), licking, square onset,
% pump (only pumps that depend on the licking) and grey vs task, scored on held-out minutes (engine of paper/encoding.py): each predictor alone, what it adds that
% no other has, and the same per epoch.  Then: does a lick bout come with an axon response, how OFTEN (share of bouts above the 95th percentile of shifted bouts),
% raw and beyond what the movements predict.  Figures 15a / 15b, tables Enc.tbl and Lpred.tbl.  Checks: v4_encoding_check.
Enc = v4_encoding(D, G, T, P);
if Enc.ok; disp(Enc.tbl); end
v4_fig_encoding(D, G, P, T, Enc);
Lpred = v4_lick_predict(D, G, T, P, Enc);
if Lpred.ok; disp(Lpred.tbl); end
v4_fig_lick_predict(D, G, P, T, Enc, Lpred);

function v = iff_(c, a, b)
if c; v = a; else; v = b; end
end
