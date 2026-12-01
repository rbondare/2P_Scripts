%% axon_analysis_V4
% Axon recordings with visual stimuli / spontaneous activity: the main figures of the per-recording set, with every threshold changeable.
% One recording per run. Recordings = those marked pool = yes in Recordings_DB/notes.csv (lick task and passive square: axon_analysis_task_analysis_V2).
% The analysis steps are functions in axon analysis/v4_functions (shared with task V2 and axon_analysis_pooled); every default is in v4_defaults.m.
% axon_analysis_V3 stays as it was; its deep-dive parts (flash artifact test, bar-tuning permutations, encoding models, ridge R2) are only there.
%
%   1 load + checks | 2 traces, ROI classes, behaviour | 3 overview | 4 ROIs | 5 correlations with the shuffled control | 6 spontaneous activity
%   7 stimulus responses (single trials and averages) | 8 looming before / after, expanding vs receding | 9 pupil dilations | 10 saccades
%   (2b control blebs, 3b example traces)
%   Pupil dilations: spontaneous = only inside dedicated grey periods; after flash / loom / bar ... = within a window after that onset; the rest = other.
%   11 movement starts (snout / whiskers) | 12 running starts | 13 summary
%
% Run the sections in order (Ctrl+Enter). After changing a setting in section 0 run section 0 again, then the sections that use it.

%% 0. Settings (edit only this block)
session = '';                      % '' = pop-up list of the pool = yes recordings; or e.g. 'AnimalRB24_261105_1549'
repo    = 'C:\Users\rbondarenko\projects\2P_Scripts';
addpath(fullfile(repo, 'axon analysis', 'v4_functions'), repo, fullfile(repo, 'analysis_functions'), fullfile(repo, 'axon analysis'));
P = v4_defaults();
P.out_name  = 'V4';
P.save_figs = false;               % true: every figure as PNG into axon analysis/plots/V4/<session>

% --- traces
P.dff_source = 'best';             % 'best' | 'pipeline'
P.roi_set    = 'signal';           % 'signal' | 'all' | [3 5 8]
% --- correlations
P.n_shift     = 1000;
P.shift_min_s = 120;
P.xc_filter   = [1 30];            % cross-correlation panel band-pass (s); [] = none
% --- stimuli (windows: P.stim_win, P.stim_base, P.stim_resp)
P.stim_dt = 'native';              % 'native' | 'grid'
% --- pupil dilations
P.pupil_delta   = 5;               % minimum rise, % of the maximum diameter
P.pupil_min_dur = 0.5;
P.pupil_grey_skip_s = 10;          % "spontaneous" = starts in a grey period, from this long after it begins
P.pupil_stim_win = struct('flash', [0 3], 'fff', [0 5], 'bar', [0 6], 'loom_expand', [0 3], 'loom_recede', [0 3], 'square', [0 3]);   % "after <stimulus>", s from onset
% --- saccades
P.sacc_deg      = 4;               % minimum displacement in 100 ms (deg)
P.sacc_refrac_s = 0.5;
P.run_matched   = true;            % behaviour-matched saccade control
P.match_n_shift = 100;             % 500 reproduces the Python run
% --- movement starts
P.move_frac  = 0.20;
P.chew_min_s = 1.5;
% --- control blebs (bright round spots that are not axons: motion control); picks are saved per recording in axon analysis/blebs
P.blebs      = 'picked';           % 'picked' (your clicks) | 'proposed' (automatic, unchecked) | 'off'
P.bleb_pick_if_missing = true;     % open the picking window when this recording has no picks yet (v4_bleb_pick(session) to change them later)
% --- example traces
P.trace_win  = [];                 % [t0 t1] s from the start of the recording; [] = picked automatically

%% 1. Load and checks
session = v4_sessions(session, P, 'visual');
D = v4_load(session, P);

%% 2. Traces, ROI classes, behaviour
G = v4_signals(D, P);
B = v4_blocks(D, P);
%% 2b. Control blebs: pick once per recording, traces read once from the suite2p movie (several minutes the first time)
if strcmp(P.blebs, 'picked') && P.bleb_pick_if_missing && isempty(v4_bleb_picks(session, P)) && usejava('desktop') && ~batchStartupOptionUsed
    v4_bleb_pick(session, P);
end
G = v4_blebs(D, G, P);
use = isfinite(D.X.on_t) & (P.use_interrupted | ~D.X.blk_interrupted(D.X.on_blk));
on_t = D.X.on_t(use);  on_key = string(D.X.on_key(use));  on_blk = D.X.on_blk(use);

%% 3. Session overview
v4_fig_overview(D, G, P, B);

%% 3b. Example traces: pupil, whisking, ball over the axon dF/F (and the blebs)
v4_fig_traces(D, G, P, B);

%% 4. ROIs: outlines, correlation structure, coupling, tuning
C = v4_corr(D, G, P, B.epochs);
v4_fig_rois(D, G, P, C);

%% 5. Correlations with the shuffled control
v4_fig_corr(D, G, P, C);

%% 6. Spontaneous activity (grey windows of the looming design, else the spontaneous block)
Q = v4_spont(D, G, P, C, B.sp_epoch);
if Q.ok; v4_fig_spont(D, G, P, Q, B.epochs(B.sp_epoch).win); else; fprintf('No spontaneous block or grey windows long enough\n'); end

%% 7. Stimulus responses: single trials and averages, every type
fprintf('\nStimulus responses (%s dF/F, %s time base):\n', P.dff_source, P.stim_dt);
Rstim = v4_stim(D, G, P, on_t, on_key, on_blk, reshape(D.X.blk_span, [], 2));
v4_fig_stim(D, G, P, Rstim, B);

%% 8. Looming: spontaneous activity before vs after, expanding vs receding disc
if B.bracketed
    if Q.ok; grp = Q.groups; grp_lab = Q.grp_lab; else; grp = {G.sel(:).'}; grp_lab = {'selected'}; end
    Loom = v4_loom(D, G, P, B, Rstim, grp, grp_lab);
else
    fprintf('No looming block with grey screens or a receding disc: section 8 has nothing to do\n');
end

%% 9. Pupil dilations
[pupil_ev, pupil_tr] = v4_pupil(D, G, P);        % spontaneous (grey) | after each stimulus | other
Epup = v4_fig_pupil(D, G, P, pupil_ev, pupil_tr);

%% 10. Saccades
Asacc = v4_saccade_analysis(D, G, P, on_t);
v4_fig_saccades(D, P, Asacc);

%% 11. Movement starts (snout / whiskers)
Mv = v4_movement(D, P);
fprintf('Movement starts: %d (%s)%s\n', numel(Mv.t), Mv.check_msg, iff_(isempty(Mv.note), '', [' | ' Mv.note]));
Estart = v4_events(G, P, Mv.t, struct('win', P.start_win, 'base', P.start_base, 'resp', P.start_resp));
vtag = iff_(Mv.valid == 1, 'your check: pass', iff_(Mv.valid == 0, 'your check: FAIL', 'NOT VALIDATED'));
v4_fig_events(D, G, P, Estart, ['movement starts - ' vtag], '10_movement_starts');

%% 12. Running starts on the ball
tball = v4_ball_onsets(G, P, on_t);
if isempty(tball)
    if G.loco_ok
        fprintf('Running starts: none meets the rule (%g s standing before, running > %g mm/s within %g s, no stimulus nearby)\n', P.ball_quiet_s, P.ball_hi, P.ball_rise_s);
    else
        fprintf('Running starts: ball not usable (%s)\n', G.loco_note);
    end
    Eball = [];
else
    Eball = v4_events(G, P, tball, struct('win', P.ball_win, 'base', P.ball_base, 'resp', P.ball_resp));
    v4_fig_events(D, G, P, Eball, 'running starts', '11_running_starts');
end

%% 13. Summary
rows = cell(0, 5);
fk = fieldnames(Rstim);
for i = 1:numel(fk)
    r = Rstim.(fk{i});
    rows(end + 1, :) = {['stimulus ' fk{i}], r.n, r.null.obs, r.null.centre, r.null.p}; %#ok<SAGROW>
    if ~isempty(r.null_mv); rows(end + 1, :) = {['stimulus ' fk{i} ', movement removed'], r.n, r.null_mv.obs, r.null_mv.centre, r.null_mv.p}; end %#ok<SAGROW>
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
if Estart.n >= 3; rows(end + 1, :) = {['movement start (' vtag ')'], Estart.n, Estart.R, Estart.R_null, Estart.p}; end
if ~isempty(Eball) && Eball.n >= 3; rows(end + 1, :) = {'running start', Eball.n, Eball.R, Eball.R_null, Eball.p}; end
summary_tbl = cell2table(rows, 'VariableNames', {'event', 'n', 'response', 'chance', 'p'});
fprintf('\n%s: population responses against their shuffled control\n', D.short);
disp(summary_tbl);
xc = C.xc;
for b = xc.beh
    if isfield(xc, b{1}); d = xc.(b{1}); fprintf('  axon vs %-7s peak r %+.2f at %+.1f s, shift p %.3f\n', b{1}, d.peak_r, d.peak_lag, d.p); end
end

function v = iff_(c, a, b)
if c; v = a; else; v = b; end
end
