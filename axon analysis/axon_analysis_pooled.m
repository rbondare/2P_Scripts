%% axon_analysis_pooled
% Averages over recordings of the SAME type only (pool = yes in Recordings_DB/notes.csv):
%   stimulus responses are pooled per identical stimulus (a looming disc with or without grey around it counts as the same stimulus);
%   square task / passive square only with the same shape, contrast, level, reward mode and delay, lick window and spout;
%   behaviour events and correlations only between recordings with an identical stimulus set (open-loop visual recordings differ: shown side by side).
% Groups are read from the database, so a new pool = yes recording joins automatically.  Groups of one recording are listed, not averaged.
% Every recording is computed with the functions and settings of V4 / task V2 (v4_defaults.m) and cached; a changed setting recomputes it.
% No statistics across recordings: each line is one recording, the thick line the mean of the mouse means.
% Control blebs (dotted) appear for the recordings whose blebs were picked (v4_bleb_pick, or section 2b of V4 / task V2).
% Pupil dilations: spontaneous = grey periods only; task pauses and "after <stimulus>" are separate.

%% 0. Settings
repo = 'C:\Users\rbondarenko\projects\2P_Scripts';
addpath(fullfile(repo, 'axon analysis', 'v4_functions'), repo, fullfile(repo, 'analysis_functions'), fullfile(repo, 'axon analysis'));
P = v4_defaults();                 % keep in line with the settings you used in V4 / task V2
P.out_name  = 'pooled_V4';
P.save_figs = false;               % true: PNG into axon analysis/plots/pooled_V4
pool_visual_behaviour = false;     % true: also pool behaviour events / correlations over the open-loop visual recordings (different stimulus sets)
show_single = false;               % true: also draw the stimulus figures of stimuli that only one recording has
force_recompute = false;

%% 1. Groups
[stimg, recg] = v4_groups(P, pool_visual_behaviour);

%% 2. Per-recording results (cached)
in_groups = @(g) [g(arrayfun(@(q) show_single || numel(q.sessions) >= 2, g)).sessions];
need = [in_groups(stimg), in_groups(recg)];
if ~pool_visual_behaviour
    [~, yes_, types_] = v4_sessions_list(P);
    need = [need, reshape(yes_(~contains(types_, ["task", "passive square"])), 1, [])];     % the side-by-side view uses every visual recording
end
need = unique(need);
res = containers.Map();
for i = 1:numel(need)
    fprintf('\n[%d/%d] %s\n', i, numel(need), need{i});
    try
        res(need{i}) = v4_pool_session(need{i}, P, force_recompute);
    catch ME
        fprintf(2, 'FAILED %s: %s\n', need{i}, ME.message);
    end
end
get_ = @(ss) cellfun(@(s) res(s), ss(isKey(res, ss)), 'UniformOutput', false);

%% 3. Stimulus / trial responses, per identical stimulus
for i = 1:numel(stimg)
    g = stimg(i);
    if numel(g.sessions) < 2 && ~show_single; continue; end
    A = get_(g.sessions);
    if isempty(A); continue; end
    v4_fig_pooled('stimulus', P, A, g, sprintf('%02d_%s', i, g.key));
end

%% 4. Behaviour events, per recording type
for i = 1:numel(recg)
    g = recg(i);
    if numel(g.sessions) < 2; continue; end
    A = get_(g.sessions);
    if numel(A) >= 1; v4_fig_pooled('events', P, A, g, sprintf('type%02d', i)); end
end

%% 5. Lick classes, per lick-task type
for i = 1:numel(recg)
    g = recg(i);
    if numel(g.sessions) < 2; continue; end
    A = get_(g.sessions);
    if numel(A) >= 1; v4_fig_pooled('lick', P, A, g, sprintf('type%02d', i)); end
end

%% 6. Correlations with the shuffled control, per recording type
for i = 1:numel(recg)
    g = recg(i);
    if numel(g.sessions) < 2; continue; end
    A = get_(g.sessions);
    if numel(A) >= 1; v4_fig_pooled('corr', P, A, g, sprintf('type%02d', i)); end
end

%% 7. Open-loop visual recordings side by side (different stimulus sets: no pooled mean)
if ~pool_visual_behaviour
    [~, yes, types] = v4_sessions_list(P);
    vis = yes(~contains(types, ["task", "passive square"]));
    A = get_(vis);
    if numel(A) >= 2
        g = struct('label', 'open-loop visual recordings, side by side (NOT pooled)', 'sessions', {vis});
        v4_fig_pooled_side(P, A, g);
    end
end

%% 8. Summary table
rows = cell(0, 7);
keys_ = res.keys;
for i = 1:numel(keys_)
    r = res(keys_{i});
    for f = fieldnames(r.stim).'
        e = r.stim.(f{1});
        blebR = NaN;
        if ~isempty(e.bleb); q = r.stim.(f{1}); w = P.stim_resp.(f{1}); b = P.stim_base.(f{1}); blebR = mean(e.bleb(q.t >= w(1) & q.t <= w(2)), 'omitnan') - mean(e.bleb(q.t >= b(1) & q.t < b(2)), 'omitnan'); end
        rows(end + 1, :) = {r.short, ['stimulus ' f{1}], e.n, e.null.obs, e.null.centre, e.null.p, blebR}; %#ok<SAGROW>
    end
    for f = fieldnames(r.ev).'
        e = r.ev.(f{1});
        if isfield(e, 'R') && e.n >= 3; rows(end + 1, :) = {r.short, f{1}, e.n, e.R, e.R_null, e.p, e.bleb_R}; end %#ok<SAGROW>
    end
end
pooled_tbl = cell2table(rows, 'VariableNames', {'recording', 'event', 'n', 'response', 'chance', 'p', 'blebs'});
disp(pooled_tbl);
