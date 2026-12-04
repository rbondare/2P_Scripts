function R = v4_pool_session(session, P, force)
% V4_POOL_SESSION  the results of one recording that the pooled script draws, computed with the same functions and settings as V4 / task V2, cached in
%   P.cache_dir/pooled.  The cache is recomputed when a setting or the aggregated file changed.
if nargin < 3; force = false; end
cdir = fullfile(P.cache_dir, 'pooled');  if ~isfolder(cdir); mkdir(cdir); end
f = fullfile(cdir, [session '.mat']);
stamp = settings_stamp(P, session);
src = dir(fullfile(P.agg_dir, [session '_preprocessed.mat']));
if ~force && isfile(f)
    c = dir(f);
    q = load(f, 'R');
    if isfield(q.R, 'stamp') && strcmp(q.R.stamp, stamp) && c.datenum > src.datenum; R = q.R; return; end
end
t0 = tic;
Q = P;  Q.run_matched = false;  Q.n_rel = 0;  Q.save_figs = false;
D = v4_load(session, Q);
is_task = isfield(D.S, 'Training') && numel(D.S) == 1 && ~isempty(D.S(1).Training) && D.S(1).Training == 1;
T = [];
if is_task; T = v4_task(D, Q); end
G = v4_signals(D, Q);
if is_task
    G = v4_lick_signals(D, G, T, Q);
    D.X.on_t = T.on;
    on_t = T.on;  on_key = repmat("square", T.n, 1);  on_blk = T.sub;  spans = [T.sub_t0, T.sub_t1];
    epochs = struct('name', 'task', 'win', spans);
else
    B = v4_blocks(D, Q);
    use = isfinite(D.X.on_t) & (Q.use_interrupted | ~D.X.blk_interrupted(D.X.on_blk));
    on_t = D.X.on_t(use);  on_key = string(D.X.on_key(use));  on_blk = D.X.on_blk(use);  spans = reshape(D.X.blk_span, [], 2);
    use_b = ~B.blk.interrupted;
    epochs = struct('name', 'whole recording', 'win', [B.blk.t0(use_b), B.blk.t1(use_b)]);
end
G = v4_blebs(D, G, Q);
R = struct('session', session, 'short', D.short, 'animal', D.animal, 'is_task', is_task, 'stamp', stamp, 'n_roi', D.nROI, 'n_sig', sum(G.sig), 'sig', G.sig(:), 'sel', G.sel(:));
R.n_bleb = 0;  if ~isempty(G.bleb); R.n_bleb = G.bleb.n; end
%% stimuli on a common time axis (0.1 s)
% blocks of pool_skip_blocks give no trials here; their onsets still count as stimuli everywhere else (saccades, running starts, correlations)
skip = v4_pool_skip(P, session);
assert(~is_task || isempty(skip), 'pool_skip_blocks is for visual recordings only (%s is a lick task)', session);
use_s = ~ismember(on_blk(:), skip);
if any(~use_s); fprintf('%s: %d trials of block(s) %s left out of the stimulus responses (pool_skip_blocks)\n', D.short, sum(~use_s), mat2str(skip)); end
Rs = v4_stim(D, G, Q, on_t(use_s), on_key(use_s), on_blk(use_s), spans);
R.stim = struct();
fk = fieldnames(Rs);
for i = 1:numel(fk)
    S = Rs.(fk{i});
    t = S.win(1):0.1:S.win(2) + 1e-9;
    e = struct('t', t, 'n', S.n, 'null', S.null, 'blk', S.blk);
    e.pop = interp1(S.rel(:), S.pop, t(:), 'linear', NaN);                       % time x trial
    if isvector(e.pop) && S.n == 1; e.pop = e.pop(:); end
    M = mean(S.A, 3, 'omitnan');
    e.roi = interp1(S.rel(:), M.', t(:), 'linear', NaN).';                       % ROI x time
    if D.nROI == 1; e.roi = e.roi(:).'; end
    e.mv = [];  if ~isempty(S.mv); e.mv = interp1(S.mv.relg(:), mean(S.mv.res, 2, 'omitnan'), t(:), 'linear', NaN).'; end
    e.beh = struct();
    for b = fieldnames(S.beh).'; e.beh.(b{1}) = interp1(S.relg(:), mean(S.beh.(b{1}), 2, 'omitnan'), t(:), 'linear', NaN).'; end
    if is_task && T.has_lick
        hit = isfinite(T.first_lick);
        e.pop_hit = mean(e.pop(:, hit), 2, 'omitnan').';  e.pop_miss = mean(e.pop(:, ~hit), 2, 'omitnan').';  e.n_hit = sum(hit);  e.n_miss = sum(~hit);
    end
    e.bleb = [];  if ~isempty(S.bleb); e.bleb = interp1(S.rel(:), mean(S.bleb, 2, 'omitnan'), t(:), 'linear', NaN).'; end
    R.stim.(fk{i}) = e;
end
%% behaviour events
R.ev = struct();
ev = v4_pupil(D, G, Q, T);
for i = reshape(find(~use_s), 1, [])                                  % nor do dilations that follow a left-out trial
    ev.cls(ev.cls == on_key(i) & abs(ev.t - ev.lat - on_t(i)) < 1e-3) = "left out";
end
o = struct('win', Q.pupil_win, 'base', Q.pupil_base, 'resp', Q.pupil_resp, 'n_shift', Q.pupil_n_shift);
R.ev.pupil = pack(v4_events(G, Q, ev.t(ev.cls == "spontaneous"), o));              % grey periods only
R.ev.pupil_pause = pack(v4_events(G, Q, ev.t(ev.cls == "task pause"), o));
for k = ["flash", "fff", "bar", "loom_expand", "loom_recede", "square"]
    R.ev.(char("pupil_" + k)) = pack(v4_events(G, Q, ev.t(ev.cls == k), o));
end
A = v4_saccade_analysis(D, G, Q, on_t);
if ~isempty(A.events)
    r = A.groups.all;
    R.ev.saccade = struct('lags', A.lags, 'mean', r.mean, 'sem', r.sem, 'band', r.band, 'n', r.n, 'R', r.stats.after.obs, 'R_null', r.stats.after.chance, 'p', r.stats.after.p, 'W', single(A.events.W), 'unit', 'SD', ...
        'bleb', [], 'bleb_R', NaN);
    if ~isempty(A.bleb)
        R.ev.saccade.bleb = A.bleb.mean;
        R.ev.saccade.bleb_R = mean(A.bleb.mean(A.lags >= Q.sacc_after(1) - 1e-6 & A.lags <= Q.sacc_after(2) + 1e-6), 'omitnan');
    end
end
if is_task && T.has_lick
    R.ev.start = pack(v4_events(G, Q, T.sp_on, struct('win', Q.lick_win, 'base', Q.lick_base, 'resp', Q.lick_resp)));
    R.ev.start.what = 'licking starts';
else
    Mv = v4_movement(D, Q);
    R.ev.start = pack(v4_events(G, Q, Mv.t, struct('win', Q.start_win, 'base', Q.start_base, 'resp', Q.start_resp)));
    R.ev.start.what = 'movement starts';  R.ev.start.valid = Mv.valid;
end
R.ev.running = pack(v4_events(G, Q, v4_ball_onsets(G, Q, on_t), struct('win', Q.ball_win, 'base', Q.ball_base, 'resp', Q.ball_resp)));
%% lick classes
R.lick = struct();
if is_task && T.has_lick
    L = v4_lick_classes(D, G, T, Q);
    for c = fieldnames(L).'
        S = L.(c{1});
        R.lick.(c{1}) = struct('n', S.n, 'tau', S.tau, 'mean', mean(S.W, 1, 'omitnan'), 'sem', std(S.W, 0, 1, 'omitnan') ./ sqrt(max(1, sum(isfinite(S.W), 1))), 'W', single(S.W), 'bleb', []);
        if ~isempty(S.bleb_W); R.lick.(c{1}).bleb = mean(S.bleb_W, 1, 'omitnan'); end
    end
end
%% correlations with the shuffled control
C = v4_corr(D, G, Q, epochs);
R.xc = C.xc;  R.perroi = C.perroi;  R.bleb_perroi = C.bleb_perroi;
save(f, 'R', '-v7.3');
fprintf('%s: pooled results computed in %.0f s\n', D.short, toc(t0));
end

function p = pack(E)
p = struct('lags', E.lags, 'mean', [], 'sem', [], 'band', E.band, 'n', E.n, 'R', E.R, 'R_null', E.R_null, 'p', E.p, 'W', single(E.W), 'unit', 'dF/F', 'bleb', [], 'bleb_R', NaN);
if E.n > 0; p.mean = E.mean;  p.sem = E.sem; end
if ~isempty(E.bleb); p.bleb = E.bleb.mean;  p.bleb_R = E.bleb.R; end
end

function s = settings_stamp(P, session)
% every setting that changes a number (paths and drawing switches left out)
drop = {'repo', 'agg_dir', 'data_dir', 'db_dir', 'video_dirs', 'cache_dir', 'extras_dir', 'starts_csv', 'save_figs', 'fig_root', 'out_name', 'show_rejected', 'run_matched', 'n_rel', ...
    'show_block', 'match_n_shift', 'licks_n_null', 'bleb_dir', 'bleb_cache', 'bleb_pick_if_missing', 'trace_win', 'trace_win_s', 'trace_zoom_s', 'trace_n_roi', ...
    'odd_drop', 'odd_max', 'pupil_show_z', 'pool_no_whisk', 'pool_skip_blocks'};   % odd_*: only which ROIs figures 4 and 6 label; pupil_show_z, pool_no_whisk: drawing only
skip = v4_pool_skip(P, session);               % pool_skip_blocks enters the stamp only for the recordings it names (added below)
T = v4_bleb_picks(session, P);                 % new picks recompute the recording (read before the paths are dropped)
picks = '';  if ~isempty(T); picks = jsonencode([T.row(T.selected > 0), T.col(T.selected > 0)]); end
P = rmfield(P, intersect(drop, fieldnames(P)));
if ~isempty(skip); picks = [picks ' skip ' mat2str(skip)]; end
s = [jsonencode(orderfields(P)) picks ' v2'];  % change the tag when v4_pool_session stores something new
end
