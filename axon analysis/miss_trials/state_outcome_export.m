% state_outcome_export: per trial, the ABSOLUTE (not baseline-subtracted) session-z arousal traces around the square onset, for 'does the state before the square predict hit vs ignore?'
%   (user 2026-12-17: arousal only; ideas 1 + 2 of the brainstorm)  -> plots/miss_trials/state_outcome.mat, read by state_outcome_stats.py
% per recording (all eight level 2.5-3 task recordings, same settings as miss_scan.m):
%   outcome  1 hit (task rule: lick in the lick window) | 2 ignore (miss AND no lick at all on..off the square) | 3 mistimed (miss with a lick in the square) ; imaged = trial ends before the last valid frame
%   traces on a 0.2 s grid from -10 to +12 s, session z: pupil (diameter), pad (face pad motion), whisk, loco (ball, NaN if not usable), jaw, lick (rate), axon (signal-like population, dF/F, NOT high-passed), noise (noise-like ROIs)
repo = 'C:\Users\rbondarenko\projects\2P_Scripts';
addpath(fullfile(repo, 'axon analysis', 'v4_functions'), repo, fullfile(repo, 'analysis_functions'), fullfile(repo, 'axon analysis'), fullfile(repo, 'axon analysis', 'miss_trials'));
outdir = fullfile(repo, 'axon analysis', 'plots', 'miss_trials');
P = v4_defaults();
P.blebs = 'off';  P.run_matched = false;  P.n_rel = 0;  P.save_figs = false;
P.dff_source = 'best';  P.roi_set = 'signal';
P.reward_rule = 'after_first_lick';
P.stim_win.square = [-5 12];  P.stim_base.square = [-3 -0.5];  P.stim_resp.square = [0 3];
P.lick_resp = [0 3];  P.lick_late = [3 8];  P.lick_base = [-3 -0.5];
P.grey_min_s = 20;  P.wait_ant_s = 3;
sessions = {'AnimalRB24_261104_1540', 'AnimalRB24_261105_1423', 'AnimalRB24_261105_1520', 'AnimalRB24_261106_1317', 'AnimalRB24_261109_1506', 'AnimalRB24_261111_1452', 'AnimalRB24_261111_1626', 'AnimalRB23_261112_1746'};
if exist('only', 'var') && ~isempty(only); sessions = only; end
nn = v4_num();
rel = -10:0.2:12;
OUT = struct();
for si = 1:numel(sessions)
    session = sessions{si};  key = matlab.lang.makeValidName(session);
    fprintf('\n=================== %s ===================\n', session);
    D = v4_load(session, P);  T = v4_task(D, P);  G = v4_signals(D, P);  G = v4_lick_signals(D, G, T, P);
    [G, t_end] = miss_fix_padded(D, G, P);
    dt = G.dt;  nT = T.n;
    hit = isfinite(T.first_lick(:));
    sqd = T.st_end(:) - T.on(:);
    nolick = true(nT, 1);  npre = zeros(nT, 1);  nsq = zeros(nT, 1);
    for t = 1:nT
        r = T.lick_t(T.lick_tr == t) - T.on(t);
        nolick(t) = ~any(r >= 0 & r <= sqd(t));  nsq(t) = sum(r >= 0 & r <= sqd(t));  npre(t) = sum(r >= -5 & r < -0.5);
    end
    outcome = zeros(nT, 1);  outcome(hit) = 1;  outcome(~hit & nolick) = 2;  outcome(~hit & ~nolick) = 3;
    imaged = T.on(:) + 3 <= t_end;
    S = struct('short', D.short, 'session', session, 'rel', rel, 'on', T.on(:), 'outcome', outcome, 'imaged', imaged, 'lvl', T.lvl(:), 'sub', T.sub(:), 'n_lick_pre5', npre, 'n_lick_sq', nsq, ...
        'first_lick', T.first_lick(:) - T.on(:), 'gui_level', T.lvl_gui, 'lw', T.lw, 'sq_dur', median(sqd), 'loco_ok', G.loco_ok, 'n_sel', numel(G.sel), 'n_noise', sum(G.noise));
    % previous trial end -> onset (the pre-onset window must stay after it)
    S.gap_prev = [inf; T.on(2:end) - T.tr1(1:end - 1)];
    S.gap_prev(1) = inf;
    streams = struct();
    streams.pupil = G.diam;
    for b = {'pad', 'whisk', 'jaw', 'lick'}
        if isfield(G.beh, b{1}); streams.(b{1}) = G.beh.(b{1}); else; streams.(b{1}) = nan(1, G.nb); end
    end
    if G.loco_ok && isfield(G.beh, 'loco'); streams.loco = G.beh.loco; else; streams.loco = nan(1, G.nb); end
    streams.axon = G.pop;
    if ~isempty(G.noisepop); streams.noise = G.noisepop; else; streams.noise = nan(1, G.nb); end
    idx = floor((T.on(:) + rel - G.e0) / dt) + 1;  ok = idx >= 1 & idx <= G.nb;
    for f = fieldnames(streams).'
        v = nn.zs(double(streams.(f{1})(:)).');
        V = nan(size(idx));  V(ok) = v(idx(ok));
        S.(['tr_' f{1}]) = V;
        S.(['fin_' f{1}]) = mean(isfinite(v));
    end
    % real units for the trace figure: axon population dF/F (not z-scored) and lick rate (licks / s)
    for f = {'axon', 'lick'}
        v = double(streams.(f{1})(:)).';
        V = nan(size(idx));  V(ok) = v(idx(ok));
        S.(['raw_' f{1}]) = V;
    end
    OUT.(key) = S;
    fprintf('%d trials | hit %d ignore %d mistimed %d | imaged %d | loco_ok %d | finite pupil %.2f pad %.2f whisk %.2f noise ROIs %d\n', nT, sum(outcome == 1), sum(outcome == 2), sum(outcome == 3), sum(imaged), G.loco_ok, S.fin_pupil, S.fin_pad, S.fin_whisk, sum(G.noise));
    save(fullfile(outdir, 'state_outcome.mat'), 'OUT', '-v7');
end
save(fullfile(outdir, 'state_outcome.mat'), 'OUT', '-v7');
fprintf('\nALL DONE\n');
