% export_lick_data: per-trial lick data of the level 2.5-3 recordings for the raster / miss-type figure (fig_miss_types.py) -> plots/miss_trials/lick_data.mat
%   per recording: trial onsets, outcome by the task's definition, lick window, trial level, pump (kind, time), time-outs, every lick relative to its trial's square onset
repo = 'C:\Users\rbondarenko\projects\2P_Scripts';
addpath(fullfile(repo, 'axon analysis', 'v4_functions'), repo, fullfile(repo, 'analysis_functions'), fullfile(repo, 'axon analysis'));
adir = fullfile(repo, 'axon analysis', 'plots', 'miss_trials');
P = v4_defaults();  P.blebs = 'off';  P.run_matched = false;  P.n_rel = 0;  P.save_figs = false;  P.reward_rule = 'after_first_lick';
sessions = {'AnimalRB24_261104_1540', 'AnimalRB24_261105_1423', 'AnimalRB24_261105_1520', 'AnimalRB24_261106_1317', 'AnimalRB24_261109_1506', 'AnimalRB24_261111_1452', 'AnimalRB24_261111_1626', 'AnimalRB23_261112_1746'};
if exist('only', 'var') && ~isempty(only); sessions = only; end
LD = struct();
for si = 1:numel(sessions)
    session = sessions{si};  key = matlab.lang.makeValidName(session);
    fprintf('%s ... ', session);
    D = v4_load(session, P);  T = v4_task(D, P);
    hit = isfinite(T.first_lick);
    rel = T.lick_t - T.on(T.lick_tr);
    waits = T.waits;  waits(waits < 0) = 0;
    S = struct('short', D.short, 'n', T.n, 'on', T.on, 'tr0', T.tr0, 'st_end', T.st_end, 'tr1', T.tr1, 'sub', T.sub, 'lvl', T.lvl, 'hit', hit, 'first_lick', T.first_lick - T.on, ...
        'lw', T.lw, 'rdel', T.rdel, 'rew_t', T.rew_t - T.on, 'rew_kind', T.rew_kind, 'n_to', double(T.n_to(:)), 'wait_s', sum(waits, 2), 'lick_rel', rel, 'lick_trial', T.lick_tr, ...
        'gui_level', T.lvl_gui, 'has_level_hist', isfield(D.S(1), 'levelHistory'));
    LD.(key) = S;
    fprintf('%d trials, %d hits, square %.1f s, lick window %g-%g s\n', T.n, sum(hit), median(T.st_end - T.on), T.lw);
end
save(fullfile(adir, 'lick_data.mat'), 'LD', '-v7');
fprintf('saved\n');
