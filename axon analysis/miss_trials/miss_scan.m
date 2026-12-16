% miss_scan: for every level 2.5-3 square-task recording, the figure's statistics (population response 0..3 s, shifted-onset null,
% movement removed) for all / hit / miss / no-lick-at-all trials.  Same functions and settings as axon_analysis_task_analysis_V2.
repo = 'C:\Users\rbondarenko\projects\2P_Scripts';
addpath(fullfile(repo, 'axon analysis', 'v4_functions'), repo, fullfile(repo, 'analysis_functions'), fullfile(repo, 'axon analysis'));
outdir = fullfile(repo, 'axon analysis', 'plots', 'miss_trials');
P = v4_defaults();
P.blebs = 'off';  P.run_matched = false;  P.n_rel = 0;  P.save_figs = false;
P.dff_source = 'best';  P.roi_set = 'signal';
P.reward_rule = 'after_first_lick';
P.stim_win.square = [-5 12];  P.stim_base.square = [-3 -0.5];  P.stim_resp.square = [0 3];
P.lick_resp = [0 3];  P.lick_late = [3 8];  P.lick_base = [-3 -0.5];
P.grey_min_s = 20;  P.wait_ant_s = 3;

sessions = {'AnimalRB24_261105_1423', 'AnimalRB24_261105_1520', 'AnimalRB24_261106_1317', 'AnimalRB24_261109_1506', 'AnimalRB24_261104_1540', ...
            'AnimalRB24_261111_1452', 'AnimalRB24_261111_1626', 'AnimalRB23_261112_1746'};
if exist('only', 'var') && ~isempty(only); sessions = only; end
ALL = struct();
if exist('only', 'var') && ~isempty(only) && isfile(fullfile(outdir, 'miss_scan.mat')); L_ = load(fullfile(outdir, 'miss_scan.mat'), 'ALL'); ALL = L_.ALL; end
for si = 1:numel(sessions)
    session = sessions{si};
    key = matlab.lang.makeValidName(session);
    fprintf('\n=================== %s ===================\n', session);
    try
        t0 = tic;
        D = v4_load(session, P);
        T = v4_task(D, P);
        G = v4_signals(D, P);
        G = v4_lick_signals(D, G, T, P);
        [G, t_end] = miss_fix_padded(D, G, P);
        D.X.on_t = T.on;
        on_t = T.on;  on_key = repmat("square", T.n, 1);  on_blk = T.sub;  spans = [T.sub_t0, min(T.sub_t1, t_end)];
        hit = isfinite(T.first_lick);
        % no lick at all 0..3 s after the onset (lick clock of the task)
        nolick = true(T.n, 1);
        for t = 1:T.n
            rel = T.lick_t(T.lick_tr == t) - T.on(t);
            nolick(t) = ~any(rel >= 0 & rel <= 3);
        end
        lv = T.lvl(:);
        grp = struct('all', true(T.n, 1), 'hit', hit, 'miss', ~hit, 'nolick03', nolick, 'miss_L3', ~hit & lv == 3, 'miss_L2', ~hit & lv == 2, ...
                     'hit_L3', hit & lv == 3, 'hit_L2', hit & lv == 2);
        Rr = struct();
        for g = fieldnames(grp).'
            m = grp.(g{1}) & T.on(:) + P.stim_resp.square(2) <= t_end;     % trials without imaging (partial recording) left out
            fprintf('--- %s: %d trials\n', g{1}, sum(m));
            if sum(m) < P.stim_min_trials; continue; end
            R = v4_stim(D, G, P, on_t(m), on_key(m), on_blk(m), spans);
            S = R.square;  S = rmfield(S, 'A');
            S.sel_amp = mean(S.amp(G.sel, :), 2, 'omitnan');       % per signal-like ROI, mean over trials
            S.idx = find(m);
            Rr.(g{1}) = S;
        end
        info = struct('session', session, 'short', D.short, 'n_trials', T.n, 'n_hit', sum(hit), 'n_miss', sum(~hit), 'n_nolick', sum(nolick), ...
            'lvl', lv, 'hit', hit, 'nolick', nolick, 'sub', T.sub, 'lw', T.lw, 'rdel', T.rdel, 'gui_level', T.lvl_gui, 'n_sel', sum(G.sel), 'n_roi', D.nROI, ...
            'loco_ok', G.loco_ok, 'loco_note', G.loco_note, 'on', T.on, 'secs', toc(t0));
        ALL.(key) = struct('info', info, 'R', Rr);
        fprintf('%s done in %.0f s\n', session, toc(t0));
        save(fullfile(outdir, 'miss_scan.mat'), 'ALL', '-v7.3');
    catch ME
        fprintf(2, 'FAILED %s: %s\n', session, getReport(ME));
        ALL.(key) = struct('error', ME.message);
    end
end
save(fullfile(outdir, 'miss_scan.mat'), 'ALL', '-v7.3');
fprintf('\nALL DONE\n');
