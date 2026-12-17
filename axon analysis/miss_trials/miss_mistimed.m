% miss_mistimed: old-rule misses split by what the mouse did in the square (user 2026-12-17: 'strict miss, no lick, vs a miss that still licked at a time that did not count')
%   hit      = lick inside the lick window (task rule)
%   nolick   = miss AND no lick at all on..off the square                    ("ignore")
%   mistimed = miss BUT at least one lick on..off the square (all outside the lick window)
% Same functions and settings as miss_scan.m.  Only recordings with >= 5 trials in both miss groups are run (in practice 11-04 1540: lick window 1.1-2 s of a 2 s square).
% -> plots/miss_trials/miss_mistimed.mat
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
sessions = {'AnimalRB24_261104_1540'};
if exist('only', 'var') && ~isempty(only); sessions = only; end
nperm = 10000;
OUT = struct();
for si = 1:numel(sessions)
    session = sessions{si};  key = matlab.lang.makeValidName(session);
    fprintf('\n=================== %s ===================\n', session);
    D = v4_load(session, P);  T = v4_task(D, P);  G = v4_signals(D, P);  G = v4_lick_signals(D, G, T, P);
    [G, t_end] = miss_fix_padded(D, G, P);
    D.X.on_t = T.on;
    on_t = T.on;  on_key = repmat("square", T.n, 1);  on_blk = T.sub;  spans = [T.sub_t0, min(T.sub_t1, t_end)];
    hit = isfinite(T.first_lick);
    sqd = T.st_end(:) - T.on(:);
    nl_sq = true(T.n, 1);  nl_all = zeros(T.n, 1);  nl_pre = zeros(T.n, 1);  nl_early = zeros(T.n, 1);
    for t = 1:T.n
        rel = T.lick_t(T.lick_tr == t) - T.on(t);
        nl_sq(t) = ~any(rel >= 0 & rel <= sqd(t));
        nl_all(t) = sum(rel >= 0 & rel <= sqd(t));
        nl_pre(t) = sum(rel >= -2 & rel < 0);
        nl_early(t) = sum(rel >= 0 & rel < T.lw(1));
    end
    imaged = T.on(:) + P.stim_resp.square(2) <= t_end;
    grp = struct('hit', hit(:) & imaged, 'nolick', ~hit(:) & nl_sq & imaged, 'mistimed', ~hit(:) & ~nl_sq & imaged);
    fprintf('trials %d, imaged %d | hit %d, nolick %d, mistimed %d (lick window %g-%g s, square %.2f s)\n', T.n, sum(imaged), sum(grp.hit), sum(grp.nolick), sum(grp.mistimed), T.lw, median(sqd));
    if sum(grp.nolick) < 5 || sum(grp.mistimed) < 5; fprintf('  too few trials in one miss group -> skipped\n'); continue; end
    Rr = struct();
    for g = fieldnames(grp).'
        m = grp.(g{1});
        R = v4_stim(D, G, P, on_t(m), on_key(m), on_blk(m), spans);
        S = R.square;  S = rmfield(S, 'A');  S.idx = find(m);
        Rr.(g{1}) = S;
        fprintf('%-9s n %2d | axon 0-3 s %+.3f (p %.3f) | movement removed %+.3f (p %.3f)\n', g{1}, S.n, S.null.obs, S.null.p, S.null_mv.obs, S.null_mv.p);
    end
    OUT.(key).R = Rr;  OUT.(key).grp = grp;  OUT.(key).nl_all = nl_all;  OUT.(key).nl_pre = nl_pre;  OUT.(key).nl_early = nl_early;  OUT.(key).lvl = T.lvl;
    OUT.(key).rew_kind = T.rew_kind;  OUT.(key).sub = T.sub;  OUT.(key).short = D.short;
    % per-trial comparison of the two miss groups (labels shuffled within sub-sessions among the misses)
    A = Rr.nolick;  B = Rr.mistimed;
    for nm = {'pop_amp', 'mv'}
        if strcmp(nm{1}, 'pop_amp'); xa = A.pop_amp(:); xb = B.pop_amp(:); else; xa = A.mv.res_amp(:); xb = B.mv.res_amp(:); end
        x = [xa; xb];  lab = [true(numel(xa), 1); false(numel(xb), 1)];  sb = [on_blk(A.idx); on_blk(B.idx)];  sb = sb(:);
        obs = mean(x(lab), 'omitnan') - mean(x(~lab), 'omitnan');
        rng(1);  nulld = zeros(nperm, 1);
        for k = 1:nperm
            l2 = lab;
            for b = unique(sb).'
                j = find(sb == b);  l2(j) = lab(j(randperm(numel(j))));
            end
            nulld(k) = mean(x(l2), 'omitnan') - mean(x(~l2), 'omitnan');
        end
        pp = (1 + sum(abs(nulld) >= abs(obs))) / (nperm + 1);
        fprintf('  nolick minus mistimed (%s): %+.3f  (nolick %+.3f +- %.3f, mistimed %+.3f +- %.3f), permutation p %.3f\n', nm{1}, obs, mean(xa, 'omitnan'), std(xa, 'omitnan') / sqrt(numel(xa)), mean(xb, 'omitnan'), std(xb, 'omitnan') / sqrt(numel(xb)), pp);
        OUT.(key).diff.(nm{1}) = struct('obs', obs, 'p', pp, 'xa', xa, 'xb', xb);
    end
    % behaviour per group: change 0-3 s vs -3..-0.5 s (SD units of the viewer traces), and the level before the onset
    fprintf('  behaviour (0-3 s change | level before the onset):\n');
    for b = fieldnames(Rr.hit.ev).'
        fprintf('    %-6s', b{1});
        for g = {'hit', 'nolick', 'mistimed'}
            fprintf(' | %-8s %+.2f (pre %+.2f)', g{1}, mean(Rr.(g{1}).ev.(b{1}), 'omitnan'), mean(Rr.(g{1}).pre.(b{1}), 'omitnan'));
        end
        fprintf('\n');
    end
    fprintf('  licks on..off the square, mistimed: median %g (range %g-%g); in the 2 s before the onset: nolick %.1f, mistimed %.1f, hit %.1f\n', median(nl_all(grp.mistimed)), min(nl_all(grp.mistimed)), max(nl_all(grp.mistimed)), mean(nl_pre(grp.nolick)), mean(nl_pre(grp.mistimed)), mean(nl_pre(grp.hit)));
    fprintf('  trial level: nolick L2 %d L3 %d | mistimed L2 %d L3 %d | pump by the script rule: nolick %d, mistimed %d\n', sum(T.lvl(grp.nolick) == 2), sum(T.lvl(grp.nolick) == 3), sum(T.lvl(grp.mistimed) == 2), sum(T.lvl(grp.mistimed) == 3), sum(T.rew_kind(grp.nolick) > 0), sum(T.rew_kind(grp.mistimed) > 0));
    save(fullfile(outdir, 'miss_mistimed.mat'), 'OUT', '-v7.3');
end
save(fullfile(outdir, 'miss_mistimed.mat'), 'OUT', '-v7.3');
fprintf('\nDONE\n');
