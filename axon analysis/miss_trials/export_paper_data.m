% export_paper_data: everything the paper-style figure (fig_miss_dip.py) draws, from miss_scan.mat / miss_matched.mat / miss_matched_change.mat -> paper_miss_data.mat (v7, readable by scipy)
%   a  miss / hit traces of the three recordings with a drop (axon, whisking, licking, pupil on the 0.2 s grid)
%   b  population response 0-3 s of miss and hit in all eight level 2.5-3 recordings, with the shifted-onset chance range
%   c  miss events and their whisking + licking matched controls, aligned
%   d  the matching ladder, pooled over the three recordings (level and change outcome)
%   e  per-trial axon response and whisking change, three recordings
repo = 'C:\Users\rbondarenko\projects\2P_Scripts';
adir = fullfile(repo, 'axon analysis', 'plots', 'miss_trials');
load(fullfile(adir, 'miss_scan.mat'), 'ALL');
% strict = true (set before run): a miss is a trial with NO lick at all 0..3 s after the square onset; files get the suffix _strict
strict = exist('strict', 'var') && strict;
sfx = '';  mkey = 'miss';  if strict; sfx = '_strict';  mkey = 'nolick03'; end
L = load(fullfile(adir, ['miss_matched' sfx '.mat']), 'OUT');  OUT = L.OUT;
C = load(fullfile(adir, ['miss_matched_change' sfx '.mat']), 'OUT');  OUTC = C.OUT;
H = load(fullfile(adir, 'miss_matched.mat'), 'OUT');  OUTH = H.OUT;             % hit windows do not depend on the miss definition
drop3 = {'AnimalRB24_261104_1540', 'AnimalRB24_261105_1423', 'AnimalRB24_261105_1520'};
all8 = {'AnimalRB24_261104_1540', 'AnimalRB24_261105_1423', 'AnimalRB24_261105_1520', 'AnimalRB24_261106_1317', 'AnimalRB24_261109_1506', 'AnimalRB24_261111_1452', 'AnimalRB24_261111_1626', 'AnimalRB23_261112_1746'};
beh_names = {'whisk', 'lick', 'pupil', 'pad', 'loco'};
D = struct();

%% a: traces
t = ALL.(drop3{1}).R.miss.relg;
D.a_t = t(:);
for g = {'miss', 'hit'}
    for s = 1:3
        S = ALL.(drop3{s}).R.(iff_(strcmp(g{1}, 'miss'), mkey, g{1}));
        edges = [S.relg - 0.1, S.relg(end) + 0.1];  idx = discretize(S.rel(:), edges);  ok = ~isnan(idx);
        ax = nan(numel(t), S.n);
        for k = 1:S.n; ax(:, k) = accumarray(idx(ok), S.pop(ok, k), [numel(t) 1], @(x) mean(x, 'omitnan'), NaN); end
        D.(['a_axon_' g{1}])(:, s) = mean(ax, 2, 'omitnan');
        D.(['a_axonmv_' g{1}])(:, s) = mean(S.mv.res, 2, 'omitnan');
        for b = beh_names; D.(['a_' b{1} '_' g{1}])(:, s) = mean(S.beh.(b{1}), 2, 'omitnan'); end
        D.(['a_n_' g{1}])(s) = S.n;
        D.(['a_resp_' g{1}])(s) = S.null.obs;
        D.(['a_respmv_' g{1}])(s) = S.null_mv.obs;
    end
end
D.a_sessions = drop3;

%% b: all eight recordings
for g = {'miss', 'hit'}
    for s = 1:numel(all8)
        S = ALL.(all8{s}).R.(iff_(strcmp(g{1}, 'miss'), mkey, g{1}));
        D.(['b_obs_' g{1}])(s) = S.null.obs;  D.(['b_centre_' g{1}])(s) = S.null.centre;  D.(['b_lo_' g{1}])(s) = S.null.band(1);  D.(['b_hi_' g{1}])(s) = S.null.band(2);
        D.(['b_p_' g{1}])(s) = S.null.p;  D.(['b_n_' g{1}])(s) = S.n;
        D.(['b_mv_' g{1}])(s) = S.null_mv.obs;  D.(['b_pmv_' g{1}])(s) = S.null_mv.p;
    end
end
D.b_sessions = all8;
for s = 1:numel(all8); I = ALL.(all8{s}).info;  D.b_lw(s, :) = I.lw;  D.b_level(s) = I.gui_level;  D.b_short{s} = I.short; end %#ok<SAGROW>

%% c: events and matched controls (whisking + licking), per recording
D.c_tau = OUT.(drop3{1}).traces.tau(:);
for f = {'axon', 'whisk', 'lick', 'pupil', 'face'}
    for s = 1:3
        T_ = OUT.(drop3{s}).traces.(f{1});  m = T_.matched;
        D.(['c_' f{1} '_event'])(:, s) = mean(T_.event(m, :), 1, 'omitnan').';
        D.(['c_' f{1} '_ctrl'])(:, s) = mean(T_.ctrl(m, :), 1, 'omitnan').';
    end
end
for s = 1:3
    R = OUT.(drop3{s}).miss.whisk_lick;
    D.c_y_event(s) = R.y_event;  D.c_y_ctrl(s) = R.y_ctrl;  D.c_n_focal(s) = R.n_focal;  D.c_n_matched(s) = R.n_matched;
end

%% d: ladder
sets = {'lick', 'whisk', 'whisk_lick', 'whisk_lick_pupil', 'all'};
D.d_sets = sets;
for mode = {'level', 'change'}
    O = OUT;  if strcmp(mode{1}, 'change'); O = OUTC; end
    for si = 1:numel(sets)
        obs = nan(1, 3);  obn = obs;  nm = obs;  nf = obs;  Lm = inf;
        for s = 1:3
            R = O.(drop3{s}).miss.(sets{si});  obs(s) = R.matched;  obn(s) = R.naive;  nm(s) = R.n_matched;  nf(s) = R.n_focal;
            if ~isempty(R.null_matched); Lm = min(Lm, numel(R.null_matched)); end
        end
        pre = [mode{1} '_'];
        D.(['d_' pre 'per_rec'])(si, :) = obs;  D.(['d_' pre 'n_matched'])(si, :) = nm;  D.(['d_' pre 'n_focal'])(si, :) = nf;
        if any(~isfinite(obs)) || ~isfinite(Lm)
            D.(['d_' pre 'obs'])(si) = NaN;  D.(['d_' pre 'lo'])(si) = NaN;  D.(['d_' pre 'hi'])(si) = NaN;  D.(['d_' pre 'p'])(si) = NaN;
        else
            nul = zeros(Lm, 1);  nuln = zeros(Lm, 1);
            for s = 1:3; R = O.(drop3{s}).miss.(sets{si});  nul = nul + R.null_matched(1:Lm) / 3;  nuln = nuln + R.null_naive(1:Lm) / 3; end
            D.(['d_' pre 'obs'])(si) = mean(obs);  D.(['d_' pre 'lo'])(si) = prctile(nul, 2.5);  D.(['d_' pre 'hi'])(si) = prctile(nul, 97.5);
            D.(['d_' pre 'p'])(si) = (1 + sum(abs(nul - mean(nul)) >= abs(mean(obs) - mean(nul)))) / (1 + Lm);
            if si == 1
                D.(['d_' pre 'naive_obs']) = mean(obn);  D.(['d_' pre 'naive_lo']) = prctile(nuln, 2.5);  D.(['d_' pre 'naive_hi']) = prctile(nuln, 97.5);
                D.(['d_' pre 'naive_p']) = (1 + sum(abs(nuln - mean(nuln)) >= abs(mean(obn) - mean(nuln)))) / (1 + Lm);
                D.(['d_' pre 'naive_per_rec']) = obn;
            end
        end
    end
end
% the five recordings without a drop (level outcome), same pooling
other5 = all8(4:8);
for si = 1:numel(sets)
    obs = zeros(1, 5);  Lm = inf;
    for s = 1:5; R = OUT.(other5{s}).miss.(sets{si});  obs(s) = R.matched;  Lm = min(Lm, numel(R.null_matched)); end
    nul = zeros(Lm, 1);
    for s = 1:5; nul = nul + OUT.(other5{s}).miss.(sets{si}).null_matched(1:Lm) / 5; end
    D.d_other_obs(si) = mean(obs);  D.d_other_lo(si) = prctile(nul, 2.5);  D.d_other_hi(si) = prctile(nul, 97.5);
    D.d_other_p(si) = (1 + sum(abs(nul - mean(nul)) >= abs(mean(obs) - mean(nul)))) / (1 + Lm);
end
obn = zeros(1, 5);  for s = 1:5; obn(s) = OUT.(other5{s}).miss.lick.naive; end
D.d_other_naive = mean(obn);
% hits matched on whisking + licking (3 recordings), mean
D.d_hit_whisk_lick = arrayfun(@(s) OUTH.(drop3{s}).hit.whisk_lick.matched, 1:3);

%% e: per trial
for s = 1:3
    A = ALL.(drop3{s});  Ra = A.R.all;
    keep = true(numel(Ra.pop_amp), 1);
    if strict; keep = A.info.hit(:) | A.info.nolick(:); end          % misses that contain licks are neither hit nor strict miss
    D.(['e_amp_' num2str(s)]) = reshape(Ra.pop_amp(keep), [], 1);
    D.(['e_amp_mv_' num2str(s)]) = reshape(Ra.mv.res_amp(keep), [], 1);
    for b = {'whisk', 'pad', 'pupil', 'loco', 'lick'}; D.(['e_' b{1} '_' num2str(s)]) = reshape(Ra.ev.(b{1})(keep), [], 1); end
    D.(['e_hit_' num2str(s)]) = double(A.info.hit(keep));  D.(['e_hit_' num2str(s)]) = D.(['e_hit_' num2str(s)])(:);
    D.(['e_lvl_' num2str(s)]) = reshape(double(A.info.lvl(keep)), [], 1);
end
outf = fullfile(adir, ['paper_miss_data' sfx '.mat']);
save(outf, '-struct', 'D', '-v7');
fprintf('saved %s (%d fields)\n', outf, numel(fieldnames(D)));
fprintf('miss response 0-3 s (all eight):'); fprintf(' %+.3f (n %d, p %.3f)', [D.b_obs_miss; D.b_n_miss; D.b_p_miss]); fprintf('\n');
fprintf('ladder level (none, sets): %+.3f', D.d_level_naive_obs); fprintf(' %+.3f', D.d_level_obs); fprintf(' | p %.3f', D.d_level_naive_p); fprintf(' %.3f', D.d_level_p); fprintf('\n');
fprintf('ladder change (none, sets): %+.3f', D.d_change_naive_obs); fprintf(' %+.3f', D.d_change_obs); fprintf(' | p %.3f', D.d_change_naive_p); fprintf(' %.3f', D.d_change_p); fprintf('\n');
fprintf('other five: unmatched %+.3f, whisk+lick %+.3f (p %.3f)\n', D.d_other_naive, D.d_other_obs(3), D.d_other_p(3));

function v = iff_(c, a, b)
if c; v = a; else; v = b; end
end
