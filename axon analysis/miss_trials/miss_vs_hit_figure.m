% miss_vs_hit_figure: average of the miss trials of the three recordings with an axon drop (1540, 1423, 1520) next to the hit trials of the same recordings.
% Every recording counts once (mean of the recordings' trial means).  Needs plots/miss_trials/miss_scan.mat (miss_scan.m).
% Also: label permutation of miss against hit (within sub-sessions) on the 0-3 s population response, raw / movement removed / adjusted for the trial's behaviour.
repo = 'C:\Users\rbondarenko\projects\2P_Scripts';
adir = fullfile(repo, 'axon analysis', 'plots', 'miss_trials');
load(fullfile(adir, 'miss_scan.mat'), 'ALL');
sess = {'AnimalRB24_261104_1540', 'AnimalRB24_261105_1423', 'AnimalRB24_261105_1520'};
grp = {'miss', 'hit'};
rows = {'whisk', 'whisking'; 'pad', 'face pad motion'; 'pupil', 'pupil'; 'loco', 'ball speed'; 'lick', 'licking'};
C_AX = [0.10 0.28 0.62];  C_MV = [0.00 0.55 0.50];  C_BEH = [0.15 0.15 0.15];  C_LICK = [0.55 0.33 0.10];  C_WIN = [0.93 0.93 0.93];  C_THIN = [0.72 0.72 0.72];
nS = numel(sess);
t = ALL.(sess{1}).R.miss.relg;

%% traces: [time x recording]
M = struct();
for g = grp
    G_ = g{1};  M.(G_).ax = nan(numel(t), nS);  M.(G_).mv = M.(G_).ax;  M.(G_).obs = nan(1, nS);  M.(G_).obs_mv = nan(1, nS);  M.(G_).n = zeros(1, nS);
    for r = rows(:, 1).'; M.(G_).(r{1}) = nan(numel(t), nS); end
    for s = 1:nS
        S = ALL.(sess{s}).R.(G_);
        edges = [S.relg - 0.1, S.relg(end) + 0.1];  idx = discretize(S.rel(:), edges);  ok = ~isnan(idx);
        ax = nan(numel(t), S.n);
        for k = 1:S.n; ax(:, k) = accumarray(idx(ok), S.pop(ok, k), [numel(t) 1], @(x) mean(x, 'omitnan'), NaN); end
        M.(G_).ax(:, s) = mean(ax, 2, 'omitnan');  M.(G_).mv(:, s) = mean(S.mv.res, 2, 'omitnan');
        for r = rows(:, 1).'; M.(G_).(r{1})(:, s) = mean(S.beh.(r{1}), 2, 'omitnan'); end
        M.(G_).obs(s) = S.null.obs;  M.(G_).obs_mv(s) = S.null_mv.obs;  M.(G_).n(s) = S.n;
    end
end

%% label permutation (miss vs hit) on the per-trial 0-3 s amplitude, labels shuffled inside the sub-sessions
rng(7);  nperm = 20000;
Tr = cell(1, nS);
for s = 1:nS
    A = ALL.(sess{s});  Aall = A.R.all;
    tr = struct('hit', A.info.hit(:), 'sub', A.info.sub(:), 'amp', Aall.pop_amp(:), 'amp_mv', Aall.mv.res_amp(:));
    tr.X = [Aall.ev.whisk(:), Aall.ev.pad(:), Aall.ev.pupil(:), Aall.ev.loco(:)];
    Tr{s} = tr;
end
fprintf('\nmiss minus hit, mean of the three recordings (each recording once), label permutation inside sub-sessions, %d permutations\n', nperm);
for which = {'amp', 'amp_mv'}
    obs = zeros(1, nS);
    for s = 1:nS; tr = Tr{s};  obs(s) = mean(tr.(which{1})(~tr.hit), 'omitnan') - mean(tr.(which{1})(tr.hit), 'omitnan'); end
    nul = zeros(nperm, 1);
    for p = 1:nperm
        d = zeros(1, nS);
        for s = 1:nS
            tr = tr_perm(Tr{s});  d(s) = mean(tr.(which{1})(~tr.hit), 'omitnan') - mean(tr.(which{1})(tr.hit), 'omitnan');
        end
        nul(p) = mean(d);
    end
    pv = (1 + sum(abs(nul) >= abs(mean(obs)))) / (nperm + 1);
    fprintf('  %-7s per recording %s | mean %+.3f dF/F | null 95%% [%+.3f, %+.3f] | p %.4f\n', which{1}, sprintf('%+.3f ', obs), mean(obs), prctile(nul, 2.5), prctile(nul, 97.5), pv);
    if strcmp(which{1}, 'amp'); STAT.raw = mean(obs); STAT.p_raw = pv; else; STAT.mv = mean(obs); STAT.p_mv = pv; end
end
% adjusted for the behaviour of every trial (whisking, face, pupil, ball change in 0-3 s), recording-specific intercepts
[bm, bx] = fit_adj(Tr);
nul = zeros(5000, 1);
for p = 1:numel(nul); T2 = cellfun(@tr_perm, Tr, 'UniformOutput', false);  nul(p) = fit_adj(T2); end
pv = (1 + sum(abs(nul) >= abs(bm))) / (numel(nul) + 1);
fprintf('  adjusted for the trial''s behaviour: miss coefficient %+.3f dF/F (null 95%% [%+.3f, %+.3f], p %.4f); dF/F per SD of whisking %+.3f, face %+.3f, pupil %+.3f, ball %+.3f\n', bm, prctile(nul, 2.5), prctile(nul, 97.5), pv, bx);
STAT.adj = bm;  STAT.p_adj = pv;
for s = 1:nS
    tr = Tr{s};  ok = all(isfinite(tr.X), 2) & isfinite(tr.amp);
    c = corr(tr.amp(ok), tr.X(ok, :));
    fprintf('  %s: trials %d (miss %d), r(axon response, behaviour change) whisk %+.2f pad %+.2f pupil %+.2f ball %+.2f\n', ALL.(sess{s}).info.short, sum(ok), sum(ok & ~tr.hit), c);
end

%% figure
ms = @(X) mean(X, 2, 'omitnan');
yl = zeros(1 + size(rows, 1), 2);
for r = 0:size(rows, 1)
    lo = inf;  hi = -inf;
    for g = grp
        if r == 0; X = [M.(g{1}).ax, M.(g{1}).mv]; else; X = M.(g{1}).(rows{r, 1}); end
        lo = min([lo; X(:)]);  hi = max([hi; X(:)]);
    end
    pad = 0.08 * (hi - lo);  yl(r + 1, :) = [min(lo - pad, -0.02 * (hi - lo)), max(hi + pad, 0.02 * (hi - lo))];
end
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 0.3 6.6 10.4]);
left = 0.14;  right = 0.02;  gap = 0.03;  wcol = (1 - left - right - gap) / 2;
hts = [2.2 repmat(1, 1, size(rows, 1))];  hts = hts / sum(hts);
top = 0.865;  bot = 0.075;  vg = 0.012;  tot = top - bot - vg * numel(hts);
for r = 0:size(rows, 1)
    h = hts(r + 1) * tot;  y0 = top - sum(hts(1:r + 1)) * tot - r * vg;
    for c = 1:2
        G_ = grp{c};
        a = axes('Position', [left + (c - 1) * (wcol + gap), y0, wcol, h], 'Box', 'off', 'TickDir', 'out', 'FontSize', 7, 'LineWidth', 0.6);  hold(a, 'on');
        patch(a, [0 3 3 0], yl(r + 1, [1 1 2 2]), C_WIN, 'EdgeColor', 'none');
        yline(a, 0, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 0.6);  xline(a, 0, '--', 'Color', [0.4 0.4 0.4], 'LineWidth', 0.6);
        if r == 0
            plot(a, t, M.(G_).ax, '-', 'Color', C_THIN, 'LineWidth', 0.6);
            h1 = plot(a, t, ms(M.(G_).ax), '-', 'Color', C_AX, 'LineWidth', 1.6);
            h2 = plot(a, t, ms(M.(G_).mv), '-', 'Color', C_MV, 'LineWidth', 1.6);
            if c == 1; legend(a, [h1 h2], {'30 s high-passed', 'movement removed'}, 'FontSize', 6.5, 'Box', 'off', 'Location', 'southwest'); end
            title(a, {sprintf('%s trials (%s)', G_, strjoin(arrayfun(@(n) sprintf('%d', n), M.(G_).n, 'UniformOutput', false), ' + ')), ...
                sprintf('0-3 s: %+.3f dF/F (%s)', mean(M.(G_).obs), strjoin(arrayfun(@(v) sprintf('%+.2f', v), M.(G_).obs, 'UniformOutput', false), ' ')), ...
                sprintf('movement removed: %+.3f', mean(M.(G_).obs_mv))}, 'FontSize', 7, 'FontWeight', 'normal');
            if c == 1; ylabel(a, 'axon population, dF/F', 'FontSize', 7.5); end
        else
            col = C_BEH;  if strcmp(rows{r, 1}, 'lick'); col = C_LICK; end
            plot(a, t, M.(G_).(rows{r, 1}), '-', 'Color', C_THIN, 'LineWidth', 0.6);
            plot(a, t, ms(M.(G_).(rows{r, 1})), '-', 'Color', col, 'LineWidth', 1.6);
            if c == 1; ylabel(a, {rows{r, 2}, '(SD change)'}, 'FontSize', 7.5); end
        end
        xlim(a, [-5 12]);  ylim(a, yl(r + 1, :));
        if r < size(rows, 1); set(a, 'XTickLabel', []); else; xlabel(a, 's from square onset', 'FontSize', 7.5); end
        if c > 1; set(a, 'YTickLabel', []); end
    end
end
annotation(fig, 'textbox', [0.01 0.925 0.98 0.07], 'String', SUPTITLE_(STAT), 'EdgeColor', 'none', 'FitBoxToText', 'off', 'FontSize', 9, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
annotation(fig, 'textbox', [0.01 0.0 0.98 0.055], 'String', {'Thick = mean of the three recordings (RB24 11-04 1540, 11-05 1423, 11-05 1520; each recording counts once), thin grey = each recording.', ...
    'Hit / miss = the task''s own definition. Grey band = response window 0-3 s; baseline -3..-0.5 s subtracted. Trial numbers in the titles are 1540 + 1423 + 1520.', 'p = hit / miss labels shuffled inside the sub-sessions (20000 times), mean over the three recordings; adjusted = trial-wise regression on whisking, face, pupil and ball change in 0-3 s.'}, ...
    'EdgeColor', 'none', 'FitBoxToText', 'off', 'FontSize', 6.5, 'Color', [0.35 0.35 0.35], 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
exportgraphics(fig, fullfile(adir, 'miss_vs_hit_pooled.png'), 'Resolution', 220);
fprintf('saved %s\n', fullfile(adir, 'miss_vs_hit_pooled.png'));

function s = SUPTITLE_(ST)
s = {'Misses and hits of the three recordings with an axon drop (mean of the recordings)', ...
     sprintf('miss minus hit, axon 0-3 s: %+.3f dF/F (%s)', ST.raw, pf_(ST.p_raw)), ...
     sprintf('movement removed %+.3f (%s)  |  adjusted for each trial''s behaviour %+.3f (%s)', ST.mv, pf_(ST.p_mv), ST.adj, pf_(ST.p_adj))};
end

function s = pf_(p)
if p < 0.001; s = 'p < 0.001'; else; s = sprintf('p %.3f', p); end
end

function tr = tr_perm(tr)
% shuffle hit / miss inside every sub-session
for b = unique(tr.sub).'
    j = find(tr.sub == b);  tr.hit(j) = tr.hit(j(randperm(numel(j))));
end
end

function [bm, bx] = fit_adj(Tr)
% pooled least squares: axon response ~ miss + behaviour change (whisking, face, pupil, ball; z-scored per recording), recording-specific intercepts
Y = [];  X = [];  m = [];
for s = 1:numel(Tr)
    tr = Tr{s};  ok = all(isfinite(tr.X), 2) & isfinite(tr.amp);
    x = tr.X(ok, :);  x = (x - mean(x, 1)) ./ std(x, 0, 1);
    y = tr.amp(ok);  y = y - mean(y);  mm = double(~tr.hit(ok));  mm = mm - mean(mm);
    Y = [Y; y]; X = [X; x]; m = [m; mm]; %#ok<AGROW>
end
b = [m, X] \ Y;
bm = b(1);  bx = b(2:end).';
end
