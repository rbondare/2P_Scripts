% miss_matched_figure: figures + table from plots/miss_trials/miss_matched.mat (written by miss_matched.m)
%   miss_matched_traces.png     miss events and their matched controls (whisking + licking) on the same time axis, axon and behaviour
%   miss_matched_estimates.png  axon level of the miss windows minus matched controls, for the ladder of feature sets, per recording and pooled
%   miss_matched_table.csv      the numbers
repo = 'C:\Users\rbondarenko\projects\2P_Scripts';
adir = fullfile(repo, 'axon analysis', 'plots', 'miss_trials');
load(fullfile(adir, 'miss_matched.mat'), 'OUT');
drop3 = {'AnimalRB24_261104_1540', 'AnimalRB24_261105_1423', 'AnimalRB24_261105_1520'};
other5 = {'AnimalRB24_261106_1317', 'AnimalRB24_261109_1506', 'AnimalRB24_261111_1452', 'AnimalRB24_261111_1626', 'AnimalRB23_261112_1746'};
setn = {'lick', 'whisk', 'whisk_lick', 'whisk_lick_pupil', 'all'};
setl = {'licking only', 'whisking only', 'whisking + licking', 'whisking + licking + pupil state', 'every behaviour + pupil state'};
C_EV = [0.10 0.28 0.62];  C_CT = [0.88 0.47 0.08];  C_INK = [0.15 0.15 0.15];  C_WIN = [0.93 0.93 0.93];

%% pooled estimates: mean over recordings, chance = mean of the recordings' independent shifted-design draws
pool = @(keys, st, cl) pool_(OUT, keys, st, cl);

%% ---- figure 1: traces
rows = {'axon', 'axon population (30 s high-passed, dF/F)'; 'whisk', 'whisking (SD)'; 'lick', 'licking (SD)'; 'face', 'face pad motion (SD)'; 'pupil', 'pupil (SD)'; 'loco', 'ball speed (SD)'};
nC = numel(drop3) + 1;
tau = OUT.(drop3{1}).traces.tau;
agg = struct();
for r = 1:size(rows, 1)
    f = rows{r, 1};
    for s = 1:numel(drop3)
        T_ = OUT.(drop3{s}).traces.(f);  m = T_.matched;
        agg.(f).ev{s} = T_.event(m, :);  agg.(f).ct{s} = T_.ctrl(m, :);
    end
end
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 0.3 9.4 10.2]);
left = 0.085;  right = 0.015;  gap = 0.022;  wcol = (1 - left - right - (nC - 1) * gap) / nC;
hts = [2.0 repmat(1, 1, size(rows, 1) - 1)];  hts = hts / sum(hts);
top = 0.865;  bot = 0.075;  vg = 0.012;  tot = top - bot - vg * numel(hts);
yl = zeros(size(rows, 1), 2);
for r = 1:size(rows, 1)
    f = rows{r, 1};  lo = inf;  hi = -inf;
    for s = 1:numel(drop3)
        for q = 1:2
            if q == 1; X = agg.(f).ev{s}; else; X = agg.(f).ct{s}; end
            m = mean(X, 1, 'omitnan');  e = std(X, 0, 1, 'omitnan') ./ sqrt(max(1, sum(isfinite(X), 1)));
            lo = min([lo, m - e]);  hi = max([hi, m + e]);
        end
    end
    pad = 0.08 * (hi - lo);  yl(r, :) = [lo - pad, hi + pad];
end
for r = 1:size(rows, 1)
    f = rows{r, 1};
    h = hts(r) * tot;  y0 = top - sum(hts(1:r)) * tot - (r - 1) * vg;
    for c = 1:nC
        a = axes('Position', [left + (c - 1) * (wcol + gap), y0, wcol, h], 'Box', 'off', 'TickDir', 'out', 'FontSize', 7, 'LineWidth', 0.6);  hold(a, 'on');
        patch(a, [0 3 3 0], yl(r, [1 1 2 2]), C_WIN, 'EdgeColor', 'none');
        yline(a, 0, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 0.6);  xline(a, 0, '--', 'Color', [0.4 0.4 0.4], 'LineWidth', 0.6);
        for q = 1:2
            if q == 1; col = C_EV;  if r > 1; col = C_INK; end; else; col = C_CT; end
            if c <= numel(drop3)
                if q == 1; X = agg.(f).ev{c}; else; X = agg.(f).ct{c}; end
                m = mean(X, 1, 'omitnan');  e = std(X, 0, 1, 'omitnan') ./ sqrt(max(1, sum(isfinite(X), 1)));
            else
                MM = zeros(numel(drop3), numel(tau));
                for s = 1:numel(drop3); if q == 1; MM(s, :) = mean(agg.(f).ev{s}, 1, 'omitnan'); else; MM(s, :) = mean(agg.(f).ct{s}, 1, 'omitnan'); end; end
                m = mean(MM, 1);  e = std(MM, 0, 1) ./ sqrt(numel(drop3));
            end
            fill(a, [tau fliplr(tau)], [m - e, fliplr(m + e)], col, 'FaceAlpha', 0.20, 'EdgeColor', 'none');
            hh(q) = plot(a, tau, m, '-', 'Color', col, 'LineWidth', 1.3); %#ok<SAGROW>
        end
        if r == 1
            if c <= numel(drop3)
                R_ = OUT.(drop3{c}).miss.whisk_lick;
                title(a, {sprintf('%s | %d misses, %d matched', OUT.(drop3{c}).short, R_.n_focal, R_.n_matched), sprintf('0-3 s: events %+.3f, controls %+.3f', R_.y_event, R_.y_ctrl), ...
                    sprintf('difference %+.3f (chance %+.3f to %+.3f)', R_.matched, R_.null_lo, R_.null_hi)}, 'FontSize', 6.6, 'FontWeight', 'normal');
            else
                P_ = pool(drop3, 'whisk_lick', 'miss');
                title(a, {'mean of the three recordings', sprintf('events %+.3f, controls %+.3f', P_.y_event, P_.y_ctrl), sprintf('difference %+.3f (chance %+.3f to %+.3f)', P_.obs, P_.lo, P_.hi)}, 'FontSize', 6.6, 'FontWeight', 'normal');
            end
            if c == 1; legend(a, hh, {'miss events', 'matched controls'}, 'FontSize', 6.5, 'Box', 'off', 'Location', 'southwest'); end
        end
        if c == 1; ylabel(a, rows{r, 2}, 'FontSize', 6.8); end
        xlim(a, [-5 12]);  ylim(a, yl(r, :));
        if r < size(rows, 1); set(a, 'XTickLabel', []); else; xlabel(a, 's from square onset', 'FontSize', 7.5); end
        if c > 1; set(a, 'YTickLabel', []); end
    end
end
P3 = pool(drop3, 'whisk_lick', 'miss');
annotation(fig, 'textbox', [0.01 0.925 0.98 0.07], 'String', {'Miss windows against windows with the same whisking and licking in the same recording', ...
    sprintf('mean difference in the axon level over 0-3 s: %+.3f dF/F; chance (design shifted) %+.3f to %+.3f, p %.3f', P3.obs, P3.lo, P3.hi, P3.p)}, ...
    'EdgeColor', 'none', 'FitBoxToText', 'off', 'FontSize', 9.5, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
annotation(fig, 'textbox', [0.01 0.0 0.98 0.055], 'String', {'Each miss square (blue / ink) is paired with 2 control windows of the same recording (orange): same whisking and same licking in 0-3 s (within 0.5 SD each, whisking shifted by its lag to the axon);', ...
    'controls never touch -3..+12 s around any square. Traces are levels (z-scored, 30 s high-passed), not baseline-subtracted. Mean +- SEM over the matched miss events; pooled column = mean of the recordings.', ...
    'Face, pupil and ball were NOT used for the match: the rows show how much of them the whisking + licking match carries along.'}, ...
    'EdgeColor', 'none', 'FitBoxToText', 'off', 'FontSize', 6.4, 'Color', [0.35 0.35 0.35], 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
exportgraphics(fig, fullfile(adir, 'miss_matched_traces.png'), 'Resolution', 220);

%% ---- figure 2: estimates
groups = {drop3(1), drop3(2), drop3(3), drop3, other5};
glabel = {OUT.(drop3{1}).short, OUT.(drop3{2}).short, OUT.(drop3{3}).short, 'mean of the 3 recordings with a drop', 'mean of the 5 recordings without a drop'};
cols = [0.74 0.74 0.74; 0.63 0.40 0.17; 0.30 0.30 0.30; 0.62 0.76 0.91; 0.36 0.58 0.81; 0.12 0.31 0.62];
blab = [{'unmatched (all control windows)'}, setl];
fig2 = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 10.5 5.6]);
a = axes('Position', [0.075 0.17 0.91 0.62], 'Box', 'off', 'TickDir', 'out', 'FontSize', 8, 'LineWidth', 0.6);  hold(a, 'on');
w = 0.12;  tbl = {};
for g = 1:numel(groups)
    keys = groups{g};
    for b = 0:numel(setn)
        if b == 0; P_ = pool(keys, 'whisk_lick', 'miss');  obs = P_.obs_naive;  lo = P_.lo_naive;  hi = P_.hi_naive;  p = P_.p_naive;
        else; P_ = pool(keys, setn{b}, 'miss');  obs = P_.obs;  lo = P_.lo;  hi = P_.hi;  p = P_.p; end
        x = g + (b - 3) * (w + 0.015) + 0.0;
        bar(a, x, obs, w, 'FaceColor', cols(b + 1, :), 'EdgeColor', 'none');
        plot(a, [x x], [lo hi], '-', 'Color', 'k', 'LineWidth', 0.9);
        tbl(end + 1, :) = {glabel{g}, blab{b + 1}, obs, lo, hi, p, P_.n_focal, P_.n_matched}; %#ok<SAGROW>
    end
end
yline(a, 0, '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 0.6);
set(a, 'XTick', 1:numel(groups), 'XTickLabel', glabel);  xlim(a, [0.4 numel(groups) + 0.6]);
ylabel(a, {'axon level in 0-3 s, miss windows minus controls', '(30 s high-passed dF/F)'}, 'FontSize', 8);
hb = gobjects(1, 6);  for b = 1:6; hb(b) = patch(a, NaN, NaN, cols(b, :), 'EdgeColor', 'none'); end
hb(7) = plot(a, NaN, NaN, '-k', 'LineWidth', 0.9);
legend(a, hb, [blab, {'chance range (95 % of the shifted designs)'}], 'FontSize', 7, 'Box', 'off', 'Location', 'southoutside', 'NumColumns', 4);
Pw = pool(drop3, 'whisk_lick', 'miss');  Pa = pool(drop3, 'all', 'miss');  Pn = pool(drop3, 'whisk_lick', 'miss');
annotation(fig2, 'textbox', [0.01 0.90 0.98 0.09], 'String', {'Does whisking and licking alone explain the lower axon level in miss windows?', ...
    sprintf('three recordings with a drop: unmatched %+.3f, matched on whisking + licking %+.3f (p %.2f), + pupil state %+.3f, everything %+.3f', Pn.obs_naive, Pw.obs, Pw.p, pool(drop3, 'whisk_lick_pupil', 'miss').obs, Pa.obs)}, ...
    'EdgeColor', 'none', 'FitBoxToText', 'off', 'FontSize', 9.5, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
exportgraphics(fig2, fullfile(adir, 'miss_matched_estimates.png'), 'Resolution', 220);

T = cell2table(tbl, 'VariableNames', {'group', 'matching', 'miss_minus_controls', 'chance_lo', 'chance_hi', 'p', 'n_events', 'n_matched'});
writetable(T, fullfile(adir, 'miss_matched_table.csv'));
disp(T);

%% balance (whisking + licking match): standardised mean difference of every feature, before / after matching
fprintf('\nBalance, miss events vs controls (SD of the recording; before / after matching on whisking + licking):\n');
for s = 1:numel(drop3)
    R_ = OUT.(drop3{s}).miss.whisk_lick;
    fprintf('  %-16s', OUT.(drop3{s}).short);
    for i = 1:numel(R_.feat); fprintf(' %s %+.2f -> %+.2f |', R_.feat{i}, R_.smd_before(i), R_.smd_after(i)); end
    fprintf('\n');
end

%% ------------------------------------------------------------------------------------------------------------------------------------------------------------------
function P = pool_(OUT, keys, st, cl)
% mean over recordings of the matched estimate / naive estimate, and the mean over recordings of their independent chance draws
nk = numel(keys);  obs = zeros(1, nk);  obn = obs;  nf = 0;  nmat = 0;  ye = obs;  yc = obs;
L = inf;
for i = 1:nk
    R = OUT.(keys{i}).miss.(st);
    obs(i) = R.matched;  obn(i) = R.naive;  nf = nf + R.n_focal;  nmat = nmat + R.n_matched;  ye(i) = R.y_event;  yc(i) = R.y_ctrl;
    L = min(L, numel(R.null_matched));
end
nul = zeros(L, 1);  nuln = zeros(L, 1);
for i = 1:nk
    R = OUT.(keys{i}).miss.(st);
    nul = nul + R.null_matched(1:L) / nk;  nuln = nuln + R.null_naive(1:L) / nk;
end
P = struct('obs', mean(obs), 'lo', prctile(nul, 2.5), 'hi', prctile(nul, 97.5), 'p', (1 + sum(abs(nul - mean(nul)) >= abs(mean(obs) - mean(nul)))) / (1 + L), ...
    'obs_naive', mean(obn), 'lo_naive', prctile(nuln, 2.5), 'hi_naive', prctile(nuln, 97.5), 'p_naive', (1 + sum(abs(nuln - mean(nuln)) >= abs(mean(obn) - mean(nuln)))) / (1 + L), ...
    'n_focal', nf, 'n_matched', nmat, 'y_event', mean(ye), 'y_ctrl', mean(yc));
end

function v = iff_(c, a, b)
if c; v = a; else; v = b; end
end
