% miss_traces_figure: the miss-trial response of the axon population and the behaviour at the same onsets, one column per recording.
% Needs plots/miss_trials/miss_scan.mat (written by miss_scan.m: same functions and settings as axon_analysis_task_analysis_V2).
repo = 'C:\Users\rbondarenko\projects\2P_Scripts';
adir = fullfile(repo, 'axon analysis', 'plots', 'miss_trials');
load(fullfile(adir, 'miss_scan.mat'), 'ALL');
sess = {'AnimalRB24_261104_1540', 'AnimalRB24_261105_1423', 'AnimalRB24_261105_1520'};      % in date order
rows = {'whisk', 'whisking'; 'pad', 'face pad motion'; 'pupil', 'pupil'; 'loco', 'ball speed'; 'lick', 'licking'};
C_AX = [0.10 0.28 0.62];  C_MV = [0.00 0.55 0.50];  C_BEH = [0.15 0.15 0.15];  C_LICK = [0.55 0.33 0.10];  C_WIN = [0.93 0.93 0.93];

nS = numel(sess);  D = cell(1, nS);
for s = 1:nS
    A = ALL.(sess{s});  S = A.R.miss;  relg = S.relg;
    edges = [relg - 0.1, relg(end) + 0.1];
    idx = discretize(S.rel(:), edges);  ok = ~isnan(idx);
    ax = nan(numel(relg), S.n);
    for k = 1:S.n
        ax(:, k) = accumarray(idx(ok), S.pop(ok, k), [numel(relg) 1], @(x) mean(x, 'omitnan'), NaN);
    end
    d = struct('t', relg, 'ax', ax, 'mv', S.mv.res, 'n', S.n, 'short', A.info.short, 'lw', A.info.lw, 'null', S.null, 'null_mv', S.null_mv, 'beh', S.beh);
    D{s} = d;
end
ms = @(X) deal(mean(X, 2, 'omitnan'), std(X, 0, 2, 'omitnan') ./ sqrt(max(1, sum(isfinite(X), 2))));

% y-limits shared across the recordings in a row
yl = zeros(1 + size(rows, 1), 2);
for r = 0:size(rows, 1)
    lo = inf;  hi = -inf;
    for s = 1:nS
        if r == 0
            [m1, e1] = ms(D{s}.ax);  [m2, e2] = ms(D{s}.mv);  lo = min([lo; m1 - e1; m2 - e2]);  hi = max([hi; m1 + e1; m2 + e2]);
        else
            [m1, e1] = ms(D{s}.beh.(rows{r, 1}));  lo = min([lo; m1 - e1]);  hi = max([hi; m1 + e1]);
        end
    end
    pad = 0.08 * (hi - lo);  yl(r + 1, :) = [min(lo - pad, -0.02 * (hi - lo)), max(hi + pad, 0.02 * (hi - lo))];
end

fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 0.3 8.6 10.4]);
left = 0.105;  right = 0.015;  gap = 0.025;  wcol = (1 - left - right - (nS - 1) * gap) / nS;
hts = [2.2 repmat(1, 1, size(rows, 1))];  hts = hts / sum(hts);
top = 0.865;  bot = 0.075;  vg = 0.012;  tot = top - bot - vg * numel(hts);
for r = 0:size(rows, 1)
    h = hts(r + 1) * tot;  y0 = top - sum(hts(1:r + 1)) * tot - r * vg;
    for s = 1:nS
        a = axes('Position', [left + (s - 1) * (wcol + gap), y0, wcol, h], 'Box', 'off', 'TickDir', 'out', 'FontSize', 7, 'LineWidth', 0.6);  hold(a, 'on');
        d = D{s};  t = d.t;
        patch(a, [0 3 3 0], yl(r + 1, [1 1 2 2]), C_WIN, 'EdgeColor', 'none');
        yline(a, 0, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 0.6);  xline(a, 0, '--', 'Color', [0.4 0.4 0.4], 'LineWidth', 0.6);
        if r == 0
            hh = [];
            for q = 1:2
                if q == 1; X = d.ax;  c = C_AX; else; X = d.mv;  c = C_MV; end
                [m, e] = ms(X);
                fill(a, [t fliplr(t)], [(m - e).' fliplr((m + e).')], c, 'FaceAlpha', 0.20, 'EdgeColor', 'none');
                hh(q) = plot(a, t, m, '-', 'Color', c, 'LineWidth', 1.2); %#ok<SAGROW>
            end
            if s == 1; legend(a, hh, {'30 s high-passed', 'movement removed'}, 'FontSize', 6.5, 'Box', 'off', 'Location', 'southwest'); end
            title(a, {sprintf('%s | %d miss trials%s', d.short, d.n, iff_(d.lw(1) > 0.5, sprintf(' (lick window %g-%g s)', d.lw), '')), ...
                sprintf('0-3 s: %+.3f dF/F, shifted onsets p %.3f', d.null.obs, d.null.p), ...
                sprintf('movement removed: %+.3f, p %.3f', d.null_mv.obs, d.null_mv.p)}, 'FontSize', 7, 'FontWeight', 'normal');
            if s == 1; ylabel(a, 'axon population, dF/F', 'FontSize', 7.5); end
        else
            c = C_BEH;  if strcmp(rows{r, 1}, 'lick'); c = C_LICK; end
            [m, e] = ms(d.beh.(rows{r, 1}));
            fill(a, [t fliplr(t)], [(m - e).' fliplr((m + e).')], c, 'FaceAlpha', 0.20, 'EdgeColor', 'none');
            plot(a, t, m, '-', 'Color', c, 'LineWidth', 1.1);
            if s == 1; ylabel(a, {rows{r, 2}, '(SD change)'}, 'FontSize', 7.5); end
        end
        xlim(a, [-5 12]);  ylim(a, yl(r + 1, :));
        if r < size(rows, 1); set(a, 'XTickLabel', []); else; xlabel(a, 's from square onset', 'FontSize', 7.5); end
        if s > 1; set(a, 'YTickLabel', []); end
    end
end
annotation(fig, 'textbox', [0.01 0.925 0.98 0.07], 'String', SUPTITLE_(), 'EdgeColor', 'none', 'FitBoxToText', 'off', 'FontSize', 9.5, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
annotation(fig, 'textbox', [0.01 0.0 0.98 0.045], 'String', {'Mean +- SEM over the miss trials (the task''s own definition of a miss). Grey band = response window 0-3 s; baseline -3..-0.5 s subtracted.', ...
    'Axon = signal-like ROIs, 30 s high-passed, binned to 0.2 s. Behaviour = session z-score. Licking is flat in 0-3 s in 1423 / 1520 by definition (no lick 0.1-3 s); in 1540 only 1.1-2 s is lick-free.'}, ...
    'EdgeColor', 'none', 'FitBoxToText', 'off', 'FontSize', 6.5, 'Color', [0.35 0.35 0.35], 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
exportgraphics(fig, fullfile(adir, 'miss_traces_with_behaviour.png'), 'Resolution', 220);
fprintf('saved %s\n', fullfile(adir, 'miss_traces_with_behaviour.png'));

function s = SUPTITLE_()
s = {'Miss trials: the axon population falls in all three recordings', ...
     'behaviour falls with it in 1423 (whisking, face, ball, pupil), mostly pupil and face in 1520, and in 1540 behaviour barely changes'};
end
function v = iff_(c, a, b)
if c; v = a; else; v = b; end
end
