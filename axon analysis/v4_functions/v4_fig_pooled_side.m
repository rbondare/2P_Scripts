function v4_fig_pooled_side(P, A, g)
% V4_FIG_POOLED_SIDE  behaviour events and correlations of recordings that must not be averaged (different stimulus sets): one column each, no mean
s = v4_style();
A = v4_pool_drop_whisk(A, P);
N = numel(A);
ev = {'pupil', 'spontaneous (grey) dilations'; 'saccade', 'saccades (SD)'; 'start', 'movement starts'; 'running', 'running starts'};
gb = {'pupil', 'whisk', 'jaw', 'pad', 'loco'};
fh = s.fig('Side by side: visual recordings', 5 * N + 2, 26);
tl = tiledlayout(fh, size(ev, 1) + 1, N, 'TileSpacing', 'compact', 'Padding', 'compact');
s.title(tl, [g.label ' | magenta dotted = control blebs']);
for i = 1:N
    r = A{i};
    for q = 1:size(ev, 1)
        a = nexttile(tl, (q - 1) * N + i);  hold(a, 'on');
        if ~isfield(r.ev, ev{q, 1}) || r.ev.(ev{q, 1}).n < 3
            title(a, {r.short, [ev{q, 2} ': fewer than 3']}, 'FontWeight', 'normal', 'FontSize', 7);  continue;
        end
        E = r.ev.(ev{q, 1});
        fill(a, [E.lags, fliplr(E.lags)], [E.band(2, :), fliplr(E.band(1, :))], [0.6 0.6 0.6], 'FaceAlpha', 0.35, 'EdgeColor', 'none');
        s.shade(a, E.lags, E.mean, E.sem, s.col.pop);
        if ~isempty(E.bleb); plot(a, E.lags, E.bleb, ':', 'Color', s.col.bleb, 'LineWidth', 1.4); end
        xline(a, 0, 'k--');  yline(a, 0, ':');  xlim(a, [E.lags(1) E.lags(end)]);
        title(a, {r.short, ev{q, 2}, sprintf('n %d, p %.3f', E.n, E.p)}, 'FontWeight', 'normal', 'FontSize', 7);
        if i == 1; ylabel(a, E.unit); end
    end
    a = nexttile(tl, size(ev, 1) * N + i);  hold(a, 'on');
    X = r.xc;
    for j = 1:numel(gb)
        if isfield(X, gb{j})
            plot(a, X.lags, X.(gb{j}).r, 'Color', s.col.(gb{j}), 'LineWidth', 1.2);
            if isfield(X.(gb{j}), 'bleb'); plot(a, X.lags, X.(gb{j}).bleb, ':', 'Color', s.col.(gb{j}), 'LineWidth', 1.2); end
        end
    end
    pk = cellfun(@(b) getp(X, b), gb);
    yline(a, [-1 1] * max(pk), '--', 'Color', [0.6 0.6 0.6]);  yline(a, 0, ':');  xline(a, 0, ':');  ylim(a, [-0.45 1]);  xlabel(a, 'lag (s)');
    t_ = {'axon vs behaviour (dotted: blebs)', '(dashed: largest shuffle line)'};
    if isfield(P, 'pool_no_whisk') && ismember(r.animal, P.pool_no_whisk); t_{end + 1} = 'whisking not used'; end
    title(a, t_, 'FontWeight', 'normal', 'FontSize', 7);
    if i == 1
        h = gobjects(1, numel(gb));  for j = 1:numel(gb); h(j) = plot(a, nan, nan, 'Color', s.col.(gb{j}), 'LineWidth', 1.2); end
        legend(a, h, cellfun(@(b) s.lab.(b), gb, 'UniformOutput', false), 'FontSize', 5);  ylabel(a, 'r');
    end
end
s.save(fh, P, 'pooled_V4', 'visual_side_by_side');
end

function v = getp(X, b)
v = 0;  if isfield(X, b); v = X.(b).peak95; end
end
