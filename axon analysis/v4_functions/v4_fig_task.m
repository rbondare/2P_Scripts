function v4_fig_task(D, G, P, T, Q)
% V4_FIG_TASK  1 trial table: lick raster with pump and first lick, lick rate of hit and miss trials, latencies, per sub-session;
%   2 square response against pseudo-onsets, all / hit / miss, single trials in time order
s = v4_style();  col_hit = [0 0.45 0.74];  col_mis = [0.85 0.33 0.10];
nTr = T.n;  w = P.stim_win.square;
if T.has_lick
    fh = s.fig('Trials and licking', 22, 18);
    tl = tiledlayout(fh, 3, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    s.title(tl, sprintf('%s | %d trials, %d hit | dots = licks, x = pump, o = first lick in the window, shade = square', D.short, nTr, sum(isfinite(T.first_lick))));
    a = nexttile(tl, 1, [3 1]);  hold(a, 'on');
    patch(a, [0 T.lw(2) T.lw(2) 0], [0 0 nTr + 1 nTr + 1], [0 0.65 0.75], 'FaceAlpha', 0.12, 'EdgeColor', 'none');
    rx = cell(nTr, 1);  ry = rx;
    for t = 1:nTr; r = T.lick_t - T.on(t);  r = r(r >= w(1) & r <= w(2));  rx{t} = r;  ry{t} = t * ones(size(r)); end
    plot(a, vertcat(rx{:}), vertcat(ry{:}), '.', 'Color', s.col.lick, 'MarkerSize', 3);
    pl = T.rew_t - T.on;  plot(a, pl(isfinite(pl)), find(isfinite(pl)), 'x', 'Color', [0 0.3 0.9], 'MarkerSize', 4);
    fl = T.first_lick - T.on;  plot(a, fl(isfinite(fl)), find(isfinite(fl)), 'o', 'Color', [0.8 0 0], 'MarkerSize', 3);
    edges = find(diff(T.sub) ~= 0) + 0.5;  for e = edges(:).'; yline(a, e, ':'); end
    set(a, 'YDir', 'reverse');  xlim(a, w);  ylim(a, [0 nTr + 1]);  xlabel(a, 's from square onset');  ylabel(a, 'trial');
    ed = w(1):0.5:w(2);  ctr = ed(1:end - 1) + 0.25;  LC = zeros(nTr, numel(ctr));
    for t = 1:nTr; LC(t, :) = histcounts(T.lick_t - T.on(t), ed) / 0.5; end
    hit = isfinite(T.first_lick);
    a = nexttile(tl, 2);  hold(a, 'on');
    h1 = s.sem(a, ctr, LC(hit, :).', col_hit);  h2 = s.sem(a, ctr, LC(~hit, :).', col_mis);
    xline(a, [0 T.lw(2)], ':');  legend(a, [h1 h2], {sprintf('hit (%d)', sum(hit)), sprintf('miss (%d)', sum(~hit))}, 'FontSize', 6, 'Location', 'northwest');
    ylabel(a, 'lick rate (Hz)');  xlabel(a, 's');
    a = nexttile(tl, 4);  hold(a, 'on');
    histogram(a, T.lat1, 0:0.25:P.cons_max_s, 'FaceColor', s.col.lick, 'EdgeColor', 'none');
    xline(a, T.lw, ':');  xlabel(a, 'first lick after the onset (s)');  ylabel(a, 'trials');
    a = nexttile(tl, 6);
    pct = accumarray(T.sub, double(hit), [], @mean) * 100;
    yyaxis(a, 'left');  bar(a, pct, 0.5, 'FaceColor', col_hit);  ylabel(a, 'hit (%)');  ylim(a, [0 100]);
    yyaxis(a, 'right');  plot(a, accumarray(T.sub, T.lat1, [], @(v) median(v, 'omitnan')), 'ko-', 'MarkerFaceColor', 'k');  ylabel(a, 'median first lick (s)');
    xlabel(a, 'sub-session');
    s.save(fh, P, fullfile(P.out_name, D.session), '07a_trials_licks');
end
%% square against pseudo-onsets
rel = Q.rel;
fh = s.fig('Square against pseudo-onsets', 24, 16);
tl = tiledlayout(fh, 2, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
s.title(tl, sprintf('%s | square response %g..%g s: %+.3f dF/F; pseudo-onsets in the waits %+.3f, p %.3f', D.short, P.stim_resp.square, Q.null.obs, Q.null.centre, Q.null.p));
v = abs(Q.pop(isfinite(Q.pop)));  cl = [-1 1] * max(0.1, prctile(v, 98));
a = nexttile(tl, 1, [2 1]);  s.heat(a, rel, Q.pop.', cl, s.div, 'trial', 'population, every trial', 'dF/F');  xlabel(a, 's');
for e = reshape(find(diff(T.sub) ~= 0) + 0.5, 1, []); yline(a, e, 'k'); end
a = nexttile(tl, 2, [1 3]);  hold(a, 'on');
fill(a, [Q.tps, fliplr(Q.tps)], [Q.band(2, :), fliplr(Q.band(1, :))], [0.6 0.6 0.6], 'FaceAlpha', 0.35, 'EdgeColor', 'none');
s.sem(a, rel, Q.pop, s.col.pop);
xline(a, 0, 'k--');  xline(a, T.lw(2), ':');  yline(a, 0, ':');  xlim(a, w);  ylabel(a, 'dF/F');
title(a, 'all trials, mean +- SEM; grey = 95 % of pseudo-onset averages', 'FontWeight', 'normal', 'FontSize', 7);
a = nexttile(tl, 6, [1 3]);  hold(a, 'on');
if T.has_lick && any(Q.hit) && any(~Q.hit)
    h1 = s.sem(a, rel, Q.pop(:, Q.hit), col_hit);  h2 = s.sem(a, rel, Q.pop(:, ~Q.hit), col_mis);
    legend(a, [h1 h2], {sprintf('hit (%d)', sum(Q.hit)), sprintf('miss (%d)', sum(~Q.hit))}, 'FontSize', 6);
    title(a, 'hit and miss trials', 'FontWeight', 'normal', 'FontSize', 7);
else
    lv = unique(T.sub).';  lc = lines(numel(lv));
    for q = lv; s.sem(a, rel, Q.pop(:, T.sub == q), lc(q, :)); end
    title(a, 'per sub-session', 'FontWeight', 'normal', 'FontSize', 7);
end
xline(a, 0, 'k--');  xline(a, T.lw(2), ':');  yline(a, 0, ':');  xlim(a, w);  xlabel(a, 's from square onset');  ylabel(a, 'dF/F');
s.save(fh, P, fullfile(P.out_name, D.session), '07b_square_pseudo');
end
