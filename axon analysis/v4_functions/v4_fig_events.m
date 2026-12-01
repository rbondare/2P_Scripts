function v4_fig_events(D, G, P, E, ttl, file, order, strip)
% V4_FIG_EVENTS  one page for a set of events (output of v4_events): every single event as heatmaps (axon and behaviour, same rows), mean +- SEM of the axon
%   against the 95 % band of shifted event times, mean behaviour, ROI x time average, response of every event against time in the recording
%   order (optional): row order of the single-event heatmaps (default chronological);  strip (optional): struct with values and name of a side column
%   E.show_z = true adds a row with the axon as a session z-score without baseline subtraction (mean and every event)
s = v4_style();
if E.n < 3; fprintf('%s: only %d event(s), no figure\n', ttl, E.n); return; end
if nargin < 7 || isempty(order); order = (1:E.n).'; end
lags = E.lags;
bn = {'pad', 'whisk', 'pupil', 'jaw', 'loco', 'lick'};  bn = bn(isfield(E.Wb, bn));
nh = 1 + min(3, numel(bn));
zrow = isfield(E, 'show_z') && E.show_z;
fh = s.fig(ttl, 24, 20 + 6 * zrow);
tl = tiledlayout(fh, 3 + zrow, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
s.title(tl, sprintf('%s | %s | %d events | response %g..%g s minus %g..%g s: %+.3f dF/F, chance %+.3f, p %.3f', D.short, ttl, E.n, E.resp, E.base, E.R, E.R_null, E.p));
v = abs(E.W(isfinite(E.W)));  cl = [-1 1] * max(0.1, prctile(v, 98));
a = nexttile(tl, 1);  s.heat(a, lags, E.W(order, :), cl, s.div, 'event', 'axon (population), every event', 'dF/F');  xlabel(a, 's');
for i = 1:nh - 1
    b = bn{i};  a = nexttile(tl, 1 + i);  s.heat(a, lags, E.Wb.(b)(order, :), [-2.5 2.5], s.div, '', [s.lab.(b) ', same rows'], 'z');  xlabel(a, 's');
end
a = nexttile(tl, 5);  hold(a, 'on');
fill(a, [lags, fliplr(lags)], [E.band(2, :), fliplr(E.band(1, :))], [0.6 0.6 0.6], 'FaceAlpha', 0.35, 'EdgeColor', 'none');
s.shade(a, lags, E.mean, E.sem, s.col.pop);
btxt = 'grey = shifted times; bars: base, response';
if ~isempty(E.bleb)
    s.bleb(a, lags, E.bleb.mean, E.bleb.sem);
    btxt = sprintf('dotted: %d blebs, %+.3f (p %.3f); grey = shifted axon', E.bleb.n, E.bleb.R, E.bleb.p);
end
xline(a, 0, 'k--');  yline(a, 0, ':');  xlim(a, E.win);  xlabel(a, 's from event');  ylabel(a, 'dF/F');
patch_win(a, E.base, [0.7 0.7 0.7]);  patch_win(a, E.resp, [0.55 0.35 0.15]);
title(a, {'axon mean +- SEM', btxt}, 'FontWeight', 'normal', 'FontSize', 7);
a = nexttile(tl, 6);  hold(a, 'on');
for i = 1:numel(bn)
    b = bn{i};  se = std(E.Wb.(b), 0, 1, 'omitnan') ./ sqrt(max(1, sum(isfinite(E.Wb.(b)), 1)));
    s.shade(a, lags, E.beh_mean.(b), se, s.col.(b), 1.1);
end
xline(a, 0, 'k--');  yline(a, 0, ':');  xlim(a, E.win);  xlabel(a, 's from event');  ylabel(a, 'behaviour (z)');
h = flip(findobj(a, 'Type', 'line', '-and', 'LineWidth', 1.1));
if numel(h) == numel(bn); legend(a, h, cellfun(@(b) s.lab.(b), bn, 'UniformOutput', false), 'FontSize', 6, 'Location', 'best'); end
title(a, 'behaviour around the same events', 'FontWeight', 'normal', 'FontSize', 7);
a = nexttile(tl, 7);
if ~isempty(E.roi)
    [~, o] = sort(mean(E.roi(:, lags >= E.resp(1) & lags <= E.resp(2)), 2, 'omitnan'), 'descend');
    s.heat(a, lags, E.roi(o, :), [], s.div, 'ROI (sorted by response)', 'ROI x time, event average', 'dF/F');  xlabel(a, 's');
end
a = nexttile(tl, 8);  hold(a, 'on');
if nargin > 7 && ~isempty(strip)
    plot(a, strip.values, E.R_events, '.', 'Color', s.col.pop);
    rho = corr(strip.values(:), E.R_events(:), 'Type', 'Spearman', 'Rows', 'complete');
    xlabel(a, strip.name);  title(a, {'response per event', sprintf('rho %+.2f', rho)}, 'FontWeight', 'normal', 'FontSize', 7);
else
    plot(a, E.t - D.tca(1), E.R_events, '.', 'Color', s.col.pop);
    xlabel(a, 'time in recording (s)');  title(a, 'response of every event against time', 'FontWeight', 'normal', 'FontSize', 7);
end
yline(a, 0, ':');  ylabel(a, 'response (dF/F)');
if zrow
    a = nexttile(tl, 9, [1 2]);  hold(a, 'on');
    fill(a, [lags, fliplr(lags)], [E.z.band(2, :), fliplr(E.z.band(1, :))], [0.6 0.6 0.6], 'FaceAlpha', 0.35, 'EdgeColor', 'none');
    s.shade(a, lags, E.z.mean, E.z.sem, s.col.pop);
    xline(a, 0, 'k--');  yline(a, 0, ':');  xlim(a, E.win);  xlabel(a, 's from event');  ylabel(a, 'axon (z)');
    title(a, {'Z-SCORE, no baseline subtraction: axon mean +- SEM', '0 = recording average; grey = 95 % of shifted event times'}, 'FontWeight', 'normal', 'FontSize', 7);
    a = nexttile(tl, 11, [1 2]);
    s.heat(a, lags, E.z.W(order, :), [-2 2], s.div, 'event', 'Z-SCORE, every event (same rows as above)', 'z');  xlabel(a, 's');
end
a = nexttile(tl, 9 + 4 * zrow, [1 4]);  hold(a, 'on');
t = G.t - D.tca(1);  plot(a, t, G.pop, 'Color', s.col.pop, 'LineWidth', 0.5);
yl = [min(G.pop), max(G.pop)];  ev = E.t - D.tca(1);
line(a, [ev(:).'; ev(:).'], repmat([yl(2); yl(2) + 0.12 * diff(yl)], 1, numel(ev)), 'Color', 'k', 'LineWidth', 0.5);
xlim(a, [0 t(end)]);  xlabel(a, 'time in recording (s)');  ylabel(a, 'population dF/F');
title(a, 'where the events are (ticks) on the population trace', 'FontWeight', 'normal', 'FontSize', 7);
s.save(fh, P, fullfile(P.out_name, D.session), file);
end

function patch_win(a, w, c)
yl = ylim(a);  y0 = yl(1);  h = 0.04 * diff(yl);
patch(a, [w(1) w(2) w(2) w(1)], [y0 y0 y0 + h y0 + h], c, 'EdgeColor', 'none', 'HandleVisibility', 'off');
ylim(a, yl);
end
