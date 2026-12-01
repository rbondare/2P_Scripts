function v4_fig_saccades(D, P, A)
% V4_FIG_SACCADES  1 every saccade (away from stimuli) and the mean against shifted times, 2 whisking on / off and pupil dilating / steady,
%   3 behaviour-matched comparison (read it against the chance centre, which is not zero)
s = v4_style();
if isempty(A.events); fprintf('Saccades: %s\n', A.msg); return; end
L = A.lags;  g = A.groups;
st = @(r) sprintf('before %+.2f (p %.3f) | after %+.2f (p %.3f) | rise %+.2f (p %.3f)', r.before.obs, r.before.p, r.after.obs, r.after.p, r.rise.obs, r.rise.p);
%% 1
fh = s.fig('Saccades', 22, 14);
tl = tiledlayout(fh, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
s.title(tl, sprintf('%s | %d saccades > %.1f deg (%.1f per min), %d away from stimuli | axon in SD of the recording (30 s high-pass)', D.short, A.n_all, A.thr, A.rate, A.n));
a = nexttile(tl, 1, [2 1]);  [~, o] = sort(A.events.t);  s.heat(a, L, A.events.W(o, :), [-2 2], s.div, 'saccade (chronological)', 'every saccade', 'SD');  xlabel(a, 's from onset');
a = nexttile(tl, 2, [1 2]);  panel(a, L, g.all, s.col.pop, s);
ttl = ['all saccades: ' st(g.all.stats)];
if ~isempty(A.bleb); s.bleb(a, L, A.bleb.mean, A.bleb.sem);  ttl = [ttl ' | dotted: blebs']; end
title(a, ttl, 'FontWeight', 'normal', 'FontSize', 7);
a = nexttile(tl, 5);  hold(a, 'on');  plot(a, L, g.all.mean - g.all.centre, 'Color', s.col.pop, 'LineWidth', 1.4);
xline(a, 0, 'k--');  yline(a, 0, ':');  xlabel(a, 's');  ylabel(a, 'SD');  title(a, 'mean minus the chance centre', 'FontWeight', 'normal', 'FontSize', 7);
a = nexttile(tl, 6);  hold(a, 'on');  histogram(a, A.S.amp, 30, 'FaceColor', s.col.grey);  xlabel(a, 'amplitude (deg)');  ylabel(a, 'saccades');
s.save(fh, P, fullfile(P.out_name, D.session), '06a_saccades');
%% 2 splits
fh = s.fig('Saccades: whisking and pupil', 22, 9);
tl = tiledlayout(fh, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
s.title(tl, sprintf('%s | saccades split by state; each against shifted times that fall in the SAME state', D.short));
pairs = {{'whisk_on', 'whisk_off'}, {'whisking', 'not whisking'}, {s.col.whisk, [0.45 0.45 0.45]}; ...
         {'pupil_dil', 'pupil_steady'}, {'pupil dilating', 'pupil steady'}, {s.col.pupil, [0.45 0.45 0.45]}};
for q = 1:2
    a = nexttile(tl);  hold(a, 'on');  h = gobjects(0);  leg = {};
    for j = 1:2
        r = g.(pairs{q, 1}{j});  c = pairs{q, 3}{j};
        if r.n < P.match_min; leg_ = sprintf('%s: only %d', pairs{q, 2}{j}, r.n); h(end + 1) = plot(a, nan, nan, 'Color', c); leg{end + 1} = leg_; continue; end %#ok<AGROW>
        fill(a, [L, fliplr(L)], [r.band(2, :), fliplr(r.band(1, :))], c, 'FaceAlpha', 0.12, 'EdgeColor', 'none');
        h(end + 1) = s.sem_line(a, L, r.mean, r.sem, c); %#ok<AGROW>
        leg{end + 1} = sprintf('%s (n %d): after %+.2f, p %.3f', pairs{q, 2}{j}, r.n, r.stats.after.obs, r.stats.after.p); %#ok<AGROW>
    end
    xline(a, 0, 'k--');  yline(a, 0, ':');  xlabel(a, 's from onset');  ylabel(a, 'axon (SD)');
    legend(a, h, leg, 'FontSize', 6, 'Location', 'northwest');
end
s.save(fh, P, fullfile(P.out_name, D.session), '06b_saccade_splits');
%% 3 matched
m = A.match;
if isempty(m); return; end
fh = s.fig('Saccades: behaviour matched', 22, 14);
tl = tiledlayout(fh, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
s.title(tl, sprintf('%s | %d of %d saccades matched to a moment without one (caliper %g SD on %d behaviour features; mean imbalance %.2f -> %.2f SD)', ...
    D.short, m.n, m.n_focal, P.sacc_cal, numel(m.features), m.smd_before, m.smd_after));
a = nexttile(tl);  hold(a, 'on');
h1 = plot(a, L, m.focal, 'Color', s.col.pop, 'LineWidth', 1.4);  h2 = plot(a, L, m.ref, 'Color', s.col.grey, 'LineWidth', 1.4);
xline(a, 0, 'k--');  yline(a, 0, ':');  legend(a, [h1 h2], {'at saccades', 'matched moments'}, 'FontSize', 6);  xlabel(a, 's');  ylabel(a, 'axon (SD)');
a = nexttile(tl);  hold(a, 'on');
fill(a, [L, fliplr(L)], [m.band(2, :), fliplr(m.band(1, :))], [0.6 0.6 0.6], 'FaceAlpha', 0.35, 'EdgeColor', 'none');
plot(a, L, m.centre, 'Color', [0.45 0.45 0.45]);
h1 = plot(a, L, m.diff, 'Color', s.col.pop, 'LineWidth', 1.5);  h2 = plot(a, L, m.adj, '--', 'Color', s.col.pop);
leg = {'saccade minus matched', 'after removing the leftover behaviour difference'};  hh = [h1 h2];
if ~isempty(m.behonly); hh(end + 1) = plot(a, L, m.behonly, 'Color', s.col.noise, 'LineWidth', 1.1); leg{end + 1} = sprintf('behaviour alone predicts (R2 %.2f)', m.behonly_r2); end
if ~isempty(A.bleb) && ~isempty(A.bleb.match_diff); hh(end + 1) = plot(a, L, A.bleb.match_diff, ':', 'Color', s.col.bleb, 'LineWidth', 1.5);  leg{end + 1} = 'blebs, same pairs'; end
xline(a, 0, 'k--');  yline(a, 0, ':');  legend(a, hh, leg, 'FontSize', 5, 'Location', 'northwest');  xlabel(a, 's');  ylabel(a, 'difference (SD)');
title(a, 'grey = shifted saccade times through the same matching', 'FontWeight', 'normal', 'FontSize', 7);
a = nexttile(tl);  axis(a, 'off');
t = {'saccade minus matched, window means (SD):', '', 'window   diff  chance  above     p'};
for nm = {'before', 'after', 'rise'}
    w = m.stats.(nm{1});
    t{end + 1} = sprintf('%-6s %+.2f  %+.2f  %+.2f  %.3f', nm{1}, w.obs, w.chance, w.obs - w.chance, w.p); %#ok<AGROW>
end
t(end + 1:end + 3) = {'', sprintf('rise = after minus before'), sprintf('%d shifts for chance', P.match_n_shift)};
text(a, 0, 1, t, 'VerticalAlignment', 'top', 'FontName', 'Consolas', 'FontSize', 7);
gm = {'whisk_on', 'whisk_off', 'pupil_dil', 'pupil_steady'};  gl = {'whisking', 'not whisking', 'pupil dilating', 'pupil steady'};
for q = 1:3
    a = nexttile(tl, 3 + q);  hold(a, 'on');
    if q == 3
        vals = nan(1, 4);  ch = nan(1, 4);  ns = zeros(1, 4);
        for j = 1:4
            if isfield(m.by_group, gm{j}); vals(j) = m.by_group.(gm{j}).stats.after.obs;  ch(j) = m.by_group.(gm{j}).stats.after.chance;  ns(j) = m.by_group.(gm{j}).n; end
        end
        bar(a, vals, 'FaceColor', s.col.pop);  plot(a, 1:4, ch, 'ks', 'MarkerFaceColor', [0.6 0.6 0.6]);
        xticks(a, 1:4);  xticklabels(a, arrayfun(@(j) sprintf('%s (%d)', gl{j}, ns(j)), 1:4, 'UniformOutput', false));  xtickangle(a, 30);
        ylabel(a, 'after window (SD)');  title(a, 'matched difference by state (square = chance)', 'FontWeight', 'normal', 'FontSize', 7);
        continue;
    end
    j2 = [1 2] + 2 * (q - 1);
    cols = {{s.col.whisk, [0.45 0.45 0.45]}, {s.col.pupil, [0.45 0.45 0.45]}};
    h = gobjects(0);  leg = {};
    for k = 1:2
        if isfield(m.by_group, gm{j2(k)})
            r = m.by_group.(gm{j2(k)});
            h(end + 1) = plot(a, L, r.diff, 'Color', cols{q}{k}, 'LineWidth', 1.3);  leg{end + 1} = sprintf('%s (%d)', gl{j2(k)}, r.n); %#ok<AGROW>
        end
    end
    xline(a, 0, 'k--');  yline(a, 0, ':');  xlabel(a, 's');  ylabel(a, 'matched difference (SD)');
    if ~isempty(h); legend(a, h, leg, 'FontSize', 6); end
end
s.save(fh, P, fullfile(P.out_name, D.session), '06c_saccade_matched');
end

function panel(a, L, r, c, s)
hold(a, 'on');
fill(a, [L, fliplr(L)], [r.band(2, :), fliplr(r.band(1, :))], [0.6 0.6 0.6], 'FaceAlpha', 0.35, 'EdgeColor', 'none');
plot(a, L, r.centre, 'Color', [0.5 0.5 0.5]);
s.shade(a, L, r.mean, r.sem, c);
xline(a, 0, 'k--');  yline(a, 0, ':');  xlabel(a, 's from saccade onset');  ylabel(a, 'axon (SD)');
end
