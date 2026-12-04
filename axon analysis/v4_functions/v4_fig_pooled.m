function v4_fig_pooled(kind, P, A, grp, name)
% V4_FIG_POOLED  figures of one pooled group.  A = cell array of v4_pool_session results (the group's recordings), grp = group entry of v4_groups
%   kind 'stimulus' (identical stimulus) | 'events' (behaviour events) | 'corr' (correlations with the shuffled control) | 'lick' (lick classes)
% One line per recording, thick line = mean of the mouse means (only with >= 2 recordings); no statistics across recordings.
% Dotted lines = mean of the control blebs of the same recording (same colour), where blebs were picked.
s = v4_style();
A = v4_pool_drop_whisk(A, P);
N = numel(A);
names = cellfun(@(r) r.short, A, 'UniformOutput', false);
mice = cellfun(@(r) r.animal, A, 'UniformOutput', false);
nw = {};  if isfield(P, 'pool_no_whisk'); nw = intersect(unique(mice), P.pool_no_whisk); end
wnote = '';  if ~isempty(nw); wnote = [' | whisking without ' strjoin(nw, ', ')]; end
col = lines(max(N, 7));
mouse_note = sprintf('%d recording(s), %d mouse / mice (%s)', N, numel(unique(mice)), strjoin(unique(mice), ', '));
switch kind
    case 'stimulus'
        k = grp.key;
        keep = cellfun(@(r) isfield(r.stim, k), A);  A = A(keep);  names = names(keep);  mice = mice(keep);  N = numel(A);
        if N == 0; return; end
        t = A{1}.stim.(k).t;
        fh = s.fig(['Pooled: ' name], max(18, 4.5 * N + 3), 24);
        tl = tiledlayout(fh, 4, N, 'TileSpacing', 'compact', 'Padding', 'compact');
        s.title(tl, {grp.label, mouse_note});
        v = cell2mat(cellfun(@(r) reshape(abs(r.stim.(k).pop), 1, []), A, 'UniformOutput', false));  cl = [-1 1] * max(0.1, prctile(v(isfinite(v)), 98));
        for i = 1:N
            e = A{i}.stim.(k);
            a = nexttile(tl, i);  s.heat(a, t, e.pop.', cl, s.div, 'trial', sprintf('%s (%d trials)', names{i}, e.n), 'dF/F');
            for b = reshape(find(diff(e.blk) ~= 0) + 0.5, 1, []); yline(a, b, 'k'); end
        end
        % ROI x time: all ROIs of all recordings stacked
        M = cell2mat(cellfun(@(r) r.stim.(k).roi(r.sel, :), A(:), 'UniformOutput', false));
        cut = cumsum(cellfun(@(r) numel(r.sel), A));
        a = nexttile(tl, N + 1, [1 N]);  s.heat(a, t, M, [], s.div, 'ROI (stacked by recording)', 'trial average of every ROI', 'dF/F');
        for c = cut(1:end - 1); yline(a, c + 0.5, 'k', 'LineWidth', 1.2); end
        for i = 1:N; text(a, t(1), cut(i) - numel(A{i}.sel) / 2, [' ' names{i}], 'FontSize', 6, 'Interpreter', 'none'); end
        curves = cellfun(@(r) mean(r.stim.(k).pop, 2, 'omitnan').', A, 'UniformOutput', false);
        a = nexttile(tl, 2 * N + 1, [1 N]);  lines_(a, t, curves, names, mice, col);  ylabel(a, 'dF/F');
        dotted_(a, t, cellfun(@(r) r.stim.(k).bleb, A, 'UniformOutput', false), col);
        txt = cellfun(@(r) sprintf('%s: %+.3f (shifted onsets p %.3f)', r.short, r.stim.(k).null.obs, r.stim.(k).null.p), A, 'UniformOutput', false);
        title(a, {strjoin(txt(1:min(2, end)), '   |   '), strjoin(txt(3:end), '   |   ')}, 'FontWeight', 'normal', 'FontSize', 6);
        bl = {'whisk', 'pupil', 'loco'};
        a = nexttile(tl, 3 * N + 1, [1 N]);  hold(a, 'on');
        ls = {'-', '--', ':'};  h = gobjects(0);  lg = {};
        for b = 1:3
            c = cellfun(@(r) getf(r.stim.(k).beh, bl{b}, numel(t)), A, 'UniformOutput', false);
            Mb = cell2mat(c(:));
            if all(~isfinite(Mb(:))); continue; end
            h(end + 1) = plot(a, t, mouse_mean(Mb, mice), ls{b}, 'Color', s.col.(bl{b}), 'LineWidth', 1.5); lg{end + 1} = s.lab.(bl{b}); %#ok<AGROW>
        end
        xline(a, 0, 'k--');  yline(a, 0, ':');  xlabel(a, 's from onset');  ylabel(a, 'behaviour change (SD)');  legend(a, h, lg, 'FontSize', 6);
        title(a, ['behaviour at the same onsets (mean of mouse means)' wnote], 'FontWeight', 'normal', 'FontSize', 7);
        s.save(fh, P, 'pooled_V4', ['stim_' name]);
        if isfield(A{1}.stim.(k), 'pop_hit')
            fh = s.fig(['Pooled hit / miss: ' name], 18, 8);
            tl = tiledlayout(fh, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
            s.title(tl, {grp.label, ['hit and miss | ' mouse_note]});
            for q = {'pop_hit', 'hit'; 'pop_miss', 'miss'}.'
                a = nexttile(tl);
                lines_(a, t, cellfun(@(r) r.stim.(k).(q{1}), A, 'UniformOutput', false), names, mice, col);
                title(a, q{2}, 'FontWeight', 'normal');  xlabel(a, 's from onset');  ylabel(a, 'dF/F');
            end
            s.save(fh, P, 'pooled_V4', ['hitmiss_' name]);
        end
    case 'events'
        pages = {{'pupil', 'pupil dilations: spontaneous (grey)'; 'pupil_pause', 'pupil dilations: task pause'; 'saccade', 'saccades (SD)'; ...
                  'start', 'movement / licking starts'; 'running', 'running starts'}, 'events', 'behaviour events'; ...
                 {'pupil_flash', 'dilations after flash'; 'pupil_fff', 'dilations after full-field flash'; 'pupil_bar', 'dilations after bar'; ...
                  'pupil_loom_expand', 'dilations after expanding loom'; 'pupil_loom_recede', 'dilations after receding loom'; 'pupil_square', 'dilations after square'}, ...
                  'pupil_stim', 'pupil dilations after a stimulus (the axon also contains the stimulus response)'};
        for pg = 1:size(pages, 1)
            ev = pages{pg, 1};
            ev = ev(cellfun(@(e) any(cellfun(@(r) isfield(r.ev, e) && r.ev.(e).n >= 3, A)), ev(:, 1)), :);   % rows with data
            if isempty(ev); continue; end
            fh = s.fig(['Pooled ' pages{pg, 3} ': ' name], max(18, 4.5 * N + 6), 2 + 5 * size(ev, 1));
            tl = tiledlayout(fh, size(ev, 1), N + 2, 'TileSpacing', 'compact', 'Padding', 'compact');
            s.title(tl, {grp.label, [pages{pg, 3} ' | ' mouse_note ' | dotted = blebs']});
            for q = 1:size(ev, 1)
                has = cellfun(@(r) isfield(r.ev, ev{q, 1}) && r.ev.(ev{q, 1}).n >= 3, A);
                vv = [];
                for i = find(has); vv = [vv; abs(double(A{i}.ev.(ev{q, 1}).W(:)))]; end %#ok<AGROW>
                cl = [-1 1] * max(0.1, prctile(vv(isfinite(vv)), 98));  if isempty(vv); cl = [-1 1]; end
                lab = ev{q, 2};
                if strcmp(ev{q, 1}, 'start') && any(has); lab = A{find(has, 1)}.ev.start.what; end
                for i = 1:N
                    a = nexttile(tl, (q - 1) * (N + 2) + i);
                    if ~has(i); axis(a, 'off'); text(a, 0.5, 0.5, sprintf('%s\n%s: < 3 events', names{i}, lab), 'Units', 'normalized', 'HorizontalAlignment', 'center', 'FontSize', 7); continue; end
                    E = A{i}.ev.(ev{q, 1});
                    s.heat(a, E.lags, double(E.W), cl, s.div, 'event', {names{i}, lab, sprintf('n %d, p %.3f', E.n, E.p)}, '');
                end
                a = nexttile(tl, (q - 1) * (N + 2) + N + 1, [1 2]);
                ii = find(has);
                lags = A{ii(1)}.ev.(ev{q, 1}).lags;
                curves = cellfun(@(r) r.ev.(ev{q, 1}).mean, A(ii), 'UniformOutput', false);
                lines_(a, lags, curves, names(ii), mice(ii), col(ii, :));
                dotted_(a, lags, cellfun(@(r) r.ev.(ev{q, 1}).bleb, A(ii), 'UniformOutput', false), col(ii, :));
                xlabel(a, 's from event');
                title(a, [lab ': one line per recording'], 'FontWeight', 'normal', 'FontSize', 7);
            end
            s.save(fh, P, 'pooled_V4', [pages{pg, 2} '_' name]);
        end
    case 'corr'
        gb = {'pupil', 'whisk', 'jaw', 'pad', 'loco', 'lick'};
        gb = gb(cellfun(@(b) any(cellfun(@(r) isfield(r.xc, b), A)), gb));
        fh = s.fig(['Pooled correlations: ' name], max(18, 4.2 * numel(gb)), 3.8 * N + 7);
        tl = tiledlayout(fh, N + 1, numel(gb), 'TileSpacing', 'compact', 'Padding', 'compact');
        s.title(tl, {grp.label, 'axon mean vs behaviour, each recording against its own shifted behaviour; magenta dotted = its control blebs', mouse_note});
        for i = 1:N
            X = A{i}.xc;
            for j = 1:numel(gb)
                a = nexttile(tl, (i - 1) * numel(gb) + j);  hold(a, 'on');
                if ~isfield(X, gb{j})
                    axis(a, 'off');
                    if strcmp(gb{j}, 'whisk') && ismember(mice{i}, nw); text(a, 0.5, 0.5, {names{i}, 'whisking not used'}, 'Units', 'normalized', 'HorizontalAlignment', 'center', 'FontSize', 7); end
                    continue;
                end
                d = X.(gb{j});
                fill(a, [X.lags, fliplr(X.lags)], [d.hi, fliplr(d.lo)], [0.6 0.6 0.6], 'FaceAlpha', 0.35, 'EdgeColor', 'none');
                yline(a, [-1 1] * d.peak95, '--', 'Color', [0.6 0.6 0.6]);  yline(a, 0, ':');  xline(a, 0, ':');
                plot(a, X.lags, d.r, 'Color', s.col.(gb{j}), 'LineWidth', 1.4);
                t_ = sprintf('%s: r %+.2f, p %.3f', s.lab.(gb{j}), d.peak_r, d.p);
                if isfield(d, 'bleb'); plot(a, X.lags, d.bleb, ':', 'Color', s.col.bleb, 'LineWidth', 1.5);  t_ = sprintf('%s | blebs %+.2f', t_, d.bleb_peak_r); end
                ylim(a, [-0.45 1]);  xlim(a, [X.lags(1) X.lags(end)]);
                title(a, t_, 'FontWeight', 'normal', 'FontSize', 7);
                if j == 1; ylabel(a, names{i}, 'Interpreter', 'none'); end
            end
        end
        for j = 1:numel(gb)
            a = nexttile(tl, N * numel(gb) + j);  hold(a, 'on');
            for i = 1:N
                if isfield(A{i}.xc, gb{j}); plot(a, A{i}.xc.lags, A{i}.xc.(gb{j}).r, 'Color', col(i, :)); end
            end
            for i = 1:N
                if isfield(A{i}.xc, gb{j}) && isfield(A{i}.xc.(gb{j}), 'bleb'); plot(a, A{i}.xc.lags, A{i}.xc.(gb{j}).bleb, ':', 'Color', col(i, :), 'LineWidth', 1.2); end
            end
            has = cellfun(@(r) isfield(r.xc, gb{j}), A);
            if sum(has) >= 2
                M = cell2mat(cellfun(@(r) r.xc.(gb{j}).r, A(has).', 'UniformOutput', false));
                plot(a, A{find(has, 1)}.xc.lags, mouse_mean(M, mice(has)), 'k', 'LineWidth', 2);
            end
            yline(a, 0, ':');  xline(a, 0, ':');  ylim(a, [-0.45 1]);  xlabel(a, 'lag (s)');
            t_ = [s.lab.(gb{j}) ': all recordings'];  if strcmp(gb{j}, 'whisk') && ~isempty(nw); t_ = [s.lab.(gb{j}) ': without ' strjoin(nw, ', ')]; end
            title(a, t_, 'FontWeight', 'normal', 'FontSize', 7);
        end
        s.save(fh, P, 'pooled_V4', ['corr_' name]);
        %% per-ROI coupling
        fb = {'pad', 'whisk', 'pupil'};
        fh = s.fig(['Pooled per-ROI: ' name], 18, 7);
        tl = tiledlayout(fh, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
        s.title(tl, {grp.label, ['r of every signal-like ROI (filled: shift p < 0.01), magenta: every control bleb | ' mouse_note]});
        for j = 1:3
            a = nexttile(tl);  hold(a, 'on');
            for i = 1:N
                if ~isfield(A{i}.perroi, fb{j}); continue; end
                q = A{i}.perroi.(fb{j});  m = A{i}.sig;
                x = i + 0.3 * (rand(sum(m), 1) - 0.5);  r = q.r(m);  pv = q.p(m);
                plot(a, x(pv < 0.01), r(pv < 0.01), '.', 'Color', col(i, :), 'MarkerSize', 7);
                plot(a, x(pv >= 0.01), r(pv >= 0.01), 'o', 'Color', col(i, :), 'MarkerSize', 3);
                plot(a, i + [-0.3 0.3], median(r, 'omitnan') * [1 1], 'k', 'LineWidth', 1.5);
                if isfield(A{i}.bleb_perroi, fb{j})
                    rb = A{i}.bleb_perroi.(fb{j}).r;
                    plot(a, i + 0.38 + 0.08 * (rand(numel(rb), 1) - 0.5), rb, 'x', 'Color', s.col.bleb, 'MarkerSize', 3);
                    plot(a, i + [0.33 0.43], median(rb, 'omitnan') * [1 1], 'Color', s.col.bleb, 'LineWidth', 1.5);
                end
            end
            yline(a, 0, ':');  xlim(a, [0.4, N + 0.6]);  xticks(a, 1:N);  xticklabels(a, names);  xtickangle(a, 30);
            if strcmp(fb{j}, 'whisk')
                for i = find(ismember(mice, nw)); text(a, i, 0, 'not used', 'Rotation', 90, 'HorizontalAlignment', 'center', 'FontSize', 6); end
            end
            ylabel(a, 'r');  title(a, s.lab.(fb{j}), 'FontWeight', 'normal');
        end
        s.save(fh, P, 'pooled_V4', ['perroi_' name]);
    case 'lick'
        cls = {'spont', 'grey', 'hit_on', 'hit_lick', 'miss_on'};
        cn = {'spontaneous (wait)', 'grey break', 'hit: onset', 'hit: first lick', 'miss'};
        keep = cellfun(@(r) isfield(r.lick, 'spont'), A);  A = A(keep);  names = names(keep);  mice = mice(keep);  N = numel(A);
        if N == 0; return; end
        fh = s.fig(['Pooled lick classes: ' name], 24, 3.6 * N + 6);
        tl = tiledlayout(fh, N + 1, 5, 'TileSpacing', 'compact', 'Padding', 'compact');
        s.title(tl, {grp.label, ['lick classes | ' mouse_note]});
        for c = 1:5
            for i = 1:N
                S = A{i}.lick.(cls{c});
                a = nexttile(tl, (i - 1) * 5 + c);
                if S.n < 3; axis(a, 'off'); title(a, sprintf('%s: %d', cn{c}, S.n), 'FontSize', 7); continue; end
                s.heat(a, S.tau, double(S.W), [-1 1] * max(0.1, prctile(abs(double(S.W(isfinite(S.W)))), 98)), s.div, '', {names{i}, sprintf('%s (%d)', cn{c}, S.n)}, '');
            end
            a = nexttile(tl, N * 5 + c);
            has = cellfun(@(r) r.lick.(cls{c}).n >= 3, A);
            if any(has)
                ii = find(has);
                lines_(a, A{ii(1)}.lick.(cls{c}).tau, cellfun(@(r) r.lick.(cls{c}).mean, A(ii), 'UniformOutput', false), names(ii), mice(ii), col(ii, :));
                dotted_(a, A{ii(1)}.lick.(cls{c}).tau, cellfun(@(r) r.lick.(cls{c}).bleb, A(ii), 'UniformOutput', false), col(ii, :));
                title(a, cn{c}, 'FontWeight', 'normal', 'FontSize', 7);  xlabel(a, 's');
            end
        end
        s.save(fh, P, 'pooled_V4', ['lick_' name]);
end
end

function lines_(a, t, curves, names, mice, col)
% one line per recording; thick black = mean of the mouse means (>= 2 recordings)
hold(a, 'on');  h = gobjects(1, numel(curves));
M = cell2mat(cellfun(@(c) c(:).', curves(:), 'UniformOutput', false));
for i = 1:numel(curves); h(i) = plot(a, t, M(i, :), 'Color', col(i, :), 'LineWidth', 1); end
leg = names(:).';
if numel(curves) >= 2
    h(end + 1) = plot(a, t, mouse_mean(M, mice), 'k', 'LineWidth', 2);  leg{end + 1} = 'mean of mouse means';
end
xline(a, 0, 'k--');  yline(a, 0, ':');  xlim(a, [t(1) t(end)]);
legend(a, h, leg, 'FontSize', 5, 'Location', 'best', 'Interpreter', 'none');
end

function dotted_(a, t, curves, col)
% control blebs: one dotted line per recording that has them (not part of the legend or of the mean)
for i = 1:numel(curves)
    if ~isempty(curves{i}); plot(a, t, curves{i}, ':', 'Color', col(i, :), 'LineWidth', 1.4, 'HandleVisibility', 'off'); end
end
end

function m = mouse_mean(M, mice)
u = unique(mice);  A = nan(numel(u), size(M, 2));
for i = 1:numel(u); A(i, :) = mean(M(strcmp(mice, u{i}), :), 1, 'omitnan'); end
m = mean(A, 1, 'omitnan');
end

function v = getf(s, f, n)
if isfield(s, f); v = s.(f)(:).'; else; v = nan(1, n); end
end
