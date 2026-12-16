function v4_fig_encoding(D, G, P, T, E)
% V4_FIG_ENCODING  what explains the axon signal: one question per panel, the answer in its title (held-out R2 of the regression, v4_encoding).
%   A  the population signal and what all predictors together predict for minutes the model never saw (with the behaviour underneath)
%   B  each predictor ALONE | C  what each predictor adds that no other has (unique) | D  the same in the grey break, between squares and during the square
%   E  how many single axons each predictor explains above chance
s = v4_style();
if ~E.ok; fprintf('Regression figure skipped: %s\n', E.why); return; end
ib = find(E.kind == 2, 1);  ir = find(E.kind == 1);
order = {'square', 'reward', 'lick', 'pupil', 'whisk', 'face', 'loco', 'grey'};
keys = order(ismember(order, E.keys));
lab = cellfun(@(k) E.labels{strcmp(E.keys, k)}, keys, 'UniformOutput', false);
colg = struct('square', [0.165 0.471 0.839], 'reward', [0.85 0.65 0.13], 'lick', s.col.lick, 'pupil', s.col.pupil, 'whisk', s.col.whisk, 'face', s.col.pad, 'loco', s.col.loco, ...
    'grey', s.col.grey, 'behaviour', [0.35 0.35 0.35], 'task', [0.55 0.65 0.80], 'full', [0 0 0]);
fh = s.fig('Regression: what explains the axon signal', 30, 33);
tl = tiledlayout(fh, 11, 6, 'TileSpacing', 'compact', 'Padding', 'compact');
s.title(tl, sprintf('%s | regression of the population signal (%d signal-like ROIs), held-out minutes, %d columns, %.0f min usable; chance = 95th percentile of %d shifted signals', ...
    D.short, numel(ir), E.p, E.seconds / 60, E.n_null));
%% A: example
[w0, w1] = example_window(E, 300);
sel = E.t >= w0 & E.t <= w1;  t = E.t(sel) - w0;
a = nexttile(tl, 1, [2 6]);  hold(a, 'on');
y = E.Y(sel, 1);  pf = E.pred.full(sel, 1);
for b = 1:numel(T.brk); x0 = max(T.brk(b).t0 - w0, 0); x1 = min(T.brk(b).t1 - w0, 300); if x1 > x0; fill(a, [x0 x1 x1 x0], [-1 -1 1 1] * 1e3, s.col.grey, 'FaceAlpha', 0.18, 'EdgeColor', 'none'); end; end
plot(a, t, y, 'Color', [0 0 0], 'LineWidth', 0.9);  plot(a, t, pf, 'Color', [0.05 0.25 0.65], 'LineWidth', 1.1);
so = T.on(T.on >= w0 & T.on <= w1) - w0;
for x = so(:).'; xline(a, x, '-', 'Color', [0.165 0.471 0.839], 'Alpha', 0.45); end
yl = [min(y), max(y)];  yl = yl + [-0.08 0.35] * diff(yl);  ylim(a, yl);  xlim(a, [0 300]);  ylabel(a, 'dF/F, drift removed');
set(a, 'XTickLabel', []);
ra = E.r2.full(1, 1);  chn = prctile(E.null.full(1, :), 95);
legend(a, {'population signal', 'predicted for held-out minutes (all predictors)'}, 'FontSize', 6.5, 'Location', 'northeast', 'Box', 'off', 'Orientation', 'horizontal');
title(a, sprintf('A  All predictors together reproduce the population signal for minutes the model never saw: R^2 = %.2f (chance < %.2f)', ra, chn), 'FontSize', 8.5, 'FontWeight', 'normal');
text(a, 0.005, 0.97, 'light blue lines = square onsets, grey = grey break', 'Units', 'normalized', 'FontSize', 6.5, 'VerticalAlignment', 'top', 'Color', [0.3 0.3 0.3]);
a = nexttile(tl, 13, [2 6]);  hold(a, 'on');
bk = {'pupil', 'whisk', 'pad', 'loco', 'lick'};  bl = {'pupil', 'whisking', 'face motion', 'locomotion', 'licks'};  off = 0;  h = gobjects(0);  lg = {};
for i = 1:numel(bk)
    if ~isfield(E.beh, bk{i}); continue; end
    v = E.beh.(bk{i})(sel);
    if strcmp(bk{i}, 'lick'); v = v / max(1e-9, max(v)) * 3; else; f_ = isfinite(v); v(f_) = max(min(v(f_), 4), -2); end          % (max / min ignore NaN: clip only the finite samples)
    off = off + 4.2;
    h(end + 1) = plot(a, t, v + off, 'Color', s.col.(bk{i}), 'LineWidth', 0.8); %#ok<AGROW>
    lg{end + 1} = bl{i}; %#ok<AGROW>
end
xlim(a, [0 300]);  ylim(a, [-1 off + 4]);  set(a, 'YTick', []);  xlabel(a, 's');
legend(a, h, lg, 'FontSize', 6, 'Location', 'northeastoutside', 'Box', 'off');
title(a, 'behaviour in the same minutes (z-scored; the model sees each at lags from -3 to +4 s)', 'FontSize', 8, 'FontWeight', 'normal');
%% B: alone
a = nexttile(tl, 25, [2 3]);
nm = [keys, {'behaviour', 'task', 'full'}];  nm_lab = [lab, {'all behaviour', 'all task events', 'all together'}];
ok = [true(1, numel(keys)), isfield(E.r2, 'alone_behaviour'), isfield(E.r2, 'alone_task'), true];
nm = nm(ok);  nm_lab = nm_lab(ok);
vals = nan(1, numel(nm));  chn = vals;  bl_ = vals;  cil = vals;  cih = vals;  cl = cell(1, numel(nm));
for i = 1:numel(nm)
    fld = ['alone_' nm{i}];  if strcmp(nm{i}, 'full'); fld = 'full'; end
    vals(i) = E.r2.(fld)(1, 1);  chn(i) = prctile(E.null.(fld)(1, :), 95);  cil(i) = E.ci.(fld)(1, 1);  cih(i) = E.ci.(fld)(1, 2);
    if ~isempty(ib); bl_(i) = E.r2.(fld)(1, ib); end
    cl{i} = colg.(nm{i});
end
bars(a, vals, chn, bl_, cil, cih, cl, nm_lab);
ylabel(a, 'held-out R^2');
[~, im] = max(vals(1:numel(keys)));
title(a, sprintf('B  On its own, %s explains most (%.0f %%); all together %.0f %%', lower(nm_lab{im}), 100 * vals(im), 100 * vals(end)), 'FontSize', 8, 'FontWeight', 'normal');
%% C: unique
a = nexttile(tl, 28, [2 3]);
if isfield(E.uniq, keys{1})
    v = cellfun(@(k) E.uniq.(k)(1, 1), keys);  c0 = cellfun(@(k) prctile(E.uniq_null.(k)(1, :), 95), keys);
    b0 = nan(size(v));  if ~isempty(ib); b0 = cellfun(@(k) E.uniq.(k)(1, ib), keys); end
    bars(a, v, c0, b0, [], [], cellfun(@(k) colg.(k), keys, 'UniformOutput', false), lab);
    ylabel(a, 'R^2 lost when removed');
    above = lab(v > c0);
    if isempty(above); ttl = {'C  No predictor adds anything the others do not already explain'};
    else; ttl = {sprintf('C  Beyond what the others explain, %s add%s a little', strjoin(lower(above), ', '), ternary(numel(above) == 1, 's', '')), sprintf('(at most %.2f of the variance; above chance)', max(v(v > c0)))}; end
    title(a, ttl, 'FontSize', 8, 'FontWeight', 'normal');
end
%% D: per epoch
a = nexttile(tl, 37, [2 3]);  hold(a, 'on');
ne = numel(E.epochs);  sets = {'full', 'alone_behaviour', 'alone_task'};  sets = sets(isfield(E.r2, sets));  sl = {'all together', 'behaviour only', 'task events only'};  sc = {[0 0 0], colg.behaviour, colg.task};
fl = -0.3;
for e = 1:ne
    for j = 1:numel(sets)
        xx = e + (j - 2) * 0.27;  v = E.r2.(sets{j})(e, 1);  c0 = prctile(E.null.(sets{j})(e, :), 95);
        bar(a, xx, max(v, fl), 0.25, 'FaceColor', sc{j}, 'EdgeColor', 'none');
        line(a, xx + [-0.12 0.12], [c0 c0], 'Color', [0.85 0.1 0.1], 'LineWidth', 1.1);
        if v < fl; text(a, xx, fl + 0.02, sprintf('%.1f', v), 'HorizontalAlignment', 'center', 'FontSize', 6, 'Color', 'w', 'Rotation', 90); end
    end
end
ylim(a, [fl 1.0]);  xlim(a, [0.4 ne + 0.6]);  yline(a, 0, 'k-', 'LineWidth', 0.5);
set(a, 'XTick', 1:ne, 'XTickLabel', arrayfun(@(e) sprintf('%s (%.0f s)', strrep(E.epochs{e}, 'between', 'between squares'), E.epoch_s(e)), 1:ne, 'UniformOutput', false), 'XTickLabelRotation', 20, 'FontSize', 7);
ylabel(a, 'held-out R^2');  hh = arrayfun(@(j) bar(a, nan, nan, 'FaceColor', sc{j}, 'EdgeColor', 'none'), 1:numel(sets));
hh(end + 1) = plot(a, nan, nan, '-', 'Color', [0.85 0.1 0.1], 'LineWidth', 1.1);
legend(a, hh, [sl(1:numel(sets)), {'chance (95th pct)'}], 'FontSize', 6, 'Location', 'north', 'Box', 'off', 'NumColumns', 2);
ib_ = find(strcmp(E.epochs, 'square'), 1);  iw = find(strcmp(E.epochs, 'between'), 1);
if ~isempty(ib_) && ~isempty(iw)
    ttl = sprintf('D  Explained as well in the square (%.2f) as between squares (%.2f)', E.r2.full(ib_, 1), E.r2.full(iw, 1));
    if E.r2.full(ib_, 1) < E.r2.full(iw, 1) - 0.1; ttl = sprintf('D  Explained worse in the square (%.2f) than between squares (%.2f)', E.r2.full(ib_, 1), E.r2.full(iw, 1)); end
else; ttl = 'D  Explained in every epoch?'; end
if any(strcmp(E.epochs, 'grey')); ttl = {ttl, sprintf('grey break: %.2f (bars cut at %.1f; the model does not carry over to the grey screen)', E.r2.full(strcmp(E.epochs, 'grey'), 1), fl)}; end
title(a, ttl, 'FontSize', 8, 'FontWeight', 'normal');
%% E: single axons
a = nexttile(tl, 40, [2 3]);  hold(a, 'on');
fr = nan(1, numel(keys));  md = fr;
for i = 1:numel(keys)
    fld = ['alone_' keys{i}];
    c0 = prctile(E.null_roi.(fld)(1, :), 95);
    r = E.r2.(fld)(1, ir);  fr(i) = mean(r > c0);  md(i) = median(r);
end
for i = 1:numel(keys); bar(a, i, fr(i), 0.6, 'FaceColor', colg.(keys{i}), 'EdgeColor', 'none'); text(a, i, fr(i) + 0.03, sprintf('%.2f', md(i)), 'HorizontalAlignment', 'center', 'FontSize', 6); end
ylim(a, [0 1.15]);  xlim(a, [0.4 numel(keys) + 0.6]);  set(a, 'XTick', 1:numel(keys), 'XTickLabel', lab, 'XTickLabelRotation', 30);  ylabel(a, 'share of axons above chance');
[~, jm] = max(md);
title(a, {sprintf('E  %s explains the most per axon (median R^2 %.2f; %.0f %% of the axons above chance)', ucfirst(lab{jm}), md(jm), 100 * fr(jm)), 'number on top of a bar = median R^2 of the axons'}, 'FontSize', 8, 'FontWeight', 'normal');
%% F: single axons, all together
a = nexttile(tl, 49, [2 3]);  hold(a, 'on');
rf = E.r2.full(1, ir);  [rs_, o] = sort(rf, 'descend');
bar(a, 1:numel(rs_), rs_, 0.8, 'FaceColor', [0.05 0.25 0.65], 'EdgeColor', 'none');
c0 = prctile(E.null_roi.full(1, :), 95);  yline(a, c0, '-', 'Color', [0.85 0.1 0.1], 'LineWidth', 1);
if ~isempty(ib); plot(a, numel(rs_) + 2, E.r2.full(1, ib), 's', 'MarkerFaceColor', s.col.bleb, 'MarkerEdgeColor', 'none', 'MarkerSize', 5); text(a, numel(rs_) + 2.7, E.r2.full(1, ib), 'blebs', 'FontSize', 6, 'Color', s.col.bleb); end
plot(a, 0, E.r2.full(1, 1), 'k>', 'MarkerFaceColor', 'k', 'MarkerSize', 4);
xlim(a, [-1 numel(rs_) + 6]);  ylabel(a, 'held-out R^2, all predictors');  xlabel(a, sprintf('%d signal-like axons, sorted (black triangle = population mean)', numel(rs_)));
title(a, {sprintf('F  Single axons: median R^2 %.2f (range %.2f..%.2f), %d of %d above chance', median(rs_), min(rs_), max(rs_), sum(rs_ > c0), numel(rs_)), ternary(isempty(ib), 'no control blebs picked for this recording', sprintf('control blebs %.2f', E.r2.full(1, max(ib, 1))))}, 'FontSize', 8, 'FontWeight', 'normal');
%% notes
a = nexttile(tl, 52, [2 3]);  axis(a, 'off');
t = {'How to read:', ...
    '  R^2 = share of the signal''s variance (around its resting level) predicted for held-out 60 s chunks; 0 = no better than rest, negative = worse.', ...
    '  Red marks / chance = 95th percentile of the same model fitted to the population signal shifted by >= 2 min against the design.', ...
    '  Alone = a model with only that predictor''s columns.  Unique = full model minus the model without it.  Behaviours share their explanation, so', ...
    '  the alone values add up to more than the full model and the unique values to less.', ...
    sprintf('  Columns: %s.', strjoin(cellfun(@(k, l) sprintf('%s %d', l, E.n_cols(find(strcmp(fieldnames(E.cols), k)))), keys, lab, 'UniformOutput', false), ', '))};
t = [t, cellfun(@(x) ['  note: ' x], E.notes, 'UniformOutput', false)];
text(a, 0, 1, t, 'VerticalAlignment', 'top', 'FontSize', 6.5, 'Interpreter', 'none');
s.save(fh, P, fullfile(P.out_name, D.session), '15a_regression');
end

function bars(a, v, chance, bleb, cil, cih, cols, labels)
if isempty(cih); cih = nan(size(v)); end
% one bar per predictor (population), a thin magenta bar for the control blebs beside it, a red tick at the chance level, a black line for the interval
s = v4_style();
hold(a, 'on');
for i = 1:numel(v)
    bar(a, i - 0.12, v(i), 0.36, 'FaceColor', cols{i}, 'EdgeColor', 'none');
    if isfinite(bleb(i)); bar(a, i + 0.22, bleb(i), 0.16, 'FaceColor', s.col.bleb, 'EdgeColor', 'none'); end
    line(a, i - 0.12 + [-0.2 0.2], [chance(i) chance(i)], 'Color', [0.85 0.1 0.1], 'LineWidth', 1.1);
    if ~isempty(cil) && isfinite(cil(i)); line(a, [i - 0.12 i - 0.12], [cil(i) cih(i)], 'Color', 'k', 'LineWidth', 0.8); end
end
yline(a, 0, 'k-', 'LineWidth', 0.5);
set(a, 'XTick', 1:numel(v), 'XTickLabel', labels, 'XTickLabelRotation', 30);  xlim(a, [0.4 numel(v) + 0.6]);
bf = bleb(isfinite(bleb));  bf = bf(:);  ch_ = cih(isfinite(cih));  ch_ = ch_(:);
mx = max([v(:); bf; ch_; 0.05]);  mn = min([v(:); bf; 0]);
ylim(a, [min(mn * 1.2, -0.02), mx * 1.25]);
hb = bar(a, nan, nan, 'FaceColor', s.col.bleb, 'EdgeColor', 'none');  hc = plot(a, nan, nan, '-', 'Color', [0.85 0.1 0.1], 'LineWidth', 1.1);
if any(isfinite(bleb)); legend(a, [hb hc], {'control blebs (not axons)', 'chance (95th pct)'}, 'FontSize', 6, 'Location', 'northwest', 'Box', 'off'); else; legend(a, hc, {'chance (95th pct)'}, 'FontSize', 6, 'Location', 'northwest', 'Box', 'off'); end
end

function [w0, w1] = example_window(E, len)
% the 300 s stretch with the most variable population signal that is (almost) fully usable and holds at least one square onset (or any stretch if there is none)
t = E.t;  y = E.Y(:, 1);  dt = median(diff(t));  L = round(len / dt);  st = 1:round(10 / dt):numel(t) - L;
w0 = t(1);
for thr = [0.98 0.9 0.8 0.6 0.4 0]            % fully usable stretches first; a recording with no such stretch falls back to the best covered one
    best = -inf;
    for i = st
        seg = i:i + L - 1;
        if mean(E.use(seg)) < thr; continue; end
        v = var(y(seg), 'omitnan');
        if v > best; best = v;  w0 = t(i); end
    end
    if isfinite(best); break; end
end
w1 = w0 + len;
end

function v = ternary(c, a, b)
if c; v = a; else; v = b; end
end

function t = ucfirst(t)
if ~isempty(t); t(1) = upper(t(1)); end
end
