function v4_fig_corr(D, G, P, C)
% V4_FIG_CORR  correlations with the shuffled control:
%   1  population mean vs every behaviour at every lag: blue r, grey 95 % band of the time-shifted behaviour, dashed 95 % line of its highest |r|
%   2  does the correlation hold across the blocks?  per behaviour: r of every ROI in each block (chance level, blebs), r against lag, how much the
%      behaviour varied in the block; one behaviour x behaviour matrix
%   3  per-ROI r at one fixed lag (histograms; filled = p < 0.01)
%   Control blebs (when picked) are drawn in magenta in 1 (dotted = their mean, band = 95 % of the single blebs) and 3
s = v4_style();
%% 1 cross-correlation against shifts
X = C.xc;  bl = X.beh(isfield(X, X.beh));
if ~isempty(bl)
    nc = 4;  nr = ceil(numel(bl) / nc);
    fh = s.fig('Cross-correlation vs shifted behaviour', 24, 4 + 5 * nr);
    tl = tiledlayout(fh, nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
    ttl = {sprintf('%s | population mean vs behaviour; grey: %d shifts (>= %g s), dashed: 95 %% of the highest |r| of a shift; positive lag = behaviour later', D.short, P.n_shift, P.shift_min_s)};
    if isfield(X.(bl{1}), 'bleb')                       % r has no units: say how large the bleb signal is next to the axon signal
        ttl{2} = sprintf('magenta: control blebs (dotted = mean of %d, band = 95 %% of the single blebs) | size of the signal (SD): bleb mean %.3f, axon mean %.3f dF/F', ...
            G.bleb.n, std(G.bleb.pop, 'omitnan'), std(G.pop, 'omitnan'));
    end
    s.title(tl, ttl);
    for i = 1:numel(bl)
        b = bl{i};  d = X.(b);  a = nexttile(tl);  hold(a, 'on');
        fill(a, [X.lags, fliplr(X.lags)], [d.hi, fliplr(d.lo)], [0.6 0.6 0.6], 'FaceAlpha', 0.35, 'EdgeColor', 'none');
        plot(a, X.lags, d.mid, 'Color', [0.5 0.5 0.5]);
        yline(a, [-1 1] * d.peak95, '--', 'Color', [0.5 0.5 0.5]);  yline(a, 0, '-', 'Color', [0.7 0.7 0.7]);  xline(a, 0, ':');
        if isfield(d, 'bleb')
            fill(a, [X.lags, fliplr(X.lags)], [d.bleb_hi, fliplr(d.bleb_lo)], s.col.bleb, 'FaceAlpha', 0.18, 'EdgeColor', 'none');
            plot(a, X.lags, d.bleb, ':', 'Color', s.col.bleb, 'LineWidth', 1.8);
        end
        plot(a, X.lags, d.r, 'Color', s.col.(b), 'LineWidth', 1.6);
        plot(a, d.peak_lag, d.peak_r, 'o', 'MarkerFaceColor', s.col.(b), 'MarkerEdgeColor', 'w');
        lo_ = min(d.r);  hi_ = max(d.r);
        if isfield(d, 'bleb'); lo_ = min([lo_, d.bleb_lo]);  hi_ = max([hi_, d.bleb_hi]); end
        xlim(a, [X.lags(1) X.lags(end)]);  ylim(a, [min(-0.45, 1.1 * lo_), max(1, 1.1 * hi_)]);
        tag = '';  if d.p >= 0.01; tag = '  (n.s.)'; end
        t_ = {sprintf('%s: r %+.2f at %+.1f s, p %.3f%s', s.lab.(b), d.peak_r, d.peak_lag, d.p, tag)};
        if isfield(d, 'bleb'); t_{2} = sprintf('blebs: r %+.2f, p %.3f', d.bleb_peak_r, d.bleb_p); end
        title(a, t_, 'FontWeight', 'normal', 'FontSize', 7);
        xlabel(a, 'lag (s)');  ylabel(a, 'r');
    end
    s.save(fh, P, fullfile(P.out_name, D.session), '03a_xcorr_shift');
end
%% 2 does the correlation hold across the blocks?
if any(C.roi.ok); fig_blocks(D, G, P, C, s); end
%% 3 per-ROI r at a fixed lag
cp = C.perroi;  fl = fieldnames(cp);
if ~isempty(fl)
    nc = 3;  nr = ceil(numel(fl) / nc);
    fh = s.fig('Per-ROI coupling', 18, 4.5 * nr + 1);
    tl = tiledlayout(fh, nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
    s.title(tl, sprintf('%s | r of every ROI with each behaviour; filled = shift p < 0.01', D.short));
    ed = -1:0.05:1;
    rej = [];
    if P.show_rejected && ~isempty(D.fall); rej = rejected_r(D, G, P, fl); end
    for i = 1:numel(fl)
        v = cp.(fl{i});  a = nexttile(tl);  hold(a, 'on');
        sg = G.sig;  nz = ~G.sig;
        histogram(a, v.r(sg & v.p < 0.01), ed, 'FaceColor', s.col.pop, 'EdgeColor', 'none', 'DisplayName', 'signal-like p<0.01');
        histogram(a, v.r(sg & v.p >= 0.01), ed, 'DisplayStyle', 'stairs', 'EdgeColor', s.col.pop, 'DisplayName', 'signal-like n.s.');
        histogram(a, v.r(nz), ed, 'DisplayStyle', 'stairs', 'EdgeColor', s.col.noise, 'DisplayName', 'other accepted');
        if ~isempty(rej)                 % far more rejected than accepted ROIs: scaled to the number of accepted ones
            cnt = histcounts(rej.(fl{i}), ed) * D.nROI / max(1, numel(rej.(fl{i})));
            stairs(a, ed, [cnt, cnt(end)], 'Color', s.col.grey, 'DisplayName', 'rejected (scaled; always ''best'' dF/F)');
        end
        t_ = {sprintf('%s (lag %g s): %d of %d p<0.01', s.lab.(fl{i}), v.lag, sum(v.p < 0.01), numel(v.p))};
        if isfield(C.bleb_perroi, fl{i})
            q = C.bleb_perroi.(fl{i});
            histogram(a, q.r, ed, 'FaceColor', s.col.bleb, 'EdgeColor', s.col.bleb, 'FaceAlpha', 0.35, 'DisplayName', 'blebs');
            t_{2} = sprintf('blebs: %d of %d p<0.01, median r %+.2f (ROIs %+.2f)', sum(q.p < 0.01), numel(q.p), median(q.r, 'omitnan'), median(v.r(sg), 'omitnan'));
        end
        xline(a, 0, ':', 'HandleVisibility', 'off');
        title(a, t_, 'FontWeight', 'normal', 'FontSize', 7);
        xlabel(a, 'r');  ylabel(a, 'ROIs');
        if i == 1; legend(a, 'FontSize', 5, 'Location', 'northwest'); end
    end
    s.save(fh, P, fullfile(P.out_name, D.session), '03c_per_roi');
end
end

function fig_blocks(D, G, P, C, s)
% does the correlation hold across the blocks?  one column per behaviour; rows: how strong, at what lag, how much the behaviour varied at all
R = C.roi;  ep = find(R.ok).';  sel = G.sel(:).';  ne = numel(ep);  odd = C.agree.odd(:).';
cols = find(arrayfun(@(b) any(isfinite(reshape(R.r(sel, b, ep), [], 1))), 1:numel(R.beh)));      % brain shift comes last in R.beh
nc = numel(cols);
if nc == 0; return; end
nsel = numel(sel);  lag_s = R.lags / R.fs5;  Lm = lag_s(end);  Lr = round(Lm, 1);     % Lr: the same limit, for labels
bst = cellfun(@(k) s.block(k), R.epochs(ep));                 % colour, marker, short label of every block
tick = arrayfun(@(q) [bst(q).short, repmat('*', 1, double(R.shortened(ep(q))))], 1:ne, 'UniformOutput', false);
hasb = ~isempty(R.bleb_r);
%% shared y range of the two r rows
v = reshape(R.r(sel, cols, ep), [], 1);
if hasb; v = [v; reshape(prctile(R.bleb_r(:, cols, ep), [25 75], 1), [], 1)]; end
ylr = [min(-0.2, min(v) - 0.08), 1.05];
%% how much each behaviour varied in each block, relative to all blocks together
all_ix = unique([R.ixs{ep}]);
vary = nan(ne, nc);
for j = 1:nc
    y = R.Y5(cols(j), :);  sa = std(y(all_ix), 'omitnan');
    for q = 1:ne
        yy = y(R.ixs{ep(q)});
        if mean(isfinite(yy)) >= 0.7; vary(q, j) = std(yy, 'omitnan') / sa; end
    end
end
ylv = [0, max([1.4; 1.08 * vary(:)])];

fh = s.fig('Behaviour correlation per block', max(24, 3.9 * nc + 2.5), 26);
tl = tiledlayout(fh, 18, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('%s | does the axon - behaviour correlation hold across the blocks?', D.short), 'FontSize', 10, 'FontWeight', 'bold', 'Interpreter', 'none');
subtitle(tl, sprintf(['%d ROIs of the population; %g s smoothing, no band-pass (so r differs from figure 4); best lag within +-%g s; ' ...
    'p from %d circular shifts; * short block (smaller shifts)'], nsel, P.corr_smooth_s, Lr, P.n_shift), 'FontSize', 8, 'Color', s.ink2);
for j = 1:nc
    b = cols(j);  isctl = strcmp(R.beh{b}, 'RigidShift');
    Y = reshape(R.r(sel, b, ep), nsel, ne);  Pm = reshape(R.p(sel, b, ep), nsel, ne);  med = median(Y, 1, 'omitnan');
    %% row 1: how strong
    a = nexttile(tl, j, [6 1]);  hold(a, 'on');
    for q = 1:ne
        c_ = median(R.crit(sel, b, ep(q)), 'omitnan');
        patch(a, q + [-0.42 0.42 0.42 -0.42], [-1 -1 1 1] * c_, s.band, 'EdgeColor', 'none');
    end
    yline(a, 0, '-', 'Color', s.dot);
    plot(a, 1:ne, Y.', '-', 'Color', [0.74 0.74 0.72], 'LineWidth', 0.5);
    [I, J] = find(Pm < 0.01);  if ~isempty(I); scatter(a, J - 0.08, Y(sub2ind(size(Y), I, J)), 8, s.dot * 0.8, 'filled'); end
    [I, J] = find(Pm >= 0.01);  if ~isempty(I); scatter(a, J - 0.08, Y(sub2ind(size(Y), I, J)), 9, s.dot * 0.8, 'LineWidth', 0.6); end
    if hasb
        B = reshape(R.bleb_r(:, b, ep), size(R.bleb_r, 1), ne);  bm = median(B, 1, 'omitnan');  bq = prctile(B, [25 75], 1);
        errorbar(a, (1:ne) + 0.22, bm, bm - bq(1, :), bq(2, :) - bm, 'o', 'Color', s.col.bleb, 'MarkerFaceColor', s.col.bleb, 'MarkerSize', 3.5, 'CapSize', 0, 'LineWidth', 1);
    end
    plot(a, 1:ne, med, '-', 'Color', s.ink, 'LineWidth', 1.8);
    for q = 1:ne; scatter(a, q, med(q), 52, bst(q).col, bst(q).mark, 'filled', 'MarkerEdgeColor', s.ink, 'LineWidth', 0.6); end
    if C.agree.clear                                     % numbers of the odd ROIs at the last block, pushed apart when they would overlap
        [~, io] = ismember(odd, sel);  yo = Y(io, ne);  [yo, k] = sort(yo);  on_ = odd(k);
        for i = 2:numel(yo); yo(i) = max(yo(i), yo(i - 1) + 0.06 * diff(ylr)); end
        for i = 1:numel(yo); text(a, ne + 0.33, yo(i), sprintf('%d', on_(i)), 'FontSize', 7, 'Color', s.ink2); end
    end
    xlim(a, [0.5, ne + 0.7]);  ylim(a, ylr);  xticks(a, 1:ne);  xticklabels(a, tick);  xtickangle(a, 45);  a.XAxis.FontSize = 7;
    nm = s.lab.(R.beh{b});  col_t = s.ink;  if isctl; nm = [nm ' (control)'];  col_t = s.ink2; end
    title(a, {nm, sprintf('median r %+.2f to %+.2f', min(med), max(med))}, 'FontSize', 8.5, 'Color', col_t);
    if j == 1; ylabel(a, {'HOW STRONG?', 'r at the best lag'}); else; yticklabels(a, []); end
    %% row 2: when
    a = nexttile(tl, 6 * nc + j, [4 1]);  hold(a, 'on');
    xline(a, 0, ':', 'Color', s.ink2);  yline(a, 0, '-', 'Color', s.dot);
    for q = 1:ne
        M = median(reshape(R.curve(sel, :, b, ep(q)), nsel, []), 1, 'omitnan');
        plot(a, lag_s, M, 'Color', bst(q).col, 'LineWidth', 1.3);
        [~, k] = max(abs(M));
        face = bst(q).col;  if k == 1 || k == numel(M); face = [1 1 1]; end          % open: no peak inside the lag window
        plot(a, lag_s(k), M(k), bst(q).mark, 'MarkerSize', 6, 'MarkerFaceColor', face, 'MarkerEdgeColor', bst(q).col, 'LineWidth', 1.1);
    end
    xlim(a, 1.08 * [-Lm Lm]);  ylim(a, ylr);  xticks(a, [-Lr 0 Lr]);  xtickangle(a, 0);  xlabel(a, 'lag (s)');
    if j == 1; ylabel(a, {'WHEN?', 'median r over ROIs'}); else; yticklabels(a, []); end
    %% row 3: did the behaviour vary
    a = nexttile(tl, 10 * nc + j, [3 1]);  hold(a, 'on');
    for q = 1:ne; if isfinite(vary(q, j)); bar(a, q, vary(q, j), 0.7, 'FaceColor', bst(q).col, 'EdgeColor', 'none'); else; text(a, q, 0.1, 'n/a', 'FontSize', 7, 'HorizontalAlignment', 'center'); end; end
    yline(a, 1, ':', 'Color', s.ink2);
    xlim(a, [0.5, ne + 0.7]);  ylim(a, ylv);  xticks(a, 1:ne);  xticklabels(a, []);
    if j == 1; ylabel(a, {'DID IT VARY?', 'SD / all blocks'}); else; yticklabels(a, []); end
end
%% which behaviours are the same thing (median over the blocks)
nm_ = cellfun(@(n) s.lab.(n), R.beh(cols), 'UniformOutput', false);
K = median(R.beh_cc(cols, cols, ep), 3, 'omitnan');
w = max(2, min(nc - 1, ceil(nc / 2)));
a = nexttile(tl, 13 * nc + 1, [5 w]);
imagesc(a, K);  clim(a, [-1 1]);  colormap(a, s.div);  axis(a, 'image');
for i = 1:nc; for j = 1:nc; if isfinite(K(i, j)); text(a, j, i, sprintf('%.1f', K(i, j)), 'HorizontalAlignment', 'center', 'FontSize', 7); end; end; end
xticks(a, 1:nc);  xticklabels(a, nm_);  xtickangle(a, 40);  yticks(a, 1:nc);  yticklabels(a, nm_);  a.FontSize = 7;  a.TickLength = [0 0];
title(a, 'Which behaviours move together? (r, median over blocks)', 'FontSize', 8.5, 'Interpreter', 'none');
%% key
a = nexttile(tl, 13 * nc + w + 1, [5, nc - w]);  hold(a, 'on');  axis(a, 'off');  xlim(a, [0 1]);  ylim(a, [0 1]);
for q = 1:ne
    y = 0.96 - 0.085 * (q - 1);
    plot(a, 0.03, y, bst(q).mark, 'MarkerSize', 7, 'MarkerFaceColor', bst(q).col, 'MarkerEdgeColor', bst(q).col);
    text(a, 0.07, y, sprintf('%s, %.0f s', tick{q}, R.len(ep(q))), 'FontSize', 8, 'Interpreter', 'none');
end
txt = {'HOW STRONG', 'thin lines: single ROIs (open dot: p >= 0.01)', 'black: median; symbol: the block', 'grey band: chance (99 % of shifts)', ...
    'WHEN', 'positive lag: the axon follows', 'open symbol: no peak inside the lag window', 'flat curve: only a slow co-variation', ...
    'DID IT VARY', 'low bar: the behaviour barely changed in', 'that block, so its r says little'};
if hasb; txt = [txt(1:4), {'magenta: control blebs (median, quartiles)'}, txt(5:end)]; else; txt{end + 1} = '(no control blebs picked)'; end
if C.agree.clear; txt{end + 1} = 'numbers: the odd ROIs of figure 4'; end
text(a, 0.36, 0.99, txt, 'FontSize', 7.5, 'VerticalAlignment', 'top', 'Color', s.ink2, 'Interpreter', 'none');
s.save(fh, P, fullfile(P.out_name, D.session), '03b_roi_behaviour');
end

function rej = rejected_r(D, G, P, fl)
% r of up to 400 rejected suite2p ROIs at the same lags (same dF/F recipe)
n = v4_num();  dt = G.dt;
Fl = load(D.fall.file, 'F', 'Fneu');
id = find(~D.fall.iscell);
if numel(id) > 400; rs = RandStream('mt19937ar', 'Seed', 0);  id = sort(id(randperm(rs, numel(id), 400))); end
Fg = n.bin(D.tca, double(Fl.F(id, :)), G.edges);  Fng = n.bin(D.tca, double(Fl.Fneu(id, :)), G.edges);
Fc = Fg - P.neuropil_factor * Fng;  w = floor(2 * P.base_win_s / dt) + 1;  step = max(1, round(P.base_step_s / dt));
rej = struct();  dff = nan(size(Fc));
for i = 1:size(Fc, 1)
    x = Fc(i, :);  x(~isfinite(x)) = median(x(isfinite(x)));
    F0 = n.gauss(n.runprct(x, w, P.base_prct, step), P.base_smooth_s / dt);
    dff(i, :) = (Fc(i, :) - F0) ./ max(F0, P.dff_floor);
end
dff = dff(median(Fc, 2, 'omitnan') > 5, :);
if isempty(P.xc_filter)
    flt = @(v) movmean(v, max(1, round(P.corr_smooth_s / dt)), 'omitnan') - mean(v, 'omitnan');
else
    flt = @(v) n.nsmooth(v, P.xc_filter(1) / dt) - n.nsmooth(v, P.xc_filter(2) / dt);
end
for i = 1:numel(fl)
    b = fl{i};  y = flt(G.beh.(b));  lagb = 0;  if strcmp(b, 'pupil'); lagb = round(P.pupil_lag_s / dt); end
    y = [y(lagb + 1:end), nan(1, lagb)];
    r = nan(size(dff, 1), 1);
    for q = 1:size(dff, 1)
        x = flt(dff(q, :));  m = isfinite(x) & isfinite(y);
        c = corrcoef(x(m), y(m));  r(q) = c(1, 2);
    end
    rej.(b) = r;
end
end
