function v4_fig_corr(D, G, P, C)
% V4_FIG_CORR  correlations with the shuffled control:
%   1  population mean vs every behaviour at every lag: blue r, grey 95 % band of the time-shifted behaviour, dashed 95 % line of its highest |r|
%   2  ROI x behaviour r at the best lag (dot: p < 0.01) per epoch, best lags, behaviour x behaviour
%   3  per-ROI r at one fixed lag (histograms; filled = p < 0.01)
s = v4_style();
%% 1 cross-correlation against shifts
X = C.xc;  bl = X.beh(isfield(X, X.beh));
if ~isempty(bl)
    nc = 4;  nr = ceil(numel(bl) / nc);
    fh = s.fig('Cross-correlation vs shifted behaviour', 24, 4 + 5 * nr);
    tl = tiledlayout(fh, nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
    s.title(tl, sprintf('%s | population mean vs behaviour; grey: %d shifts (>= %g s), dashed: 95 %% of the highest |r| of a shift; positive lag = behaviour later', D.short, P.n_shift, P.shift_min_s));
    for i = 1:numel(bl)
        b = bl{i};  d = X.(b);  a = nexttile(tl);  hold(a, 'on');
        fill(a, [X.lags, fliplr(X.lags)], [d.hi, fliplr(d.lo)], [0.6 0.6 0.6], 'FaceAlpha', 0.35, 'EdgeColor', 'none');
        plot(a, X.lags, d.mid, 'Color', [0.5 0.5 0.5]);
        yline(a, [-1 1] * d.peak95, '--', 'Color', [0.5 0.5 0.5]);  yline(a, 0, '-', 'Color', [0.7 0.7 0.7]);  xline(a, 0, ':');
        plot(a, X.lags, d.r, 'Color', s.col.(b), 'LineWidth', 1.6);
        plot(a, d.peak_lag, d.peak_r, 'o', 'MarkerFaceColor', s.col.(b), 'MarkerEdgeColor', 'w');
        xlim(a, [X.lags(1) X.lags(end)]);  ylim(a, [min(-0.45, 1.1 * min(d.r)), max(1, 1.1 * max(d.r))]);
        tag = '';  if d.p >= 0.01; tag = '  (n.s.)'; end
        title(a, sprintf('%s: r %+.2f at %+.1f s, p %.3f%s', s.lab.(b), d.peak_r, d.peak_lag, d.p, tag), 'FontWeight', 'normal', 'FontSize', 7);
        xlabel(a, 'lag (s)');  ylabel(a, 'r');
    end
    s.save(fh, P, fullfile(P.out_name, D.session), '03a_xcorr_shift');
end
%% 2 ROI x behaviour per epoch
R = C.roi;  ep = find(R.ok).';  sel = G.sel(:).';
if ~isempty(ep)
    ne = numel(ep);  bl = cellfun(@(b) s.lab.(b), R.beh, 'UniformOutput', false);
    fh = s.fig('Behaviour correlation per ROI', max(18, 4 + 4.6 * ne), 6 + max(5, 0.16 * numel(sel)) * 2 + 6);
    tl = tiledlayout(fh, 3, ne, 'TileSpacing', 'compact', 'Padding', 'compact');
    s.title(tl, sprintf('%s | ROI activity vs behaviour (selected ROIs, 1 s smoothing): r at the best lag within +-%g s, dot = p < 0.01 (%d shifts)', D.short, P.corr_max_lag_s, P.n_shift));
    for j = 1:ne
        e = ep(j);  a = nexttile(tl, j);
        imagesc(a, R.r(sel, :, e));  clim(a, [-0.8 0.8]);  colormap(a, s.div);  hold(a, 'on');
        [yy, xx] = find(R.p(sel, :, e) < 0.01);  plot(a, xx, yy, 'k.', 'MarkerSize', 4);
        xticks(a, 1:numel(bl));  xticklabels(a, bl);  xtickangle(a, 60);
        ttl = {s.stimname(R.epochs{e}), sprintf('%.0f s%s', R.len(e), ternary(R.shortened(e), ' (short: smaller shifts)', ''))};
        title(a, ttl, 'FontWeight', 'normal', 'FontSize', 7);
        if j == 1; yticks(a, 1:numel(sel));  yticklabels(a, string(sel));  a.YAxis.FontSize = 5;  ylabel(a, 'ROI'); else; yticks(a, []); end
        if j == ne; cb = colorbar(a);  cb.Label.String = 'r'; end
        a = nexttile(tl, ne + j);
        L = R.lag(sel, :, e);  h = imagesc(a, L);  set(h, 'AlphaData', double(R.p(sel, :, e) < 0.01));  clim(a, [-P.corr_max_lag_s P.corr_max_lag_s]);  colormap(a, s.div);
        xticks(a, 1:numel(bl));  xticklabels(a, bl);  xtickangle(a, 60);  yticks(a, []);
        title(a, 'best lag where p < 0.01 (+ = ROI follows)', 'FontWeight', 'normal', 'FontSize', 7);
        if j == ne; cb = colorbar(a);  cb.Label.String = 'lag (s)'; end
        a = nexttile(tl, 2 * ne + j);
        K = R.beh_cc(:, :, e);  imagesc(a, K);  clim(a, [-1 1]);  colormap(a, s.div);  axis(a, 'image');
        for q = 1:numel(bl); for w = 1:numel(bl); if isfinite(K(q, w)); text(a, w, q, sprintf('%.1f', K(q, w)), 'HorizontalAlignment', 'center', 'FontSize', 5); end; end; end
        xticks(a, 1:numel(bl));  xticklabels(a, bl);  xtickangle(a, 60);
        if j == 1; yticks(a, 1:numel(bl));  yticklabels(a, bl); else; yticks(a, []); end
        title(a, 'behaviour vs behaviour', 'FontWeight', 'normal', 'FontSize', 7);
    end
    s.save(fh, P, fullfile(P.out_name, D.session), '03b_roi_behaviour');
end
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
        xline(a, 0, ':', 'HandleVisibility', 'off');
        title(a, sprintf('%s (lag %g s): %d of %d p<0.01', s.lab.(fl{i}), v.lag, sum(v.p < 0.01), numel(v.p)), 'FontWeight', 'normal', 'FontSize', 7);
        xlabel(a, 'r');  ylabel(a, 'ROIs');
        if i == 1; legend(a, 'FontSize', 5, 'Location', 'northwest'); end
    end
    s.save(fh, P, fullfile(P.out_name, D.session), '03c_per_roi');
end
end

function v = ternary(c, a, b)
if c; v = a; else; v = b; end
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
