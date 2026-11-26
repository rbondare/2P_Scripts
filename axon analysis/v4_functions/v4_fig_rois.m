function v4_fig_rois(D, G, P, C)
% V4_FIG_ROIS  field of view with every suite2p ROI outline, max projection with the accepted ROIs numbered, ROIs coloured by their coupling with pad
%   motion, ROI table, ROI x ROI correlation (1-30 s band-pass), correlation against distance, PCA loadings, tuning curves
s = v4_style();
clsc = repmat(s.col.pop, D.nROI, 1);  clsc(G.noise, :) = repmat(s.col.noise, sum(G.noise), 1);  clsc(G.neuropil, :) = repmat(s.col.neuropil, sum(G.neuropil), 1);
%% figure 1: images
if ~isempty(D.fall)
    ops = D.fall.ops;  mi = double(ops.meanImg);  mp = double(ops.max_proj);
    % max_proj is cropped by suite2p: find the offset from meanImg_crop (an exact crop of meanImg)
    off = [0 0];
    if isfield(ops, 'meanImg_crop'); off = crop_offset(mi, double(ops.meanImg_crop)); end
    [Ly, Lx] = size(mi);  asp = Ly / Lx;
    fh = s.fig('ROI outlines', 26, min(32, 3 + 3 * 26 * asp));
    tl = tiledlayout(fh, 3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    s.title(tl, sprintf('%s | outlines: blue signal-like, amber noise-like, purple Fc <= 0, grey = other suite2p ROIs', D.short));
    a = nexttile(tl);  img(a, mi, [1 Lx], [1 Ly]);  title(a, 'mean image, every suite2p ROI outline', 'FontWeight', 'normal');
    others = setdiff(1:numel(D.fall.stat), D.fall.roi_stat(isfinite(D.fall.roi_stat)));
    for j = others
        if isfield(D.fall.stat{j}, 'inmerge') && double(D.fall.stat{j}.inmerge) > 0; continue; end     % constituent of a merged ROI
        outline(a, D.fall.stat{j}, [0.6 0.6 0.6], 0.2);
    end
    for r = 1:D.nROI
        if isfinite(D.fall.roi_stat(r)); outline(a, D.fall.stat{D.fall.roi_stat(r)}, clsc(r, :), 0.8); end
    end
    if isfinite(D.um_per_px)
        len = 20 / D.um_per_px;
        plot(a, [Lx - len - 15, Lx - 15], [Ly - 15, Ly - 15], 'w', 'LineWidth', 2.5);
        text(a, Lx - 15 - len / 2, Ly - 28, '20 um', 'Color', 'w', 'HorizontalAlignment', 'center', 'FontSize', 7);
    end
    a = nexttile(tl);  img(a, mp, off(2) + [1 size(mp, 2)], off(1) + [1 size(mp, 1)]);  title(a, 'max projection, accepted ROIs numbered', 'FontWeight', 'normal');
    for r = 1:D.nROI
        if ~isfinite(D.fall.roi_stat(r)); continue; end
        outline(a, D.fall.stat{D.fall.roi_stat(r)}, clsc(r, :), 0.6);
        text(a, D.cent(r, 2) + 1, D.cent(r, 1) + 1, sprintf('%d', r), 'Color', 'y', 'FontSize', 6, 'HorizontalAlignment', 'center');
    end
    a = nexttile(tl);  img(a, mi, [1 Lx], [1 Ly]);
    if isfield(C.perroi, 'pad')
        rv = C.perroi.pad.r;  lim = max(0.3, max(abs(rv), [], 'omitnan'));  cm = s.div;
        for r = 1:D.nROI
            if ~isfinite(D.fall.roi_stat(r)) || ~isfinite(rv(r)); continue; end
            c = cm(max(1, min(256, round((rv(r) / lim + 1) * 127.5) + 1)), :);
            st = D.fall.stat{D.fall.roi_stat(r)};
            hold(a, 'on');  plot(a, double(st.xpix) + 1, double(st.ypix) + 1, '.', 'Color', c, 'MarkerSize', 2);
        end
        title(a, sprintf('ROIs coloured by r with pad motion (blue %+.2f ... red %+.2f)', -lim, lim), 'FontWeight', 'normal');
    end
    s.save(fh, P, fullfile(P.out_name, D.session), '02a_outlines');
end
%% figure 2: table, correlation, distance, PCA, tuning
Xf = C.Xf;  K = corrcoef(Xf.', 'Rows', 'pairwise');
sg = find(G.sig);
ord = (1:D.nROI).';
if D.nROI > 2
    Dm = max(0, 1 - K);  Dm(1:D.nROI + 1:end) = 0;  Dm = (Dm + Dm.') / 2;
    Dm(~isfinite(Dm)) = 1;
    ord = leaf_order(linkage(squareform(Dm, 'tovector'), 'average'), D.nROI);
end
fh = s.fig('ROI correlations', 24, 20);
tl = tiledlayout(fh, 3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
s.title(tl, sprintf('%s | ROI structure (traces band-passed %s s)', D.short, mat2str(P.xc_filter)));
a = nexttile(tl);  imagesc(a, K(ord, ord));  axis(a, 'image');  clim(a, [-1 1]);  colormap(a, s.div);  cb = colorbar(a);  cb.Label.String = 'r';
iu = triu(true(numel(sg)), 1);  Ks = K(sg, sg);
title(a, sprintf('ROI x ROI r (clustered), median signal-like %.2f', median(Ks(iu), 'omitnan')), 'FontWeight', 'normal', 'FontSize', 7);
xticks(a, []);  yticks(a, []);
a = nexttile(tl);  hold(a, 'on');
if numel(sg) >= 4 && isfinite(D.um_per_px)
    xy = D.cent(sg, 1:2) * D.um_per_px;  dd = squareform(pdist(xy));
    plot(a, dd(iu), Ks(iu), '.', 'Color', s.col.pop, 'MarkerSize', 4);
    rho = corr(dd(iu), Ks(iu), 'Type', 'Spearman', 'Rows', 'complete');
    rs = RandStream('mt19937ar', 'Seed', 1);  nul = zeros(500, 1);
    for q = 1:500
        p_ = randperm(rs, numel(sg));  d2 = dd(p_, p_);  nul(q) = corr(d2(iu), Ks(iu), 'Type', 'Spearman', 'Rows', 'complete');
    end
    title(a, sprintf('r vs distance: rho %+.2f, p %.3f', rho, (1 + sum(abs(nul) >= abs(rho))) / 501), 'FontWeight', 'normal', 'FontSize', 7);
else
    title(a, 'r vs distance: not enough ROIs', 'FontWeight', 'normal', 'FontSize', 7);
end
xlabel(a, 'distance (um)');  ylabel(a, 'r');
a = nexttile(tl);  hold(a, 'on');
if numel(sg) >= 3
    Zs = Xf(sg, all(isfinite(Xf(sg, :)), 1));  Zs = (Zs - mean(Zs, 2)) ./ std(Zs, 0, 2);
    [V, E] = eig(corrcoef(Zs.'));  [e, o] = sort(diag(E), 'descend');  V = V(:, o);
    if mean(V(:, 1) > 0) < 0.5; V(:, 1) = -V(:, 1); end
    plot(a, V(:, 1), '.-', 'MarkerSize', 9);  plot(a, V(:, min(2, size(V, 2))), '.-', 'MarkerSize', 9);  yline(a, 0, ':');
    title(a, sprintf('PCA of signal-like ROIs: PC1 %.0f %%, PC2 %.0f %% of variance', 100 * e(1) / sum(e), 100 * e(2) / sum(e)), 'FontWeight', 'normal', 'FontSize', 7);
    xlabel(a, 'signal-like ROI');  ylabel(a, 'loading');  legend(a, {'PC1', 'PC2'}, 'FontSize', 6);
end
%% tuning curves
tb = {'pupil', 'pad', 'whisk', 'jaw', 'loco'};
a = nexttile(tl, [1 2]);  hold(a, 'on');
for i = 1:numel(tb)
    if isfield(C.tuning, tb{i})
        nb_ = numel(C.tuning.(tb{i}));
        plot(a, ((1:nb_) - 0.5) / nb_ * 100, C.tuning.(tb{i}), '-o', 'Color', s.col.(tb{i}), 'MarkerSize', 3, 'DisplayName', s.lab.(tb{i}));
    end
end
yline(a, 0, ':', 'HandleVisibility', 'off');  legend(a, 'FontSize', 6, 'Location', 'eastoutside');
xlabel(a, 'behaviour percentile');  ylabel(a, 'population mean (z)');
title(a, sprintf('tuning: axon mean per decile of each behaviour (pupil %g s later)', P.pupil_lag_s), 'FontWeight', 'normal', 'FontSize', 7);
a = nexttile(tl);  axis(a, 'off');
cp = C.perroi;  fl = fieldnames(cp);
txt = {sprintf('%d ROIs: %d signal-like, %d noise-like, %d Fc<=0', D.nROI, sum(G.sig), sum(G.noise), sum(G.neuropil))};
for i = 1:numel(fl)
    v = cp.(fl{i});
    txt{end + 1} = sprintf('%s: median r %+.2f, %d/%d p<0.01', s.lab.(fl{i}), median(v.r(sg), 'omitnan'), sum(v.p(sg) < 0.01), numel(sg)); %#ok<AGROW>
end
txt = [txt(1), {'signal-like ROIs:'}, txt(2:end)];
text(a, 0, 1, txt, 'VerticalAlignment', 'top', 'FontSize', 6.5, 'Interpreter', 'none');
%% ROI table as heatmap-like columns
a = nexttile(tl, [1 3]);
cols = intersect({'pad', 'whisk', 'pupil', 'jaw', 'loco', 'lick'}, fieldnames(cp), 'stable');
M = nan(numel(cols), D.nROI);  Pm = M;
for i = 1:numel(cols); M(i, :) = cp.(cols{i}).r(ord);  Pm(i, :) = cp.(cols{i}).p(ord); end
imagesc(a, M);  clim(a, [-0.8 0.8]);  colormap(a, s.div);  cb = colorbar(a);  cb.Label.String = 'r';
hold(a, 'on');  [yy, xx] = find(Pm < 0.01);  plot(a, xx, yy, 'k.', 'MarkerSize', 3);
yticks(a, 1:numel(cols));  yticklabels(a, cellfun(@(c) s.lab.(c), cols, 'UniformOutput', false));
xticks(a, 1:D.nROI);  xticklabels(a, string(ord));  xtickangle(a, 90);  a.XAxis.FontSize = 5;
for i = 1:D.nROI; rectangle(a, 'Position', [i - 0.5, 0.2, 1, 0.3], 'FaceColor', clsc(ord(i), :), 'EdgeColor', 'none', 'Clipping', 'off'); end
title(a, 'every ROI: r with each behaviour at one fixed lag (dot: shift p < 0.01), columns ordered as the matrix, class colour on top', 'FontWeight', 'normal', 'FontSize', 7);
s.save(fh, P, fullfile(P.out_name, D.session), '02b_roi_structure');
end

function img(a, M, xr, yr)
v = M(isfinite(M));  q = prctile(v, [1 99.5]);
imagesc(a, xr, yr, M);  clim(a, q);  colormap(a, gray);  axis(a, 'image');  set(a, 'YDir', 'reverse', 'XTick', [], 'YTick', []);  hold(a, 'on');
end

function outline(a, st, c, lw)
% contour of the footprint (0-based pixel coordinates of suite2p)
y = double(st.ypix(:));  x = double(st.xpix(:));
y0 = min(y) - 1;  x0 = min(x) - 1;
M = zeros(max(y) - y0 + 2, max(x) - x0 + 2);
M(sub2ind(size(M), y - y0 + 1, x - x0 + 1)) = 1;
C = contourc(M, [0.5 0.5]);  i = 1;
while i < size(C, 2)
    n_ = C(2, i);  xx = C(1, i + (1:n_)) + x0 - 1 + 1;  yy = C(2, i + (1:n_)) + y0 - 1 + 1;
    plot(a, xx, yy, 'Color', c, 'LineWidth', lw);
    i = i + n_ + 1;
end
end

function ord = leaf_order(Z, n)
% leaves of a linkage tree from left to right
stack = 2 * n - 1;  ord = zeros(n, 1);  k = 0;
while ~isempty(stack)
    node = stack(end);  stack(end) = [];
    if node <= n
        k = k + 1;  ord(k) = node;
    else
        stack = [stack, Z(node - n, 2), Z(node - n, 1)]; %#ok<AGROW>
    end
end
end

function off = crop_offset(full, crop)
% row / column offset of an exact crop
[Ly, Lx] = size(full);  [h, w] = size(crop);  off = [0 0];  best = inf;
for dy = 0:Ly - h
    for dx = 0:Lx - w
        d = sum(abs(full(dy + 1, dx + (1:w)) - crop(1, :)));
        if d < best; best = d; off = [dy dx]; end
        if best == 0; return; end
    end
end
end
