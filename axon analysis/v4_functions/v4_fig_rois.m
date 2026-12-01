function v4_fig_rois(D, G, P, C)
% V4_FIG_ROIS  figure 1: field of view with every suite2p ROI outline, max projection with the accepted ROIs numbered, ROIs coloured by their coupling
%   with pad motion.  Figure 2, one question per panel: A does every ROI follow the others, B what the odd ones look like (with the bleb mean), C is the
%   similarity local, D what each ROI follows (blebs and chance level beside them), E how activity changes with each behaviour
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
    if isfield(G, 'bleb') && ~isempty(G.bleb)
        plot(a, G.bleb.col, G.bleb.row, 'o', 'Color', s.col.bleb, 'MarkerSize', 8, 'LineWidth', 1);
        title(a, sprintf('mean image, every suite2p ROI outline; magenta circles = %d control blebs', G.bleb.n), 'FontWeight', 'normal');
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
%% figure 2: do the axons share one signal?  one question per panel, the answer in its title
Xf = C.Xf;  K = corrcoef(Xf.', 'Rows', 'pairwise');
sel = G.sel(:);  ag = C.agree;  nROI = D.nROI;
odd = ag.odd(:).';
popname = 'signal-like';  if ~isequal(sel, find(G.sig)); popname = 'population'; end
cls = {G.sig(:), G.noise(:), G.neuropil(:)};  ccol = {s.col.pop, s.col.noise, s.col.neuropil};
cnm = {'signal-like', 'noise-like', 'Fc <= 0 (background)'};
flt_txt = sprintf('traces band-passed %g-%g s', P.xc_filter);  if isempty(P.xc_filter); flt_txt = sprintf('%g s moving mean', P.corr_smooth_s); end
rs = RandStream('mt19937ar', 'Seed', 3);                 % dot jitter only
fh = s.fig('ROI correlations', 23, 31);
tl = tiledlayout(fh, 24, 10, 'TileSpacing', 'compact', 'Padding', 'compact');
s.title(tl, sprintf('%s | do the axons share one signal, and what does it follow?  (%s; p from circular shifts)', D.short, flt_txt));

%% A  every ROI against the mean of the others
a = nexttile(tl, 1, [6 10]);  hold(a, 'on');
[~, ord] = sort(ag.r, 'descend', 'MissingPlacement', 'last');  ord = ord(:).';
v = ag.r(ord).';  x = 1:nROI;  sg_ = (ag.p(ord) < 0.01).';
nbl = numel(ag.bleb_r);  gap = max(1.5, 0.03 * nROI);  wb = max(2.5, 0.07 * nROI);
xend = nROI + 0.6 + (nbl > 0) * (gap + wb);
chance = median(ag.crit(sel), 'omitnan');
patch(a, [0.4 xend xend 0.4], [-1 -1 1 1] * chance, s.band, 'EdgeColor', 'none');
yline(a, 0, '-', 'Color', s.dot);
line(a, [x; x], [zeros(1, nROI); v], 'Color', [0.78 0.78 0.76], 'LineWidth', 0.75);
msz = max(10, min(34, 1300 / nROI));
for k = 1:3
    m = cls{k}(ord).' & isfinite(v);
    dots(a, x(m & sg_), v(m & sg_), msz, ccol{k}, true);
    dots(a, x(m & ~sg_), v(m & ~sg_), msz, ccol{k}, false);
end
if nbl > 0
    bx = nROI + gap + wb * rand(rs, nbl, 1);
    scatter(a, bx, ag.bleb_r, 12, s.col.bleb, 'filled', 'MarkerFaceAlpha', 0.65);
    plot(a, nROI + gap + [0 wb], median(ag.bleb_r, 'omitnan') * [1 1], 'Color', s.col.bleb * 0.7, 'LineWidth', 2);
end
xlim(a, [0.4 xend]);  ylim(a, [min([-0.2; v(:) - 0.08; ag.bleb_r(:) - 0.08]), 1.05]);
if nROI <= 45
    tk = x;  tkl = cellstr(string(ord));
    xlabel(a, 'ROI number (sorted by r)');
else
    tk = [];  tkl = {};
    xlabel(a, sprintf('%d ROIs, sorted by r (numbers: the odd ones)', nROI));
    for q = odd; i = find(ord == q); text(a, i, ag.r(q) - 0.06, sprintf('%d', q), 'FontSize', 7, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top'); end
end
if nbl > 0; tk(end + 1) = nROI + gap + wb / 2;  tkl{end + 1} = 'blebs'; end
xticks(a, tk);  xticklabels(a, tkl);  xtickangle(a, 0);  if nROI > 30; xtickangle(a, 90); end
ylabel(a, 'r with the others');
h = gobjects(0);  lg = {};
for k = 1:3
    if any(cls{k}); h(end + 1) = scatter(a, nan, nan, 22, ccol{k}, 'filled');  lg{end + 1} = cnm{k}; end %#ok<AGROW>
end
if nbl > 0; h(end + 1) = scatter(a, nan, nan, 22, s.col.bleb, 'filled');  lg{end + 1} = 'control blebs'; end
h(end + 1) = scatter(a, nan, nan, 22, s.ink2, 'LineWidth', 1);  lg{end + 1} = 'open: p >= 0.01';
h(end + 1) = patch(a, nan, nan, s.band, 'EdgeColor', 'none');  lg{end + 1} = 'chance (shifts)';
legend(a, h, lg, 'Location', 'southoutside', 'Orientation', 'horizontal', 'FontSize', 7);
pc1 = NaN;
if numel(sel) >= 3
    Zs = Xf(sel, all(isfinite(Xf(sel, :)), 1));
    e = sort(real(eig(corrcoef(Zs.'))), 'descend');  pc1 = 100 * e(1) / sum(e);
end
panel_head(a, s, sprintf('A   Do the axons share one signal?   %d of %d %s ROIs follow the others (p < 0.01), median r = %.2f', ...
    sum(ag.p(sel) < 0.01 & ag.r(sel) > 0), numel(sel), popname, median(ag.r(sel), 'omitnan')), ...
    sprintf('r of each ROI with the mean of the other %s ROIs (its own trace left out).  One shared component holds %.0f %% of their variance.', popname, pc1));

%% B  what the odd ones look like
a = nexttile(tl, 61, [7 6]);  hold(a, 'on');
W = v4_trace_window(D, G, P);  tg = G.t - D.tca(1);  m = tg >= W(1) & tg <= W(2);
zz = @(y) (y(m) - mean(y(m), 'omitnan')) / std(y(m), 'omitnan');
others = @(q) mean(Xf(sel(sel ~= q), :), 1, 'omitnan');
[~, i] = sort(ag.r(sel));  typical = sel(i(max(1, round(0.5 * sum(isfinite(ag.r(sel)))))));
if ismember(typical, odd); typical = []; end
rows = {};                                              % trace, reference, colour, label
for q = [typical, odd]
    nm = sprintf('ROI %d (%+.2f)', q, ag.r(q));
    if isequal(q, typical); nm = sprintf('ROI %d, typical (%+.2f)', q, ag.r(q)); end
    rows(end + 1, :) = {Xf(q, :), others(q), s.col.pop, nm}; %#ok<AGROW>
end
mpop = mean(Xf(sel, :), 1, 'omitnan');
if isfield(C, 'Xbf')
    xb = mean(C.Xbf, 1);  ok = isfinite(xb) & isfinite(mpop);  cc = corrcoef(xb(ok), mpop(ok));
    rows(end + 1, :) = {xb, mpop, s.col.bleb, sprintf('bleb mean (%+.2f)', cc(1, 2))};
end
if isfield(G.beh, 'pad'); rows(end + 1, :) = {movmean(G.beh.pad, round(1 / G.dt), 'omitnan'), [], s.col.pad, 'pad motion'}; end
step = 5.5;  nr = size(rows, 1);  pos = step * (nr - 1:-1:0);
for q = 1:nr
    if ~isempty(rows{q, 2}); plot(a, tg(m), zz(rows{q, 2}) + pos(q), 'Color', [0.72 0.72 0.70], 'LineWidth', 2.2); end
    plot(a, tg(m), zz(rows{q, 1}) + pos(q), 'Color', rows{q, 3}, 'LineWidth', 0.8);
end
yticks(a, fliplr(pos));  yticklabels(a, flipud(rows(:, 4)));  a.YAxis.FontSize = 7;  a.YAxis.TickLength = [0 0];
xlim(a, W);  ylim(a, [-0.7 * step, pos(1) + 0.9 * step]);  xlabel(a, 'time in recording (s)');
if ag.clear
    t_ = sprintf('B   Which differ?  ROI %s', strjoin(string(odd), ', '));
else
    t_ = 'B   Which differ?  none clearly (lowest shown)';
end
panel_head(a, s, t_, '(r with the others)   grey: mean of the other ROIs; z-scored; window of figure 2');

%% C  similarity against distance
a = nexttile(tl, 67, [7 4]);  hold(a, 'on');
if numel(sel) >= 6 && isfinite(D.um_per_px)
    xy = D.cent(sel, 1:2) * D.um_per_px;  dd = squareform(pdist(xy));  Ks = K(sel, sel);  iu = triu(true(numel(sel)), 1);
    d = dd(iu);  k = Ks(iu);  [I, J] = find(iu);
    isodd = ismember(sel, odd) & ag.clear;  po = isodd(I) | isodd(J);
    nbin = min(5, max(3, floor(numel(d) / 15)));
    ed = unique(prctile(d, linspace(0, 100, nbin + 1)));  ed(1) = -inf;  ed(end) = inf;  nbin = numel(ed) - 1;
    binmed = @(dist, val) arrayfun(@(j) median(val(dist >= ed(j) & dist < ed(j + 1)), 'omitnan'), 1:nbin);
    bx = binmed(d, d);  by = binmed(d, k);
    q25 = arrayfun(@(j) prctile(k(d >= ed(j) & d < ed(j + 1)), 25), 1:nbin);
    q75 = arrayfun(@(j) prctile(k(d >= ed(j) & d < ed(j + 1)), 75), 1:nbin);
    rho = corr(d, k, 'Type', 'Spearman', 'Rows', 'complete');
    rsd = RandStream('mt19937ar', 'Seed', 1);  nul = zeros(500, 1);  nulb = zeros(500, nbin);
    for q = 1:500
        p_ = randperm(rsd, numel(sel));  d2 = dd(p_, p_);  d2 = d2(iu);
        nul(q) = corr(d2, k, 'Type', 'Spearman', 'Rows', 'complete');
        nulb(q, :) = binmed(d2, k);
    end
    pp = (1 + sum(abs(nul) >= abs(rho))) / 501;
    band = prctile(nulb, [2.5 97.5], 1);
    fill(a, [bx, fliplr(bx)], [band(1, :), fliplr(band(2, :))], s.band, 'EdgeColor', 'none');
    scatter(a, d(~po), k(~po), 7, s.col.pop, 'filled', 'MarkerFaceAlpha', 0.25);
    scatter(a, d(po), k(po), 9, s.ink2, 'LineWidth', 0.5);
    errorbar(a, bx, by, by - q25, q75 - by, '-o', 'Color', s.ink, 'MarkerFaceColor', s.ink, 'MarkerSize', 4, 'LineWidth', 1.2, 'CapSize', 3);
    yline(a, 0, '-', 'Color', s.dot);
    xlim(a, [0, 1.04 * max(d)]);  ylim(a, [min(-0.1, min(k) - 0.08), 1.05]);
    if pp >= 0.05; ans_ = 'no clear trend'; elseif rho < 0; ans_ = 'closer = more alike'; else; ans_ = 'farther = more alike'; end
    note = 'grey: positions shuffled';  if any(po); note = [note '; open: with an odd ROI']; end
    panel_head(a, s, ['C   Local?  ' ans_], {sprintf('rho %+.2f, p %.3f; black: median (quartiles)', rho, pp), note});
else
    panel_head(a, s, 'C   Local?', 'not enough ROIs or no pixel size');
end
xlabel(a, 'distance between ROIs (um)');  ylabel(a, 'r of the pair');

%% D  what every ROI follows
a = nexttile(tl, 131, [6 10]);  hold(a, 'on');
beh = {'pad', 'whisk', 'pupil', 'jaw', 'loco', 'lick'};  beh = beh(isfield(C.perroi, beh));
if isempty(beh)                                          % no camera, ball or lick signal: nothing for D and E
    axis(a, 'off');  panel_head(a, s, 'D   What does each axon follow?', 'no behaviour signal in this recording');
    s.save(fh, P, fullfile(P.out_name, D.session), '02b_roi_structure');
    return;
end
tkl = cell(1, numel(beh));  med_txt = strings(1, numel(beh));  allv = [];  bmed = nan(1, numel(beh));
yline(a, 0, '-', 'Color', s.dot);
for g = 1:numel(beh)
    q = C.perroi.(beh{g});
    c_ = median(q.crit(sel), 'omitnan');
    patch(a, g + [-0.4 0.44 0.44 -0.4], [-1 -1 1 1] * c_, s.band, 'EdgeColor', 'none');
    jx = g - 0.32 + 0.38 * rand(rs, nROI, 1);
    for kk = 1:3
        mm = cls{kk} & isfinite(q.r);
        dots(a, jx(mm & q.p < 0.01), q.r(mm & q.p < 0.01), 16, ccol{kk}, true);
        dots(a, jx(mm & q.p >= 0.01), q.r(mm & q.p >= 0.01), 16, ccol{kk}, false);
    end
    plot(a, g + [-0.36 0.1], median(q.r(sel), 'omitnan') * [1 1], 'Color', s.ink, 'LineWidth', 2);
    if ag.clear                                          % ring and number on the odd ROIs; numbers pushed apart when they would overlap
        scatter(a, jx(odd), q.r(odd), 44, s.ink, 'LineWidth', 0.8);
        [yo, k] = sort(q.r(odd));  on_ = odd(k);
        for i = 2:numel(yo); yo(i) = max(yo(i), yo(i - 1) + 0.085); end
        for i = 1:numel(yo); text(a, jx(on_(i)) - 0.025, yo(i), sprintf('%d ', on_(i)), 'FontSize', 7, 'HorizontalAlignment', 'right'); end
    end
    allv = [allv; q.r(:)]; %#ok<AGROW>
    if isfield(C.bleb_perroi, beh{g})
        bq = C.bleb_perroi.(beh{g});
        scatter(a, g + 0.2 + 0.2 * rand(rs, numel(bq.r), 1), bq.r, 10, s.col.bleb, 'filled', 'MarkerFaceAlpha', 0.6);
        bmed(g) = median(bq.r, 'omitnan');
        plot(a, g + [0.18 0.42], bmed(g) * [1 1], 'Color', s.col.bleb * 0.7, 'LineWidth', 2);
        allv = [allv; bq.r(:)]; %#ok<AGROW>
    end
    nm = s.lab.(beh{g});  if q.lag ~= 0; nm = sprintf('%s (%g s later)', nm, q.lag); end
    tkl{g} = sprintf('%s\\newline%d of %d p<0.01', nm, sum(q.p(sel) < 0.01), numel(sel));
    med_txt(g) = sprintf('%s %+.2f', s.lab.(beh{g}), median(q.r(sel), 'omitnan'));
end
xlim(a, [0.5, numel(beh) + 0.5]);  ylim(a, [min(-0.2, min(allv) - 0.08), max(0.4, max(allv) + 0.1)]);
a.TickLabelInterpreter = 'tex';  xticks(a, 1:numel(beh));  xticklabels(a, tkl);  xtickangle(a, 0);  a.XAxis.TickLength = [0 0];
ylabel(a, 'r with the behaviour');
if any(isfinite(bmed)); bt = sprintf('blebs (magenta, right of each group): median %+.2f to %+.2f', min(bmed), max(bmed)); else; bt = 'no control blebs picked'; end
panel_head(a, s, 'D   What does each axon follow?', {sprintf('median r of the %s ROIs: %s', popname, strjoin(med_txt, ', ')), ...
    sprintf('one dot per ROI; grey: chance (99 %% of shifts); %s', bt)});

%% E  tuning, one panel per behaviour
tb = {'pupil', 'pad', 'whisk', 'jaw', 'loco'};  tb = tb(isfield(C.tuning_dff, tb));
if ~isempty(tb)
    t2 = tiledlayout(tl, 1, numel(tb), 'TileSpacing', 'compact', 'Padding', 'tight');
    t2.Layout.Tile = 191;  t2.Layout.TileSpan = [5 10];
    ax = gobjects(1, numel(tb));  yv = [];  has_bleb = false;
    for i = 1:numel(tb)
        q = C.tuning_dff.(tb{i});  nb_ = numel(q.pop);  px = ((1:nb_) - 0.5) / nb_ * 100;
        ax(i) = nexttile(t2);  a = ax(i);  hold(a, 'on');
        plot(a, px, q.roi(sel, :).', 'Color', [0.74 0.81 0.93], 'LineWidth', 0.5);
        yline(a, 0, '-', 'Color', s.dot);
        plot(a, px, q.pop, '-o', 'Color', s.col.(tb{i}), 'LineWidth', 2, 'MarkerSize', 3.5, 'MarkerFaceColor', s.col.(tb{i}));
        if ~isempty(q.bleb); plot(a, px, q.bleb, ':', 'Color', s.col.bleb, 'LineWidth', 1.8);  yv = [yv, q.bleb];  has_bleb = true; end %#ok<AGROW>
        yv = [yv, prctile(reshape(q.roi(sel, :), 1, []), [0.3 99.7]), q.pop]; %#ok<AGROW>
        xlim(a, [0 100]);  xticks(a, [0 50 100]);
        f = q.pop(isfinite(q.pop));                       % deciles with identical values (a still ball) are merged: first and last that exist
        title(a, sprintf('%s: %+.2f', s.lab.(tb{i}), f(end) - f(1)), 'FontWeight', 'normal', 'FontSize', 8);
        if i == 1; ylabel(a, 'dF/F, change from mean'); else; yticklabels(a, []); end
    end
    yl = [min(yv), max(yv)];  yl = yl + [-0.06 0.06] * diff(yl);
    set(ax, 'YLim', yl);
    title(t2, 'E   How does activity change with the behaviour?  (number: highest minus lowest tenth, dF/F)', 'FontSize', 9, 'FontWeight', 'bold');
    xl_ = 'behaviour, from its lowest to its highest tenth (percentile).  Bold: population; thin: single ROIs';
    if has_bleb; xl_ = [xl_ '; dotted: bleb mean']; end
    xlabel(t2, xl_, 'FontSize', 7.5);
end
s.save(fh, P, fullfile(P.out_name, D.session), '02b_roi_structure');
end

function dots(a, x, y, sz, col, filled)
if isempty(x); return; end
if filled; scatter(a, x, y, sz, col, 'filled', 'MarkerFaceAlpha', 0.85); else; scatter(a, x, y, sz, col, 'LineWidth', 0.9); end
end

function panel_head(a, s, ttl, sub)
% panel heading, left aligned: the question and its answer, then how to read the panel
a.TitleHorizontalAlignment = 'left';
title(a, ttl, 'FontSize', 9, 'FontWeight', 'bold', 'Interpreter', 'none');
subtitle(a, sub, 'FontSize', 7.5, 'Color', s.ink2, 'Interpreter', 'none');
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
