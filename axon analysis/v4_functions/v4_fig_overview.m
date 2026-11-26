function v4_fig_overview(D, G, P, B)
% V4_FIG_OVERVIEW  whole recording: all ROIs (signal-like on top), population mean, whisking, jaw, pad motion, pupil, ball, licks, stimulus blocks and onsets
s = v4_style();  t = G.t - D.tca(1);  dur = t(end);
rows = {'stim', 0.5; 'raster', 4.5; 'pop', 1.2; 'whisk', 0.8; 'jaw', 0.8; 'pad', 0.8; 'pupil', 0.8; 'speed', 0.8};
if isfield(G.beh, 'lick'); rows(end + 1, :) = {'lick', 0.8}; end
fh = s.fig('Session overview', 24, 18);
tl = tiledlayout(fh, round(10 * sum(cell2mat(rows(:, 2)))), 1, 'TileSpacing', 'none', 'Padding', 'compact');
s.title(tl, sprintf('%s | %d ROIs (%d signal-like) | %s dF/F', D.short, D.nROI, sum(G.sig), P.dff_source));
ax = gobjects(size(rows, 1), 1);
for i = 1:size(rows, 1)
    ax(i) = nexttile(tl, [round(10 * rows{i, 2}) 1]);  a = ax(i);  hold(a, 'on');
    switch rows{i, 1}
        case 'stim'
            for k = 1:height(B.blk)
                x0 = B.blk.t0(k) - D.tca(1);  x1 = B.blk.t1(k) - D.tca(1);
                patch(a, [x0 x1 x1 x0], [0 0 1 1], [0.85 0.85 0.9], 'EdgeColor', 'w');
                if x1 - x0 > 0.04 * dur; text(a, (x0 + x1) / 2, 0.55, s.stimname(B.blk.key(k)), 'HorizontalAlignment', 'center', 'FontSize', 6); end
            end
            on = D.X.on_t(isfinite(D.X.on_t)) - D.tca(1);
            if ~isempty(on); line(a, [on(:).'; on(:).'], repmat([0; 0.25], 1, numel(on)), 'Color', 'k', 'LineWidth', 0.3); end
            ylim(a, [0 1]);  axis(a, 'off');
        case 'raster'
            ord = [find(G.sig); find(G.noise); find(G.neuropil)];
            M = G.dff(ord, :);  v = M(isfinite(M));
            imagesc(a, t, 1:numel(ord), M);  clim(a, [0 prctile(v, 99.5)]);  colormap(a, flipud(gray));  set(a, 'YDir', 'reverse');  ylim(a, [0.5 numel(ord) + 0.5]);
            yline(a, sum(G.sig) + 0.5, 'Color', s.col.noise);
            ylabel(a, sprintf('ROI (%d signal-like on top)', sum(G.sig)));
            cb = colorbar(a);  cb.Label.String = 'dF/F';  cb.FontSize = 6;
        case 'pop'
            plot(a, t, G.pop, 'Color', s.col.pop, 'LineWidth', 0.6);  ylabel(a, 'mean dF/F');
            if ~isempty(G.noisepop); plot(a, t, G.noisepop, 'Color', s.col.noise, 'LineWidth', 0.4); end
        case 'speed'
            if any(isfinite(G.speed))
                c = s.col.loco;  if ~G.loco_ok; c = [0.75 0.75 0.75]; end
                plot(a, t, G.speed, 'Color', c, 'LineWidth', 0.4);
            end
            if G.loco_ok; ylabel(a, 'ball mm/s'); else; ylabel(a, 'ball (not used)'); end
        otherwise
            nm = rows{i, 1};
            if isfield(G.beh, nm)
                y = G.beh.(nm);
                if strcmp(nm, 'lick'); y = movmean(y, round(5 / G.dt)); end            % licks / s over 5 s
                plot(a, t, y, 'Color', s.col.(nm), 'LineWidth', 0.4);
                v = y(isfinite(y));  q = prctile(v, [0.5 99.5]);  if diff(q) > 0; ylim(a, q + [-0.05 0.05] * diff(q)); end
            end
            lb = s.lab.(nm);  if any(strcmp(nm, {'whisk', 'jaw', 'pad'})); lb = [lb ' (log)']; end
            if strcmp(nm, 'lick'); lb = 'licks / s (5 s)'; end
            ylabel(a, lb);
    end
    xlim(a, [0 dur]);
    if i < size(rows, 1) && ~strcmp(rows{i, 1}, 'stim'); set(a, 'XTickLabel', []); end
    set(a, 'FontSize', 7);
end
xlabel(ax(end), 'time in recording (s)');
linkaxes(ax, 'x');
s.save(fh, P, fullfile(P.out_name, D.session), '01_overview');
end
