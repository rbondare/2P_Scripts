function v4_fig_spont(D, G, P, Q, win)
% V4_FIG_SPONT  spontaneous block or grey windows: raw traces with behaviour, and the correlations with the shuffled control (V3 figures 04b, 04c)
s = v4_style();
if ~Q.ok; fprintf('No spontaneous epoch long enough: spontaneous figures skipped\n'); return; end
tca = D.tca;  sel = G.sel(:).';
win = sortrows(win);  nSg = size(win, 1);                    % windows in session order
%% raw traces
dur = diff(win, 1, 2);
fh = s.fig('Spontaneous activity: raw traces', 24, min(26, 8 + 0.22 * numel(sel)));
tl = tiledlayout(fh, 8, round(sum(dur) / min(dur) * 4), 'TileSpacing', 'tight', 'Padding', 'compact');
s.title(tl, sprintf('%s | %s, %d window(s), %.0f s', D.short, s.stimname(Q.epoch), nSg, sum(dur)));
cols = round(dur / min(dur) * 4);
inall = false(size(tca));  for k = 1:nSg; inall = inall | (tca >= win(k, 1) & tca <= win(k, 2)); end
q = prctile(double(G.dffn(sel, inall)), [0.5 99.5], 2);  step = max(0.5, 1.2 * median(q(:, 2) - q(:, 1)));
med = median(double(G.dffn(sel, inall)), 2);
tc = D.X.tcam(:).';
beh = {'WhiskIndex', 'FacePadME', 'PupilArea'};  lab = {'whisking', 'pad motion', 'pupil'};  c = {s.col.whisk, s.col.pad, s.col.pupil};
c0 = 0;
for k = 1:nSg
    iw = tca >= win(k, 1) & tca <= win(k, 2);  tr = tca(iw) - win(k, 1);
    a = nexttile(tl, c0 + 1, [4 cols(k)]);  hold(a, 'on');
    for j = 1:numel(sel); plot(a, tr, G.dffn(sel(j), iw) - med(j) + (numel(sel) - j) * step, 'k', 'LineWidth', 0.4); end
    xlim(a, [0 dur(k)]);  ylim(a, [-step, numel(sel) * step]);  set(a, 'XTick', []);
    title(a, sprintf('from %.0f s', win(k, 1) - tca(1)), 'FontWeight', 'normal', 'FontSize', 7);
    if k == 1; yticks(a, (0:numel(sel) - 1) * step);  yticklabels(a, flip(string(sel)));  a.YAxis.FontSize = 5;  ylabel(a, sprintf('ROI dF/F (spacing %.2g)', step)); else; yticks(a, []); end
    a = nexttile(tl, 4 * tl.GridSize(2) + c0 + 1, [1 cols(k)]);
    plot(a, tr, mean(G.dffn(sel, iw), 1), 'Color', s.col.pop);  xlim(a, [0 dur(k)]);  set(a, 'XTick', []);
    if k == 1; ylabel(a, 'mean'); end
    for b = 1:3
        a = nexttile(tl, (4 + b) * tl.GridSize(2) + c0 + 1, [1 cols(k)]);
        if numel(tc) > 10
            ic = tc >= win(k, 1) & tc <= win(k, 2);
            plot(a, tc(ic) - win(k, 1), D.X.(beh{b})(ic), 'Color', c{b}, 'LineWidth', 0.5);
        end
        xlim(a, [0 dur(k)]);  if b < 3; set(a, 'XTick', []); else; xlabel(a, 's'); end
        if k == 1; ylabel(a, lab{b}); end
    end
    c0 = c0 + cols(k);
end
s.save(fh, P, fullfile(P.out_name, D.session), '04a_spontaneous_traces');
%% correlations
okb = Q.okb;  if isempty(okb); return; end
bl = cellfun(@(b) s.lab.(b), Q.beh(okb), 'UniformOutput', false);
fh = s.fig('Spontaneous activity: correlations', 24, 22);
tl = tiledlayout(fh, 3, 6, 'TileSpacing', 'compact', 'Padding', 'compact');
s.title(tl, sprintf('%s | %s (%.0f s): dF/F vs behaviour, p from %d shifts (smallest %.0f s)', D.short, s.stimname(Q.epoch), Q.len, P.n_shift, Q.smin_s));
a = nexttile(tl, 1, [1 6]);  hold(a, 'on');  h = gobjects(0);  leg = {};
for b = okb
    col = s.col.(s.key.(Q.beh{b}));  band = Q.curve{b};
    fill(a, [Q.lags_s, fliplr(Q.lags_s)], [band(2, :), fliplr(band(1, :))], col, 'FaceAlpha', 0.10, 'EdgeColor', 'none');
    h(end + 1) = plot(a, Q.lags_s, Q.obs{b}(1, :), 'Color', col, 'LineWidth', 1.3); %#ok<AGROW>
    leg{end + 1} = sprintf('%s: %+.2f at %+.1f s (p %.3f)', s.lab.(Q.beh{b}), Q.r_best(1, b), Q.lag(1, b), Q.p(1, b)); %#ok<AGROW>
end
xline(a, 0, ':');  yline(a, 0, ':');  xlabel(a, 'lag (s), + = dF/F follows');  ylabel(a, 'r');
legend(a, h, leg, 'FontSize', 6, 'Location', 'eastoutside');
title(a, 'mean of the selected ROIs (cloud = 95 % of the shifted behaviour)', 'FontWeight', 'normal', 'FontSize', 7);
a = nexttile(tl, 7, [1 3]);
bar(a, [Q.r0(1, okb).', Q.r_partial(1, okb).'; nan(1, 2)]);
hold(a, 'on');  for j = 1:numel(okb); if Q.p_partial(1, okb(j)) < 0.05; text(a, j + 0.15, Q.r_partial(1, okb(j)), '*', 'FontSize', 10); end; end
xlim(a, [0.4, numel(okb) + 0.6]);  xticks(a, 1:numel(okb));  xticklabels(a, bl);  xtickangle(a, 45);  ylabel(a, 'r at lag 0');
legend(a, {'raw', 'partial (others regressed out)'}, 'FontSize', 6, 'Location', 'best');
title(a, 'mean of the selected ROIs (* partial shift p < 0.05)', 'FontWeight', 'normal', 'FontSize', 7);
a = nexttile(tl, 13, [1 3]);
R = D_roi(Q);
imagesc(a, Q.r_best(2:end, okb));  clim(a, [-0.8 0.8]);  colormap(a, s.div);  hold(a, 'on');
[yy, xx] = find(Q.p(2:end, okb) < 0.05);  plot(a, xx, yy, 'k*', 'MarkerSize', 4);
xticks(a, 1:numel(okb));  xticklabels(a, bl);  xtickangle(a, 45);  yticks(a, 1:numel(Q.grp_lab));  yticklabels(a, Q.grp_lab);  a.YAxis.FontSize = 5;
cb = colorbar(a);  cb.Label.String = 'r';
title(a, sprintf('ROI groups (r > %.2g): best-lag r, * p < 0.05', P.grp_r_thr), 'FontWeight', 'normal', 'FontSize', 7);
a = nexttile(tl, 10, [1 3]);
K = Q.beh_cc(okb, okb);  imagesc(a, K);  clim(a, [-1 1]);  colormap(a, s.div);  axis(a, 'image');
for u = 1:numel(okb); for v = 1:numel(okb); if isfinite(K(u, v)); text(a, v, u, sprintf('%.2f', K(u, v)), 'HorizontalAlignment', 'center', 'FontSize', 6); end; end; end
xticks(a, 1:numel(okb));  xticklabels(a, bl);  xtickangle(a, 45);  yticks(a, 1:numel(okb));  yticklabels(a, bl);
title(a, 'behaviour vs behaviour', 'FontWeight', 'normal', 'FontSize', 7);
a = nexttile(tl, 16, [1 3]);  axis(a, 'off');
text(a, 0, 1, R, 'VerticalAlignment', 'top', 'FontSize', 7, 'Interpreter', 'none');
s.save(fh, P, fullfile(P.out_name, D.session), '04b_spontaneous_correlation');
end

function t = D_roi(Q)
t = {'ROI groups in this panel:'};
for i = 1:min(numel(Q.groups), 14); t{end + 1} = sprintf('g%d: %d ROI(s)', i, numel(Q.groups{i})); end %#ok<AGROW>
if numel(Q.groups) > 14; t{end + 1} = sprintf('... %d more groups', numel(Q.groups) - 14); end
end
