function s = v4_style()
% V4_STYLE  colours, labels and small plotting helpers shared by the V4 / task V2 / pooled figures
s.col = struct('dff', [0 0 0], 'pop', [0.05 0.25 0.65], 'pupil', [0.85 0.15 0.15], 'whisk', [0.10 0.55 0.25], 'pad', [0.90 0.55 0.05], ...
    'jaw', [0.49 0.34 0.76], 'eyelid', [0.45 0.45 0.45], 'loco', [0.10 0.35 0.80], 'shift', [0.60 0.40 0.30], 'lick', [0.55 0.35 0.05], ...
    'noise', [0.85 0.60 0.10], 'neuropil', [0.55 0.20 0.65], 'grey', [0.60 0.60 0.60]);
s.lab = struct('pupil', 'pupil', 'whisk', 'whisking', 'pad', 'pad motion', 'jaw', 'jaw', 'eyelid', 'eyelid', 'loco', 'ball speed', 'shift', 'brain shift', 'lick', 'licks', ...
    'PupilArea', 'pupil', 'WhiskIndex', 'whisking', 'FacePadME', 'pad motion', 'JawME', 'jaw', 'EyeLidOpening', 'eyelid', 'LocSpeed', 'ball speed', 'RigidShift', 'brain shift', 'LickRate', 'licks');
s.key = struct('PupilArea', 'pupil', 'WhiskIndex', 'whisk', 'FacePadME', 'pad', 'JawME', 'jaw', 'EyeLidOpening', 'eyelid', 'LocSpeed', 'loco', 'RigidShift', 'shift', 'LickRate', 'lick');
s.stim = struct('flash', 'local / global flashes', 'fff', 'full-field flash', 'bar', 'moving bar', 'loom_expand', 'expanding loom', 'loom_recede', 'receding loom', ...
    'square', 'square', 'spont', 'spontaneous', 'grey', 'grey', 'spontaneous', 'spontaneous', 'other_alleyCL', 'corridor', 'task', 'task');
s.div = [linspace(0.10, 1, 128).' linspace(0.30, 1, 128).' linspace(0.75, 1, 128).'; ones(128, 1) linspace(1, 0.15, 128).' linspace(1, 0.15, 128).'];
s.fig    = @newfig;
s.save   = @savefig_;
s.heat   = @heat;
s.shade  = @shade;
s.sem    = @sem;
s.sem_line = @sem_line;
s.title  = @sgt;
s.stimname = @stimname;
end

function n = stimname(k)
s = struct('flash', 'local / global flashes', 'fff', 'full-field flash', 'bar', 'moving bar', 'loom_expand', 'expanding loom', 'loom_recede', 'receding loom', ...
    'square', 'square', 'spont', 'spontaneous', 'grey', 'grey', 'spontaneous', 'spontaneous', 'other_alleyCL', 'corridor');
k = char(k);
if isfield(s, k); n = s.(k); else; n = strrep(k, '_', ' '); end
end

function fh = newfig(name, w, h)
fh = figure('Name', name, 'Color', 'w', 'Units', 'centimeters', 'Position', [1 1 w h], 'DefaultAxesFontName', 'Arial', 'DefaultAxesFontSize', 8, ...
    'DefaultAxesBox', 'off', 'DefaultAxesTickDir', 'out', 'DefaultAxesLineWidth', 0.75, 'DefaultTextFontName', 'Arial', 'DefaultLegendBox', 'off', ...
    'DefaultLegendAutoUpdate', 'off');                         % reference lines drawn after a legend must not appear in it as data1, data2 ...
end

function savefig_(fh, P, folder, name)
% PNG (200 dpi) into <fig_root>/<folder>/<name>.png when P.save_figs
if ~P.save_figs; return; end
d = fullfile(P.fig_root, folder);
if ~isfolder(d); mkdir(d); end
exportgraphics(fh, fullfile(d, [name '.png']), 'Resolution', 200);
end

function sgt(tl, str)
title(tl, str, 'FontSize', 9, 'FontWeight', 'normal', 'Interpreter', 'none');
end

function heat(ax, x, M, clim_, cmap, ylab, ttl, cblab)
% rows of M against x, first row on top, colour bar to the right
if isempty(M); axis(ax, 'off'); text(ax, 0.5, 0.5, 'no data', 'Units', 'normalized', 'HorizontalAlignment', 'center'); return; end
imagesc(ax, x, 1:size(M, 1), M, 'AlphaData', double(isfinite(M)));
if isempty(clim_)
    v = abs(M(isfinite(M)));
    if isempty(v); clim_ = [-1 1]; else; clim_ = [-1 1] * max(eps, prctile(v, 98)); end
end
clim(ax, clim_);  colormap(ax, cmap);
half = 0;  if numel(x) > 1; half = (x(end) - x(1)) / (numel(x) - 1) / 2; end          % full first and last column
set(ax, 'YDir', 'reverse', 'TickDir', 'out');  ylim(ax, [0.5, size(M, 1) + 0.5]);  xlim(ax, [x(1) - half, x(end) + half]);
hold(ax, 'on');
if x(1) < 0 && x(end) > 0; xline(ax, 0, 'k--'); end
if nargin > 5 && ~isempty(ylab); ylabel(ax, ylab); end
if nargin > 6 && ~isempty(ttl); title(ax, ttl, 'FontWeight', 'normal', 'FontSize', 7, 'Interpreter', 'none'); end
cb = colorbar(ax);  cb.FontSize = 6;
if nargin > 7 && ~isempty(cblab); cb.Label.String = cblab; cb.Label.FontSize = 6; end
end

function shade(ax, t, m, e, c, lw)
% line m with a band of +- e
if nargin < 6; lw = 1.3; end
t = t(:);  m = m(:);  e = e(:);  ok = isfinite(m) & isfinite(e);
hold(ax, 'on');
if any(ok); fill(ax, [t(ok); flipud(t(ok))], [m(ok) + e(ok); flipud(m(ok) - e(ok))], c, 'FaceAlpha', 0.25, 'EdgeColor', 'none', 'HandleVisibility', 'off'); end
plot(ax, t, m, 'Color', c, 'LineWidth', lw);
end

function h = sem_line(ax, t, m, e, c)
% like shade, but returns the line handle (for legends)
shade(ax, t, m, e, c, 1.4);
h = findobj(ax, 'Type', 'line');  h = h(1);
end

function h = sem(ax, t, M, c, lw)
% mean +- SEM of the columns of M [time x repeats]
if nargin < 5; lw = 1.3; end
t = t(:);  mu = mean(M, 2, 'omitnan');  se = std(M, 0, 2, 'omitnan') ./ sqrt(max(1, sum(isfinite(M), 2)));
ok = isfinite(mu) & isfinite(se);
hold(ax, 'on');
if any(ok); fill(ax, [t(ok); flipud(t(ok))], [mu(ok) + se(ok); flipud(mu(ok) - se(ok))], c, 'FaceAlpha', 0.25, 'EdgeColor', 'none', 'HandleVisibility', 'off'); end
h = plot(ax, t, mu, 'Color', c, 'LineWidth', lw);
end
