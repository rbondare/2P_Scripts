function v4_fig_traces(D, G, P, B)
% V4_FIG_TRACES  example traces in the style of Collins et al. 2023, Fig. 1D-G.
%   top      one window of the recording: pupil, whisking, ball, mean axon dF/F, single ROIs, mean and single control blebs (same dF/F scale as the ROIs)
%   bottom   two stretches of it enlarged, with whisking (row 1) and pupil (row 2) laid over the axon dF/F
%   Window: P.trace_win ([t0 t1] s from the start of the recording), or picked automatically (variable axon trace with both quiet and moving time).  It is
%   an example, chosen for being informative: no statistics are read from it.
%   B (optional): v4_blocks result, to shade the stimulus blocks and mark the onsets
if nargin < 4; B = []; end
s = v4_style();  n = v4_num();
t0 = D.tca(1);  t = D.tca - t0;  tg = G.t - t0;
fsm = max(1, round(0.2 * D.fs));
sm = @(x) movmean(x, fsm, 2, 'omitnan');
pop = sm(G.popn);
%% behaviour on the camera clock
tc = double(D.X.tcam(:)).' - t0;
d = 2 * sqrt(double(D.X.PupilArea(:)).' / pi);  d(double(D.X.PupilBad(:)).' > 0 | d <= 0) = NaN;
pup = 100 * d / n.pct(d, 99.5);
wh = double(D.X.WhiskIndex(:)).';
moving = G.whisk_on;
%% window
auto = isempty(P.trace_win);
W = v4_trace_window(D, G, P);
in = @(x, w) x >= w(1) & x <= w(2);
%% movement starts (whisking switches on after 1 s off), and two stretches to enlarge
on_i = find(diff([0, moving > 0.5]) == 1);
q = round(1 / G.dt);
on_i = on_i(arrayfun(@(i) i > q && ~any(moving(i - q:i - 1) > 0.5), on_i));
starts = tg(on_i);  starts = starts(in(starts, W));
L = min(P.trace_zoom_s, diff(W) / 2);
cand = W(1):1:W(2) - L;
nst = arrayfun(@(a) sum(starts >= a + 1 & starts <= a + L - 3), cand);
rng_ = arrayfun(@(a) rng_of(pop(in(t, [a a + L]))), cand);
[~, i1] = max(min(nst, 4) + rng_ / max(rng_));
z1 = cand(i1);
free = abs(cand - z1) >= L;
other = arrayfun(@(a) rng_of(pup(in(tc, [a a + L]))) / 100, cand) + 0.5 * rng_ / max(rng_);
what = 'largest pupil change';
if G.loco_ok
    run_ = arrayfun(@(a) mean(G.speed(in(tg, [a a + L])) > P.ball_hi), cand);
    if max(run_(free)) > 0.2; other = run_;  what = 'running'; end
end
other(~free) = -inf;
[~, i2] = max(other);
Z = [z1, z1 + L; cand(i2), cand(i2) + L];
znm = {'movement starts', what};  zc = {[0.25 0.65 0.35], [0.45 0.35 0.75]};
%% ROIs and blebs shown
sel = G.sel(:).';
[~, o] = sort(G.slow_ratio(sel), 'descend');
roi = sel(o(1:min(P.trace_n_roi, numel(sel))));
hasb = isfield(G, 'bleb') && ~isempty(G.bleb);
traces = {pop};  names = {sprintf('mean of %d ROIs', numel(sel))};  cols = {[0 0 0]};
for r = roi; traces{end + 1} = sm(G.dffn(r, :)); names{end + 1} = sprintf('ROI %d', r); cols{end + 1} = s.col.pop; end %#ok<AGROW>
if hasb
    traces{end + 1} = sm(G.bleb.popn);  names{end + 1} = sprintf('mean of %d blebs', G.bleb.n);  cols{end + 1} = s.col.bleb;
    for j = 1:min(2, G.bleb.n); traces{end + 1} = sm(G.bleb.dffn(j, :)); names{end + 1} = sprintf('bleb %d', j); cols{end + 1} = [0.90 0.55 0.75]; end %#ok<AGROW>
end
%% ---- figure
fh = s.fig('Example traces', 24, 32);  set(fh, 'Renderer', 'painters');      % the default renderer cuts off parts of the yyaxis panels on export
tl = tiledlayout(fh, 32, 2, 'TileSpacing', 'tight', 'Padding', 'compact');
ttl = sprintf('%s | example traces, %.0f-%.0f s of the recording (%s) | dF/F with 0.2 s smoothing', D.short, W, ternary(auto, 'window picked automatically', 'P.trace_win'));
if ~hasb; ttl = {ttl, 'no control blebs picked for this recording'}; end
s.title(tl, ttl);
% behaviour rows
rows = {tc, pup, [0.35 0.35 0.35], 'pupil (% max)'; tc, wh, s.col.whisk, 'whisking'; tg, G.speed, s.col.loco, 'ball mm/s'};
if ~G.loco_ok; rows = rows(1:2, :); end
nb = size(rows, 1);  ax = gobjects(nb + 1, 1);
hb = 3;  hs = 21 - hb * nb;                       % tile rows of one behaviour trace and of the dF/F stack
for i = 1:nb
    ax(i) = nexttile(tl, 2 * hb * (i - 1) + 1, [hb 2]);  a = ax(i);  hold(a, 'on');
    x = rows{i, 1};  y = rows{i, 2};  y([false, diff(x) > 0.5]) = NaN;  m = in(x, W);      % no line across camera gaps
    plot(a, x(m), y(m), 'Color', rows{i, 3}, 'LineWidth', 0.7);
    v = y(m);  v = v(isfinite(v));  if numel(v) > 2 && max(v) > min(v); ylim(a, [min(v), n.pct(v, 99.8)]); end
    ylabel(a, rows{i, 4}, 'FontSize', 7);  set(a, 'XTick', []);  a.XAxis.Visible = 'off';
end
% dF/F stack: every trace on the same scale
ax(nb + 1) = nexttile(tl, 2 * hb * nb + 1, [hs 2]);  a = ax(nb + 1);  hold(a, 'on');
m = in(t, W);
% one scale for every trace; the room each trace gets is its own range, so that they do not cross
lo = cellfun(@(y) n.pct(y(m), 0.5), traces);  hi = cellfun(@(y) n.pct(y(m), 99.5), traces);
gap = 0.08 * median(hi - lo);
off = zeros(1, numel(traces));                  % position of the zero of every trace, last trace at the bottom
base = 0;
for i = numel(traces):-1:1
    off(i) = base - lo(i);  base = off(i) + hi(i) + gap;
end
for i = 1:numel(traces)
    plot(a, t(m), traces{i}(m) + off(i), 'Color', cols{i}, 'LineWidth', 0.5 + 0.5 * (i == 1));
end
mid = off + cellfun(@(y) median(y(m), 'omitnan'), traces);
[mid, k] = sort(mid);  yticks(a, mid);  yticklabels(a, names(k));  a.YAxis.FontSize = 6;
bar_ = max(0.1, round(median(hi - lo) / 2, 1));
ylim(a, [-gap, base + gap]);
plot(a, W(2) + 0.006 * diff(W) * [1 1], base - bar_ + [0 bar_], 'k', 'LineWidth', 2, 'Clipping', 'off');
text(a, W(2) + 0.012 * diff(W), base - bar_ / 2, sprintf('%.1f\ndF/F', bar_), 'FontSize', 7);
xlabel(a, 'time in recording (s)');
for i = 1:numel(ax)
    a = ax(i);  xlim(a, W);  yl = ylim(a);
    for z = 1:2; patch(a, Z(z, [1 2 2 1]), yl([1 1 2 2]), zc{z}, 'FaceAlpha', 0.10, 'EdgeColor', 'none', 'HandleVisibility', 'off'); end
    if ~isempty(starts); line(a, [starts; starts], repmat(yl(:), 1, numel(starts)), 'Color', [0.6 0.6 0.6], 'LineWidth', 0.3); end
    ylim(a, yl);  a.Children = flipud_patches(a.Children);
end
if ~isempty(B)
    on = D.X.on_t(isfinite(D.X.on_t)) - t0;  on = on(in(on, W));
    if ~isempty(on); yl = ylim(ax(1)); plot(ax(1), on, repmat(yl(2), size(on)), 'kv', 'MarkerSize', 3, 'MarkerFaceColor', 'k'); end
end
linkaxes(ax, 'x');
%% enlarged stretches: behaviour over dF/F
beh = {tc, wh, s.col.whisk, 'whisking'; tc, pup, s.col.pupil, 'pupil (% max)'};
for row = 1:2
    for z = 1:2
        a = nexttile(tl, 2 * 22 + (row - 1) * 10 + z, [5 1]);  w = Z(z, :);
        yyaxis(a, 'left');  hold(a, 'on');
        m = in(t, w);
        h1 = plot(a, t(m), pop(m), 'k-', 'LineWidth', 1.1);
        h = h1;  lg = {'mean axon dF/F'};
        if hasb
            y = sm(G.bleb.popn);  h(end + 1) = plot(a, t(m), y(m), ':', 'Color', s.col.bleb, 'LineWidth', 1.2); lg{end + 1} = 'blebs'; %#ok<AGROW>
        end
        a.YColor = 'k';  ylabel(a, 'dF/F');
        yyaxis(a, 'right');  hold(a, 'on');
        x = beh{row, 1};  y = beh{row, 2};  y([false, diff(x) > 0.5]) = NaN;  mm = in(x, w);
        h(end + 1) = plot(a, x(mm), y(mm), '-', 'Color', beh{row, 3}, 'LineWidth', 0.9); %#ok<AGROW>
        lg{end + 1} = beh{row, 4}; %#ok<AGROW>
        a.YColor = beh{row, 3};  ylabel(a, beh{row, 4});
        xlim(a, w);  xlabel(a, 's');
        title(a, sprintf('%s laid over axon dF/F: %s', strtok(beh{row, 4}), znm{z}), 'FontWeight', 'normal', 'FontSize', 7, 'Color', zc{z} * 0.7);
        if z == 1; legend(a, h, lg, 'FontSize', 5, 'Location', 'northwest'); end
    end
end
s.save(fh, P, fullfile(P.out_name, D.session), '01b_example_traces');
end

function r = rng_of(x)
x = x(isfinite(x));
if numel(x) < 2; r = 0; else; r = max(x) - min(x); end
end

function c = flipud_patches(c)
% shading behind the traces
isp = arrayfun(@(h) isa(h, 'matlab.graphics.primitive.Patch'), c);
c = [c(~isp); c(isp)];
end

function v = ternary(c, a, b)
if c; v = a; else; v = b; end
end
