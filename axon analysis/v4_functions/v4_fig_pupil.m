function E = v4_fig_pupil(D, G, P, ev, tr)
% V4_FIG_PUPIL  1 detection trace, 2 spontaneous dilations pooled (every event), 3 the four classes side by side.  E.(class) = v4_events results
s = v4_style();  n = v4_num();
CL = ["spontaneous", "time-locked", "screen luminance", "during stimulation"];
CC = {[0.08 0.50 0.24], [0.84 0.37 0], [0 0.45 0.70], [0.42 0.45 0.50]};
o = struct('win', P.pupil_win, 'base', P.pupil_base, 'resp', P.pupil_resp, 'n_shift', P.pupil_n_shift);
%% 1 detection
t = tr.t - D.tca(1);
fh = s.fig('Pupil dilation detection', 24, 16);
nrow = 4;  edges = linspace(t(1), t(end), nrow + 1);
tl = tiledlayout(fh, nrow + 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
cnt = arrayfun(@(c) sum(ev.cls == c), CL);
s.title(tl, sprintf('%s | %d dilations (rise >= %g %% of max diameter): spontaneous %d, time-locked %d, screen luminance %d, during stimulation %d | filled dot = still', ...
    D.short, height(ev), P.pupil_delta, cnt));
on = D.X.on_t(isfinite(D.X.on_t)) - D.tca(1);
for r = 1:nrow
    a = nexttile(tl, (r - 1) * 3 + 1, [1 3]);  hold(a, 'on');
    m = t >= edges(r) & t <= edges(r + 1);  y = tr.s;  y(~m) = NaN;  y([false; diff(t) > P.pupil_gap_s]) = NaN;
    plot(a, t, y, 'Color', [0.65 0.65 0.65], 'LineWidth', 0.5);
    for e = find(t(ev.i) >= edges(r) & t(ev.i) < edges(r + 1)).'
        c = CC{CL == ev.cls(e)};  rr = ev.i(e):ev.peak(e);
        plot(a, t(rr), tr.s(rr), 'Color', c, 'LineWidth', 1.2);
        fc = 'w';  if ev.still(e) == 1; fc = c; end
        plot(a, t(ev.i(e)), tr.s(ev.i(e)), 'o', 'MarkerSize', 3, 'MarkerEdgeColor', c, 'MarkerFaceColor', fc);
    end
    inr = on(on > edges(r) & on < edges(r + 1));
    if ~isempty(inr); xline(a, inr, ':', 'Color', [0.4 0.4 0.4], 'LineWidth', 0.3); end
    xlim(a, [edges(r) edges(r + 1)]);  ylabel(a, 'diameter (% max)');
end
vals = {ev.pre, ev.rise, ev.dur};  nm = {'diameter at start (% max)', 'rise (% max)', 'duration start to peak (s)'};
for q = 1:3
    a = nexttile(tl, nrow * 3 + q);  hold(a, 'on');
    ed = linspace(min(vals{q}), max(vals{q}) + eps, 30);
    for c = 1:4; histogram(a, vals{q}(ev.cls == CL(c)), ed, 'FaceColor', CC{c}, 'EdgeColor', 'none', 'FaceAlpha', 0.5); end
    xlabel(a, nm{q});  ylabel(a, 'events');
    if q == 3; legend(a, CL, 'FontSize', 6); end
end
s.save(fh, P, fullfile(P.out_name, D.session), '05a_pupil_detection');
%% events of every class
E = struct();  key = ["spontaneous", "locked", "screen", "during"];
for c = 1:4
    m = ev.cls == CL(c);
    E.(char(key(c))) = v4_events(G, P, ev.t(m), o);
    E.(char(key(c))).ev = ev(m, :);
end
%% 2 spontaneous pooled
Es = E.spontaneous;
if Es.n >= 3
    % rows: grouped by block type, then sorted by diameter at start (smallest first)
    [tf, j] = ismember(Es.t, Es.ev.t);  evk = Es.ev(j(tf), :);
    [~, order] = sortrows(table(evk.cond, evk.pre));
    v4_fig_events(D, G, P, Es, 'spontaneous pupil dilations', '05b_pupil_spontaneous', order, struct('values', evk.rise, 'name', 'rise size (% max)'));
    % pupil itself, same rows
    rel = P.pupil_win(1):0.1:P.pupil_win(2);
    V = aligned(tr, evk.t, rel);
    pre = mean(V(:, rel >= -0.5 & rel <= 0), 2, 'omitnan');
    fh = s.fig('Spontaneous dilations: pupil', 18, 9);
    tl = tiledlayout(fh, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    s.title(tl, sprintf('%s | pupil of the same %d spontaneous dilations (rows by block type, then size at start)', D.short, Es.n));
    a = nexttile(tl);  q = [n.pct(V(:), 1), n.pct(V(:), 99)];  s.heat(a, rel, V(order, :), q, parula, 'event', 'diameter', '% max');
    a = nexttile(tl);  dv = V - pre;  lim = max(3, n.pct(abs(dv(:)), 98));  s.heat(a, rel, dv(order, :), [-lim lim], s.div, '', 'change from the size at start', '% max');
    a = nexttile(tl);  s.sem(a, rel, dv.', s.col.pupil);  xline(a, 0, 'k--');  xlabel(a, 's from dilation start');  ylabel(a, 'change (% max)');  title(a, 'mean +- SEM', 'FontWeight', 'normal');
    s.save(fh, P, fullfile(P.out_name, D.session), '05c_pupil_trace');
end
%% 3 four classes side by side
fh = s.fig('Pupil dilations: four classes', 28, 20);
tl = tiledlayout(fh, 4, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
s.title(tl, sprintf('%s | pupil dilations by class (rows sorted by diameter at start, smallest first); axon baseline %g..%g s, response %g..%g s', D.short, P.pupil_base, P.pupil_resp));
rel = P.pupil_win(1):0.1:P.pupil_win(2);
for c = 1:4
    Ec = E.(char(key(c)));
    a = nexttile(tl, c);
    if Ec.n < 3; axis(a, 'off'); title(a, sprintf('%s: %d events', CL(c), Ec.n)); continue; end
    [tf, j] = ismember(Ec.t, Ec.ev.t);  evk = Ec.ev(j(tf), :);  [~, o_] = sort(evk.pre);
    V = aligned(tr, evk.t, rel);  q = [n.pct(V(:), 1), n.pct(V(:), 99)];
    s.heat(a, rel, V(o_, :), q, parula, 'event', sprintf('%s (n %d): pupil', CL(c), Ec.n), '% max');
    a = nexttile(tl, 4 + c);  v = abs(Ec.W(isfinite(Ec.W)));
    s.heat(a, Ec.lags, Ec.W(o_, :), [-1 1] * max(0.1, prctile(v, 98)), s.div, 'event', 'axon, same rows', 'dF/F');
    a = nexttile(tl, 8 + c);  hold(a, 'on');
    fill(a, [Ec.lags, fliplr(Ec.lags)], [Ec.band(2, :), fliplr(Ec.band(1, :))], [0.6 0.6 0.6], 'FaceAlpha', 0.35, 'EdgeColor', 'none');
    s.shade(a, Ec.lags, Ec.mean, Ec.sem, CC{c});  xline(a, 0, 'k--');  yline(a, 0, ':');  xlim(a, P.pupil_win);  ylabel(a, 'axon dF/F');
    title(a, sprintf('response %+.3f, p %.3f', Ec.R, Ec.p), 'FontWeight', 'normal', 'FontSize', 7);
    a = nexttile(tl, 12 + c);  dv = V - mean(V(:, rel >= -0.5 & rel <= 0), 2, 'omitnan');
    s.sem(a, rel, dv.', s.col.pupil);  xline(a, 0, 'k--');  yline(a, 0, ':');  xlim(a, P.pupil_win);  xlabel(a, 's from dilation start');  ylabel(a, 'pupil change (% max)');
end
s.save(fh, P, fullfile(P.out_name, D.session), '05d_pupil_classes');
end

function V = aligned(tr, times, rel)
% smoothed pupil at times + rel (events x lags); NaN where no sample within 0.1 s
fin = isfinite(tr.s);  tf = tr.t(fin);  sf = tr.s(fin);
Q = times(:) + rel(:).';
V = interp1(tf, sf, Q, 'linear', NaN);
j = interp1(tf, tf, Q, 'nearest', 'extrap');
V(abs(Q - j) > 0.1) = NaN;
end
