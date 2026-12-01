function E = v4_fig_pupil(D, G, P, ev, tr)
% V4_FIG_PUPIL  1 detection trace, 2 spontaneous (grey) dilations and, for task recordings, the task-pause dilations (every event), 3 all classes side by
%   side.  E.(class) = v4_events results; classes: spontaneous (grey), pause (task pause), one per stimulus, other
s = v4_style();  n = v4_num();
[CL, key, lab, CC] = classes_();
cnt = arrayfun(@(c) sum(ev.cls == c), CL);
% classes this recording can have
have = cnt > 0 | [tr.min_grey > 0, tr.min_pause > 0, arrayfun(@(k) isfield(tr.chance, char(k)), CL(3:end - 1)), true];
o = struct('win', P.pupil_win, 'base', P.pupil_base, 'resp', P.pupil_resp, 'n_shift', P.pupil_n_shift);
%% 1 detection
t = tr.t - D.tca(1);
fh = s.fig('Pupil dilation detection', 24, 16);
nrow = 4;  edges = linspace(t(1), t(end), nrow + 1);
tl = tiledlayout(fh, nrow + 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
txt = arrayfun(@(i) sprintf('%s %d', lab(i), cnt(i)), find(have), 'UniformOutput', false);
s.title(tl, {sprintf('%s | %d dilations (rise >= %g %% of max diameter) | filled dot = still', D.short, height(ev), P.pupil_delta), strjoin(txt, ', '), ...
    'green background = grey periods counted as spontaneous, olive = task pauses'});
on = D.X.on_t(isfinite(D.X.on_t)) - D.tca(1);
yl = [min(tr.s) max(tr.s)];
for r = 1:nrow
    a = nexttile(tl, (r - 1) * 3 + 1, [1 3]);  hold(a, 'on');
    bg(a, tr.grey - D.tca(1), yl, CC{1});  bg(a, tr.pause - D.tca(1), yl, CC{2});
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
    xlim(a, [edges(r) edges(r + 1)]);  ylim(a, yl);  ylabel(a, 'diameter (% max)');
end
vals = {ev.pre, ev.rise, ev.dur};  nm = {'diameter at start (% max)', 'rise (% max)', 'duration start to peak (s)'};
for q = 1:3
    a = nexttile(tl, nrow * 3 + q);  hold(a, 'on');
    ed = linspace(min(vals{q}), max(vals{q}) + eps, 30);
    h = gobjects(0);  lg = strings(0);
    for c = find(cnt > 0)
        h(end + 1) = histogram(a, vals{q}(ev.cls == CL(c)), ed, 'DisplayStyle', 'stairs', 'EdgeColor', CC{c}, 'LineWidth', 1); %#ok<AGROW>
        lg(end + 1) = lab(c); %#ok<AGROW>
    end
    xlabel(a, nm{q});  ylabel(a, 'events');
    if q == 3 && ~isempty(h); legend(a, h, lg, 'FontSize', 5); end
end
s.save(fh, P, fullfile(P.out_name, D.session), '05a_pupil_detection');
%% events of every class
E = struct();
for c = find(have)
    m = ev.cls == CL(c);
    E.(char(key(c))) = v4_events(G, P, ev.t(m), o);
    E.(char(key(c))).ev = ev(m, :);
end
%% 2 every spontaneous (grey) and every task-pause dilation
rel = P.pupil_win(1):0.1:P.pupil_win(2);
main = {'spontaneous', 'spontaneous pupil dilations (grey periods)', '05b_pupil_spontaneous', '05c_pupil_trace_spontaneous'; ...
        'pause', 'pupil dilations in the task pauses', '05b_pupil_task_pause', '05c_pupil_trace_task_pause'};
for q = 1:2
    if ~isfield(E, main{q, 1}) || E.(main{q, 1}).n < 3
        if have(q); fprintf('%s: fewer than 3, no page\n', main{q, 2}); end
        continue;
    end
    Es = E.(main{q, 1});
    [tf, j] = ismember(Es.t, Es.ev.t);  evk = Es.ev(j(tf), :);
    [~, order] = sortrows(table(evk.cond, evk.pre));          % rows grouped by block type, then diameter at start (smallest first)
    Es.show_z = P.pupil_show_z;
    v4_fig_events(D, G, P, Es, main{q, 2}, main{q, 3}, order, struct('values', evk.rise, 'name', 'rise size (% max)'));
    V = aligned(tr, evk.t, rel);
    pre = mean(V(:, rel >= -0.5 & rel <= 0), 2, 'omitnan');
    fh = s.fig([main{q, 2} ': pupil'], 18, 9);
    tl = tiledlayout(fh, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    s.title(tl, sprintf('%s | pupil of the same %d %s (rows by block type, then size at start)', D.short, Es.n, main{q, 2}));
    a = nexttile(tl);  lim_ = [n.pct(V(:), 1), n.pct(V(:), 99)];  s.heat(a, rel, V(order, :), lim_, parula, 'event', 'diameter', '% max');
    a = nexttile(tl);  dv = V - pre;  lim = max(3, n.pct(abs(dv(:)), 98));  s.heat(a, rel, dv(order, :), [-lim lim], s.div, '', 'change from the size at start', '% max');
    a = nexttile(tl);  s.sem(a, rel, dv.', s.col.pupil);  xline(a, 0, 'k--');  xlabel(a, 's from dilation start');  ylabel(a, 'change (% max)');  title(a, 'mean +- SEM', 'FontWeight', 'normal');
    s.save(fh, P, fullfile(P.out_name, D.session), main{q, 4});
end
%% 3 classes side by side
show = find(have);
show = show(arrayfun(@(c) E.(char(key(c))).n >= 3, show));
if isempty(show); return; end
nc = numel(show);
zr = double(P.pupil_show_z);                                              % extra row: axon z-score without baseline subtraction
fh = s.fig('Pupil dilations: classes side by side', max(18, 5.5 * nc + 2), 20 + 4.5 * zr);
tl = tiledlayout(fh, 4 + zr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
s.title(tl, {sprintf('%s | pupil dilations by class (rows sorted by diameter at start); axon baseline %g..%g s, response %g..%g s; dotted = blebs', D.short, P.pupil_base, P.pupil_resp), ...
    'columns "after ..." also contain the axon response to that stimulus; compare their count with the chance count'});
for j = 1:nc
    c = show(j);  Ec = E.(char(key(c)));
    sub = sprintf('%s: n %d', lab(c), Ec.n);
    if isfield(tr.chance, char(CL(c))); sub = sprintf('%s: n %d (chance %.0f)', lab(c), Ec.n, tr.chance.(char(CL(c))).expected); end
    [tf, i] = ismember(Ec.t, Ec.ev.t);  evk = Ec.ev(i(tf), :);  [~, o_] = sort(evk.pre);
    V = aligned(tr, evk.t, rel);  q = [n.pct(V(:), 1), n.pct(V(:), 99)];
    a = nexttile(tl, j);  s.heat(a, rel, V(o_, :), q, parula, 'event', {sub, 'pupil'}, '% max');
    a = nexttile(tl, nc + j);  v = abs(Ec.W(isfinite(Ec.W)));
    s.heat(a, Ec.lags, Ec.W(o_, :), [-1 1] * max(0.1, prctile(v, 98)), s.div, 'event', 'axon, same rows', 'dF/F');
    a = nexttile(tl, 2 * nc + j);  hold(a, 'on');
    fill(a, [Ec.lags, fliplr(Ec.lags)], [Ec.band(2, :), fliplr(Ec.band(1, :))], [0.6 0.6 0.6], 'FaceAlpha', 0.35, 'EdgeColor', 'none');
    s.shade(a, Ec.lags, Ec.mean, Ec.sem, CC{c});
    ttl = sprintf('response %+.3f, p %.3f', Ec.R, Ec.p);
    if ~isempty(Ec.bleb); s.bleb(a, Ec.lags, Ec.bleb.mean, Ec.bleb.sem);  ttl = {ttl, sprintf('blebs %+.3f, p %.3f', Ec.bleb.R, Ec.bleb.p)}; end
    xline(a, 0, 'k--');  yline(a, 0, ':');  xlim(a, P.pupil_win);  ylabel(a, 'axon dF/F');
    title(a, ttl, 'FontWeight', 'normal', 'FontSize', 7);
    if zr
        a = nexttile(tl, 3 * nc + j);  hold(a, 'on');
        fill(a, [Ec.lags, fliplr(Ec.lags)], [Ec.z.band(2, :), fliplr(Ec.z.band(1, :))], [0.6 0.6 0.6], 'FaceAlpha', 0.35, 'EdgeColor', 'none');
        s.shade(a, Ec.lags, Ec.z.mean, Ec.z.sem, CC{c});
        xline(a, 0, 'k--');  yline(a, 0, ':');  xlim(a, P.pupil_win);  ylabel(a, 'axon (z, 0 = average)');
        title(a, 'z-score, no baseline', 'FontWeight', 'normal', 'FontSize', 7);
    end
    a = nexttile(tl, (3 + zr) * nc + j);  dv = V - mean(V(:, rel >= -0.5 & rel <= 0), 2, 'omitnan');
    s.sem(a, rel, dv.', s.col.pupil);  xline(a, 0, 'k--');  yline(a, 0, ':');  xlim(a, P.pupil_win);  xlabel(a, 's from dilation start');  ylabel(a, 'pupil change (% max)');
end
s.save(fh, P, fullfile(P.out_name, D.session), '05d_pupil_classes');
end

function [CL, key, lab, CC] = classes_()
CL  = ["spontaneous", "task pause", "flash", "fff", "bar", "loom_expand", "loom_recede", "square", "other"];
key = ["spontaneous", "pause", "flash", "fff", "bar", "loom_expand", "loom_recede", "square", "other"];
lab = ["spontaneous (grey)", "task pause", "after flash", "after full-field flash", "after bar", "after expanding loom", "after receding loom", "after square", "other"];
CC  = {[0.08 0.50 0.24], [0.55 0.55 0.10], [0 0.45 0.70], [0.10 0.15 0.55], [0.84 0.37 0], [0.80 0.12 0.12], [0.93 0.50 0.55], [0.49 0.18 0.56], [0.55 0.57 0.60]};
end

function bg(a, iv, yl, c)
for i = 1:size(iv, 1)
    patch(a, iv(i, [1 2 2 1]), yl([1 1 2 2]), c, 'FaceAlpha', 0.10, 'EdgeColor', 'none');
end
end

function V = aligned(tr, times, rel)
% smoothed pupil at times + rel (events x lags); NaN where no sample within 0.1 s
fin = isfinite(tr.s);  tf = tr.t(fin);  sf = tr.s(fin);
Q = times(:) + rel(:).';
V = interp1(tf, sf, Q, 'linear', NaN);
j = interp1(tf, tf, Q, 'nearest', 'extrap');
V(abs(Q - j) > 0.1) = NaN;
end
