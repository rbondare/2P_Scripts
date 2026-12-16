function v4_fig_lick_predict(D, G, P, T, E, L)
% V4_FIG_LICK_PREDICT  how often does a lick bout come with an axon response (v4_lick_predict)?  One column per kind of bout, one question per row, the answer in the title.
%   A  on average   B  single bouts, sorted by their response   C  single axons: share of their bouts with a response   D  what the share would be if every bout had a response
s = v4_style();
if ~L.ok; fprintf('Lick prediction figure skipped: no lick data / regression\n'); return; end
cls = {'all', 'spont', 'hit'};
cls = cls(cellfun(@(c) L.raw.(c).n >= P.lp_min_n && isfinite(L.raw.(c).f_up(1)), cls));
if isempty(cls); fprintf('Lick prediction figure skipped: too few bouts\n'); return; end
nc = numel(cls);  ir = find(L.kind == 1);
cb = [0.05 0.25 0.65];  co = [0.85 0.45 0.05];  cr = [0.85 0.1 0.1];
fh = s.fig('Do licks predict the axon activity', 6 + 8 * nc, 28);
tl = tiledlayout(fh, 5, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
s.title(tl, sprintf('%s | does a lick bout come with an axon response?  response = %g..%g s after the bout starts minus %g..%g s before; "has a response" = above the %g th percentile of %d shifted bout sets', ...
    D.short, P.lick_resp, P.lick_base, P.lp_prct, L.n_shift));
for c = 1:nc
    cn = cls{c};  Lr = L.raw.(cn);  Lb = L.beyond.(cn);
    lbl = L.labels{strcmp(L.classes, cn)};
    times = G.e0 + (Lr.ev_b0 - 0.5) * G.dt;
    o = struct('win', P.lick_win, 'base', P.lick_base, 'resp', P.lick_resp, 'roi', false, 'n_shift', 300);
    o.axon = E.Y(:, 1).';          Er = v4_events(G, P, times, o);
    o.axon = E.res_nolick(:, 1).'; Eb = v4_events(G, P, times, o);
    %% A: average
    a = nexttile(tl, c);  hold(a, 'on');
    hband = fill(a, [Er.lags fliplr(Er.lags)], [Er.band(1, :) fliplr(Er.band(2, :))], [0.6 0.6 0.6], 'FaceAlpha', 0.25, 'EdgeColor', 'none');
    h1 = s.sem_line(a, Er.lags, Er.mean, Er.sem, cb);  h2 = s.sem_line(a, Eb.lags, Eb.mean, Eb.sem, co);
    xline(a, 0, 'k--');  yline(a, 0, ':');  xlim(a, [Er.lags(1) Er.lags(end)]);  ylabel(a, 'dF/F, baseline subtracted');  xlabel(a, 's from the start of the bout');
    if c == 1; legend(a, [hband h1 h2], {'chance (95 % of shifted bouts)', 'population signal', 'beyond movement'}, 'FontSize', 6, 'Location', 'northwest', 'Box', 'off'); end
    title(a, {sprintf('A  %s (n %d)', lbl, Lr.n), sprintf('on average %s: %+.3f dF/F (chance %+.3f, p %.3f)', ternary(Lr.p_mean(1) < 0.05, 'the axon follows', 'no clear change'), Lr.resp_mean(1), Lr.resp_chance(1), Lr.p_mean(1))}, ...
        'FontSize', 7.5, 'FontWeight', 'normal', 'Interpreter', 'none');
    %% B: single bouts
    a = nexttile(tl, nc + c);
    [rs_, o_] = sort(Er.R_events, 'descend');  Ws = Er.W(o_, :);
    s.heat(a, Er.lags, Ws, [-1 1] * max(0.05, prctile(abs(Ws(isfinite(Ws))), 97)), s.div, 'bout (sorted by response)', '', 'dF/F');
    nup = sum(rs_ > Lr.thr_up(1));
    if nup > 0 && nup < numel(rs_); yline(a, nup + 0.5, 'k-', 'LineWidth', 1); end
    xline(a, [P.lick_resp(1) P.lick_resp(2)], ':', 'Color', [0.3 0.3 0.3]);  xlabel(a, 's from the start of the bout');
    title(a, {sprintf('B  %.1f %% of the single bouts have a response (above the line)', 100 * Lr.f_up(1)), sprintf('%.1f %% expected by chance, p %.3f, AUC %.2f', 100 * Lr.f_up_chance(1), Lr.p_up(1), Lr.auc(1))}, ...
        'FontSize', 7.5, 'FontWeight', 'normal');
    %% C: single axons
    a = nexttile(tl, 2 * nc + c);  hold(a, 'on');
    fr = Lr.f_up(ir);  [fs, o2] = sort(fr, 'descend');  fb = Lb.f_up(ir);
    bar(a, 1:numel(fs), 100 * fs, 0.85, 'FaceColor', cb, 'EdgeColor', 'none', 'FaceAlpha', 0.75);
    plot(a, 1:numel(fs), 100 * fb(o2), '-', 'Color', co, 'LineWidth', 1.1);
    yline(a, 100 * (1 - P.lp_prct / 100), '-', 'Color', cr, 'LineWidth', 1);
    plot(a, 0, 100 * Lr.f_up(1), 'k>', 'MarkerFaceColor', 'k', 'MarkerSize', 4);
    xlim(a, [-1 numel(fs) + 1]);  ylabel(a, '% of bouts with a response');  xlabel(a, sprintf('%d axons, sorted (black triangle = population)', numel(fs)));
    pu = Lr.p_up(ir);  pb = Lb.p_up(ir);
    title(a, {sprintf('C  A typical axon: response in %.1f %% of the bouts (chance %.1f %%)', 100 * median(fr, 'omitnan'), 100 * median(Lr.f_up_chance(ir), 'omitnan')), ...
        sprintf('%d of %d axons above chance (p < 0.05); %d beyond movement', sum(pu < 0.05), numel(pu), sum(pb < 0.05))}, 'FontSize', 7.5, 'FontWeight', 'normal');
    %% D: detectability
    a = nexttile(tl, 3 * nc + c);  hold(a, 'on');
    vals = 100 * [Lr.f_up(1), Lb.f_up(1), Lr.f_inj(1, :)];
    cols = [cb; co; repmat([0.6 0.6 0.6], 3, 1)];
    for i = 1:numel(vals); bar(a, i, vals(i), 0.7, 'FaceColor', cols(i, :), 'EdgeColor', 'none'); end
    yline(a, 100 * (1 - P.lp_prct / 100), '-', 'Color', cr, 'LineWidth', 1);
    set(a, 'XTick', 1:numel(vals), 'XTickLabel', [{'observed', 'beyond movement'}, arrayfun(@(x) sprintf('every bout +%g SD', x), Lr.inj_amp, 'UniformOutput', false)], 'XTickLabelRotation', 30);
    ylabel(a, '% of bouts with a response');  xlim(a, [0.3 numel(vals) + 0.7]);
    title(a, {sprintf('D  A response of 1 SD in every bout would show in %.0f %% of the bouts;', 100 * Lr.f_inj(1, 2)), sprintf('observed %.1f %% = %.2f SD in every bout (1 SD = %.2f dF/F)', 100 * Lr.f_up(1), Lr.a_equiv(1), Lr.sd_chance(1))}, 'FontSize', 7.5, 'FontWeight', 'normal');
    %% E: numbers
    a = nexttile(tl, 4 * nc + c);  axis(a, 'off');
    t = {sprintf('%s: %d bouts', lbl, Lr.n), ...
        sprintf('raw: response in %.1f %% (chance %.1f %%, p %.3f), decrease in %.1f %% (chance %.1f %%)', 100 * Lr.f_up(1), 100 * Lr.f_up_chance(1), Lr.p_up(1), 100 * Lr.f_dn(1), 100 * Lr.f_dn_chance(1)), ...
        sprintf('beyond movement: response in %.1f %% (chance %.1f %%, p %.3f), AUC %.2f', 100 * Lb.f_up(1), 100 * Lb.f_up_chance(1), Lb.p_up(1), Lb.auc(1)), ...
        sprintf('"response" = more than %.3f dF/F above the baseline (raw)', Lr.thr_up(1)), ...
        sprintf('control blebs: %s', ternary(any(L.kind == 2), sprintf('%.1f %% (chance %.1f %%, p %.3f)', 100 * Lr.f_up(find(L.kind == 2, 1)), 100 * Lr.f_up_chance(find(L.kind == 2, 1)), Lr.p_up(find(L.kind == 2, 1))), 'none picked'))};
    text(a, 0, 1, t, 'VerticalAlignment', 'top', 'FontSize', 6.5, 'Interpreter', 'none');
end
s.save(fh, P, fullfile(P.out_name, D.session), '15b_lick_predicts_axon');
end

function v = ternary(c, a, b)
if c; v = a; else; v = b; end
end
