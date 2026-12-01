function v4_fig_lick(D, G, P, T, L)
% V4_FIG_LICK  the lick / trial classes: every single event as a heatmap, ROI x time average, population mean, behaviour, lick rate, matched difference
s = v4_style();
if isempty(fieldnames(L)); return; end
cls = {'spont', 'grey', 'hit_on', 'hit_lick', 'miss_on'};
nm = {'spontaneous lick (wait)', 'spontaneous lick (grey break)', 'hit: square onset', 'hit: first lick', 'miss: square onset'};
tau = L.(cls{1}).tau;
fh = s.fig('Lick classes', 30, 28);
tl = tiledlayout(fh, 6, 5, 'TileSpacing', 'compact', 'Padding', 'compact');
s.title(tl, sprintf('%s | activity by lick class (30 s high-passed population dF/F, baseline %g..%g s)', D.short, P.lick_base));
for c = 1:5
    S = L.(cls{c});
    a = nexttile(tl, c);
    if S.n < 3; axis(a, 'off'); title(a, sprintf('%s: %d events', nm{c}, S.n), 'FontWeight', 'normal'); continue; end
    v = abs(S.W(isfinite(S.W)));
    s.heat(a, tau, S.W, [-1 1] * max(0.1, prctile(v, 98)), s.div, 'event', sprintf('%s (n %d)', nm{c}, S.n), 'dF/F');
    a = nexttile(tl, 5 + c);
    s.heat(a, tau, S.roi, [], s.div, 'ROI', 'ROI x time, event average', 'dF/F');
    a = nexttile(tl, 10 + c);  hold(a, 'on');
    s.sem(a, tau, S.W.', s.col.pop);
    if ~isempty(S.bleb_W); s.bleb(a, tau, mean(S.bleb_W, 1, 'omitnan'), std(S.bleb_W, 0, 1, 'omitnan') ./ sqrt(max(1, sum(isfinite(S.bleb_W), 1)))); end
    xline(a, 0, 'k--');  yline(a, 0, ':');  ylabel(a, 'dF/F');  xlim(a, [tau(1) tau(end)]);
    rm = tau >= P.lick_resp(1) & tau <= P.lick_resp(2);
    title(a, sprintf('mean +- SEM; %g..%g s: %+.3f', P.lick_resp, mean(mean(S.W(:, rm), 2, 'omitnan'), 'omitnan')), 'FontWeight', 'normal', 'FontSize', 7);
    a = nexttile(tl, 15 + c);  hold(a, 'on');  h = gobjects(0);  lg = {};
    for b = {'pad', 'jaw', 'whisk', 'pupil'}
        if isfield(S.beh, b{1}); h(end + 1) = s.sem(a, tau, S.beh.(b{1}).', s.col.(b{1}), 1); lg{end + 1} = s.lab.(b{1}); end %#ok<AGROW>
    end
    xline(a, 0, 'k--');  yline(a, 0, ':');  ylabel(a, 'behaviour (z)');  xlim(a, [tau(1) tau(end)]);
    if c == 1; legend(a, h, lg, 'FontSize', 5, 'Location', 'northwest'); end
    a = nexttile(tl, 20 + c);  s.sem(a, tau, S.lick_rate.', s.col.lick);  xline(a, 0, 'k--');  ylabel(a, 'licks / s');  xlim(a, [tau(1) tau(end)]);  xlabel(a, 's');
    a = nexttile(tl, 25 + c);  axis(a, 'off');
    t = {'matched (event - controls):'};
    if ~P.run_matched
        t{end + 1} = 'off (run_matched = false)';
    else
        for q = {'matched', sprintf('%g..%g s', P.lick_resp); 'late', sprintf('%g..%g s', P.lick_late)}.'
            m = S.(q{1});
            if isempty(m)
                if strcmp(q{1}, 'matched'); t{end + 1} = 'too few events'; end %#ok<AGROW>
                continue;
            end
            if ~isfinite(m.matched); t{end + 1} = sprintf('%s: too few matched (%d of %d)', q{2}, m.n_matched, m.n_focal); continue; end %#ok<AGROW>
            t(end + 1:end + 4) = {sprintf('%s: %+.3f (naive %+.3f)', q{2}, m.matched, m.naive), sprintf('  chance %+.3f, p %.3f', m.chance, m.p), ...
                sprintf('  regression %+.3f', m.reg), sprintf('  matched %d of %d', m.n_matched, m.n_focal)}; %#ok<AGROW>
        end
    end
    text(a, 0, 1, t, 'VerticalAlignment', 'top', 'FontSize', 6.5);
end
s.save(fh, P, fullfile(P.out_name, D.session), '09_lick_classes');
end
