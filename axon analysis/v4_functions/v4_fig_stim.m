function v4_fig_stim(D, G, P, S, B, tag)
% V4_FIG_STIM  every stimulus type of v4_stim, four pages each:
%   A  continuous example block (stimulus, raw dF/F of every selected ROI, pupil, whisking, ball) + trial averages: ROI x time heatmap,
%      population mean +- SD with single repeats, raw and movement-removed, behaviour at the same onsets
%   B  single trials: trials x time of the population, evoked amplitude per trial, whisking / pad motion / pupil of the same trials, ROI x trial matrix
%   C  amplitude against arousal state, split at the median, per block; ROI summary (amplitude per ROI, ROI x ROI correlation of the trial means)
%   D  per-ROI mean traces with trial reliability (moving bar: one trace per direction, plus the direction tuning map)
%   tag (optional): suffix of the title / file names (e.g. 'hit', 'miss')
if nargin < 6; tag = ''; end
s = v4_style();
keys = fieldnames(S);
sel = G.sel(:).';  nSel = numel(sel);
for ik = 1:numel(keys)
    k = keys{ik};  R = S.(k);
    name = s.stimname(k);  if ~isempty(tag); name = [name ' (' tag ')']; end
    fname = k;  if ~isempty(tag); fname = [k '_' tag]; end
    nTr = R.n;  rel = R.rel;  blks = unique(R.blk, 'stable');
    edges = reshape(find(diff(R.blk) ~= 0) + 0.5, 1, []);
    isbar = strcmp(k, 'bar');
    stat = sprintf('response %g..%g s: %+.3f dF/F, shifted onsets %+.3f, p %.3f', R.resp, R.null.obs, R.null.centre, R.null.p);
    if ~isempty(R.null_mv); stat = sprintf('%s | movement removed %+.3f, p %.3f', stat, R.null_mv.obs, R.null_mv.p); end

    %% ---- A: continuous example + averages
    kb = blks(min(P.show_block, numel(blks)));
    tw = [max(D.tca(1), B.a0(kb) - 1), min(D.tca(end), B.a1(kb) + 1)];
    iw = D.tca >= tw(1) & D.tca <= tw(2);  onk = R.on(R.blk == kb);
    fh = s.fig(['Stimulus: ' name], 24, 32);
    tl = tiledlayout(fh, 23, 4, 'TileSpacing', 'tight', 'Padding', 'compact');
    s.title(tl, {sprintf('%s | %s | %d trials, %d block(s) | %d ROIs', D.short, name, nTr, numel(blks), nSel), stat});
    a = nexttile(tl, 1, [1 4]);  hold(a, 'on');
    if strcmp(k, 'fff')
        Sk = D.S(kb);  [fb, ~] = mk_fff_curve(Sk, Sk.ifi(1), Sk.TimeStimulusFrame(1));
        nfr = round(Sk.stimulus_trial_t / Sk.ifi(1));  fbv = fb(1:nfr + 1);  fbv = fbv(:).';
        for o = onk(:).'; plot(a, o + (0:nfr) * Sk.ifi(1), fbv, 'k'); end
        ylabel(a, 'lum.');
    else
        line(a, [onk(:).'; onk(:).'], repmat([0; 1], 1, numel(onk)), 'Color', 'k');  ylim(a, [0 1]);  yticks(a, []);  ylabel(a, 'onsets');
    end
    xlim(a, tw);  set(a, 'XTick', []);  title(a, sprintf('continuous: block %d', kb), 'FontWeight', 'normal', 'FontSize', 7);
    a = nexttile(tl, 5, [7 4]);  hold(a, 'on');
    X = double(G.dffn(sel, iw));  q = prctile(X, [0.5 99.5], 2);  step = max(0.5, 1.2 * median(q(:, 2) - q(:, 1)));
    for j = 1:nSel; plot(a, D.tca(iw), X(j, :) - median(X(j, :)) + (nSel - j) * step, 'k', 'LineWidth', 0.4); end
    yticks(a, (0:nSel - 1) * step);  yticklabels(a, flip(string(sel)));  a.YAxis.FontSize = 5;  ylabel(a, sprintf('raw dF/F per ROI (spacing %.2g)', step));
    xlim(a, tw);  ylim(a, [-step, nSel * step]);  set(a, 'XTick', []);  xline(a, onk, ':', 'Color', [0.7 0.7 0.7]);
    tc = D.X.tcam(:).';
    beh = {'PupilArea', 'pupil', s.col.pupil; 'WhiskIndex', 'whisking', s.col.whisk};
    for q_ = 1:2
        a = nexttile(tl, 33 + 8 * (q_ - 1), [2 4]);  ic = tc >= tw(1) & tc <= tw(2);
        if numel(tc) > 10; plot(a, tc(ic), D.X.(beh{q_, 1})(ic), 'Color', beh{q_, 3}, 'LineWidth', 0.5); end
        xlim(a, tw);  set(a, 'XTick', []);  ylabel(a, beh{q_, 2});  xline(a, onk, ':', 'Color', [0.7 0.7 0.7]);
    end
    a = nexttile(tl, 49, [2 4]);  hold(a, 'on');
    ig = G.t >= tw(1) & G.t <= tw(2);
    c = s.col.loco;  if ~G.loco_ok; c = [0.7 0.7 0.7]; end
    plot(a, G.t(ig), G.speed(ig), 'Color', c);  xlim(a, tw);  ylabel(a, 'ball mm/s');  xlabel(a, 'session time (s)');  xline(a, onk, ':', 'Color', [0.7 0.7 0.7]);
    if ~any(isfinite(G.speed(ig))); text(a, mean(tw), 0.5, ['no ball readings here (' G.loco_note ')'], 'HorizontalAlignment', 'center', 'FontSize', 6); end
    % trial-averaged heatmap
    Mh = mean(R.A(sel, :, :), 3, 'omitnan');
    a = nexttile(tl, 57, [9 2]);  cm = max(0.05, prctile(abs(Mh(:)), 99));
    s.heat(a, rel, Mh, [-cm cm], s.div, 'ROI', 'trial average, ROI x time', 'dF/F - baseline');
    yticks(a, 1:nSel);  yticklabels(a, string(sel));  a.YAxis.FontSize = 5;  xlabel(a, 's from onset');
    % population mean with repeats
    a = nexttile(tl, 59, [3 2]);  hold(a, 'on');
    plot(a, rel, R.pop, 'Color', [0.85 0.85 0.85], 'LineWidth', 0.3);
    mu = mean(R.pop, 2, 'omitnan');  sd = std(R.pop, 0, 2, 'omitnan');  s.shade(a, rel, mu, sd, s.col.pop, 1.6);
    ptxt = 'population: mean +- SD, grey = single repeats';
    if ~isempty(R.bleb); plot(a, rel, mean(R.bleb, 2, 'omitnan'), ':', 'Color', s.col.bleb, 'LineWidth', 1.6);  ptxt = [ptxt ', dotted = blebs']; end
    xline(a, 0, ':');  yline(a, 0, ':');  xlim(a, R.win);  ylabel(a, 'dF/F');  title(a, ptxt, 'FontWeight', 'normal', 'FontSize', 7);
    a = nexttile(tl, 71, [3 2]);  hold(a, 'on');
    if ~isempty(R.mv)
        h1 = s.sem(a, R.mv.relg, R.mv.raw, s.col.pop);  h2 = s.sem(a, R.mv.relg, R.mv.res, [0.06 0.46 0.43]);
        legend(a, [h1 h2], {'30 s high-passed', 'movement removed'}, 'FontSize', 5, 'Location', 'best');
    else
        s.sem(a, rel, R.pop, s.col.pop);
    end
    mtxt = 'mean +- SEM, dashed = response window';
    if ~isempty(R.bleb)
        s.bleb(a, rel, mean(R.bleb, 2, 'omitnan'), std(R.bleb, 0, 2, 'omitnan') ./ sqrt(max(1, sum(isfinite(R.bleb), 2))));
        mtxt = sprintf('%s | dotted: blebs %+.3f (p %.3f)', mtxt, R.null_bleb.obs, R.null_bleb.p);
    end
    xline(a, 0, ':');  yline(a, 0, ':');  xline(a, R.resp, '--', 'Color', [0.6 0.6 0.6]);  xlim(a, R.win);  ylabel(a, 'dF/F');
    title(a, mtxt, 'FontWeight', 'normal', 'FontSize', 7);
    a = nexttile(tl, 83, [3 2]);  hold(a, 'on');  h = gobjects(0);  leg = {};
    for b = {'whisk', 'pad', 'pupil', 'loco'}
        if isfield(R.beh, b{1}); h(end + 1) = s.sem(a, R.relg, R.beh.(b{1}), s.col.(b{1}), 1); leg{end + 1} = s.lab.(b{1}); end %#ok<AGROW>
    end
    xline(a, 0, ':');  yline(a, 0, ':');  xlim(a, R.win);  xlabel(a, 's from onset');  ylabel(a, 'change (SD)');
    if ~isempty(h); legend(a, h, leg, 'FontSize', 5, 'Location', 'best'); end
    title(a, 'behaviour at the same onsets', 'FontWeight', 'normal', 'FontSize', 7);
    s.save(fh, P, fullfile(P.out_name, D.session), ['07_' fname '_A_average']);

    %% ---- B: single trials
    fh = s.fig(['Single trials: ' name], 26, 17);
    tl = tiledlayout(fh, 2, 5, 'TileSpacing', 'compact', 'Padding', 'compact');
    s.title(tl, {sprintf('%s | %s | every trial in the order shown (white lines = block borders)', D.short, name), stat});
    a = nexttile(tl, 1);  cm = max(0.05, prctile(abs(R.pop(:)), 99));
    s.heat(a, rel, R.pop.', [-cm cm], s.div, 'trial', 'population', 'dF/F');  borders(a, edges);  xlabel(a, 's');
    a = nexttile(tl, 2);  hold(a, 'on');  cols = repmat([0.2 0.2 0.2], nTr, 1);
    dirs = unique(R.dir(isfinite(R.dir)));
    if isbar && ~isempty(dirs); hc = hsv(numel(dirs)) * 0.85; [~, di] = ismember(R.dir, dirs); cols = hc(di, :); end
    scatter(a, R.pop_amp, 1:nTr, 14, cols, 'filled');  set(a, 'YDir', 'reverse');  ylim(a, [0.5 nTr + 0.5]);  xline(a, 0, ':');
    for e = edges; yline(a, e, 'Color', [0.7 0.7 0.7]); end
    xlabel(a, 'evoked dF/F');  title(a, 'amplitude per trial', 'FontWeight', 'normal', 'FontSize', 7);
    bb = {'whisk', 'pad', 'pupil'};
    for q = 1:3
        a = nexttile(tl, 2 + q);
        if isfield(R.beh, bb{q})
            s.heat(a, R.relg, R.beh.(bb{q}).', [-2.5 2.5], s.div, '', [s.lab.(bb{q}) ', same trials'], 'z');  borders(a, edges);  xlabel(a, 's');
        else
            axis(a, 'off');
        end
    end
    a = nexttile(tl, 6, [1 5]);
    v = abs(R.amp(isfinite(R.amp)));
    s.heat(a, 1:nTr, R.amp(sel, :), [-1 1] * max(0.05, prctile(v, 98)), s.div, 'ROI', 'ROI x trial response matrix (response window minus baseline)', 'dF/F');
    yticks(a, 1:nSel);  yticklabels(a, string(sel));  a.YAxis.FontSize = 5;  xlabel(a, 'trial');
    for e = edges; xline(a, e, 'k'); end
    s.save(fh, P, fullfile(P.out_name, D.session), ['07_' fname '_B_trials']);

    %% ---- C: arousal state and ROI summary
    fh = s.fig(['State and ROIs: ' name], 24, 20);
    tl = tiledlayout(fh, 3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    s.title(tl, sprintf('%s | %s | trial amplitude against the arousal state; ROI summary', D.short, name));
    xs = {};  xl = {};
    if isfield(R.pre, 'pupil'); xs{end + 1} = R.pre.pupil; xl{end + 1} = 'pre-stimulus pupil (SD)'; end
    if isfield(R.pre, 'whisk'); xs{end + 1} = R.pre.whisk; xl{end + 1} = 'pre-stimulus whisking (SD)'; end
    if isfield(R.ev, 'whisk');  xs{end + 1} = R.ev.whisk;  xl{end + 1} = 'evoked whisking (SD)'; end
    for q = 1:3
        a = nexttile(tl, q);
        if q > numel(xs); axis(a, 'off'); continue; end
        scatter(a, xs{q}, R.pop_amp, 14, cols, 'filled');  hold(a, 'on');
        m = isfinite(xs{q}) & isfinite(R.pop_amp);
        if sum(m) >= 4
            pf = polyfit(xs{q}(m), R.pop_amp(m), 1);  xx = [min(xs{q}(m)) max(xs{q}(m))];  plot(a, xx, polyval(pf, xx), 'k');
            [rr, pp] = corr(xs{q}(m).', R.pop_amp(m).', 'Type', 'Spearman');
            title(a, sprintf('rho %.2f, p %.3f (n %d)', rr, pp, sum(m)), 'FontWeight', 'normal', 'FontSize', 7);
        end
        xlabel(a, xl{q});  ylabel(a, 'evoked dF/F');
    end
    st = {};  if isfield(R.pre, 'pupil'); st(end + 1, :) = {R.pre.pupil, 'pre-stim pupil', s.col.pupil}; end
    if isfield(R.pre, 'whisk'); st(end + 1, :) = {R.pre.whisk, 'pre-stim whisking', s.col.whisk}; end
    for q = 1:2
        a = nexttile(tl, 3 + q);
        if q > size(st, 1); axis(a, 'off'); continue; end
        hold(a, 'on');  v = st{q, 1};  m = median(v(isfinite(v)));
        s.sem(a, rel, R.pop(:, v <= m), [0.55 0.55 0.55]);  s.sem(a, rel, R.pop(:, v > m), st{q, 3});
        xline(a, 0, ':');  xlim(a, R.win);  xlabel(a, 's');  ylabel(a, 'dF/F');
        title(a, ['split at median ' st{q, 2} ' (grey low)'], 'FontWeight', 'normal', 'FontSize', 7);
    end
    a = nexttile(tl, 6);  hold(a, 'on');  lc = lines(numel(blks));  h = gobjects(numel(blks), 1);
    for q = 1:numel(blks); h(q) = plot(a, rel, mean(R.pop(:, R.blk == blks(q)), 2, 'omitnan'), 'Color', lc(q, :), 'LineWidth', 1.1); end
    xline(a, 0, ':');  xlim(a, R.win);  legend(a, h, compose('block %d', blks(:)), 'FontSize', 5, 'Location', 'best');
    title(a, 'mean per block', 'FontWeight', 'normal', 'FontSize', 7);  xlabel(a, 's');
    a = nexttile(tl, 7, [1 2]);  hold(a, 'on');
    A = R.amp(sel, :);  jit = linspace(-0.12, 0.12, nTr);
    for j = 1:nSel; scatter(a, j + jit, A(j, :), 4, [0.72 0.72 0.72], 'filled'); end
    errorbar(a, 1:nSel, mean(A, 2, 'omitnan'), std(A, 0, 2, 'omitnan') / sqrt(nTr), 'k.', 'MarkerSize', 8, 'CapSize', 2);
    yline(a, 0, ':');  xlim(a, [0.3 nSel + 0.7]);  xticks(a, 1:nSel);  xticklabels(a, string(sel));  xtickangle(a, 90);  a.XAxis.FontSize = 5;
    sig = find(R.rel_p(sel) < 0.01).';
    if ~isempty(sig); plot(a, sig, repmat(max(A(:)) * 1.03, size(sig)), 'k*', 'MarkerSize', 4); end
    ylabel(a, 'evoked dF/F');  title(a, 'every ROI: single trials, mean +- SEM; * reliable across trials (shifted-trial p < 0.01)', 'FontWeight', 'normal', 'FontSize', 7);
    a = nexttile(tl, 9);
    if nSel >= 2
        K = corrcoef(mean(R.A(sel, :, :), 3, 'omitnan').', 'Rows', 'pairwise');
        imagesc(a, K);  axis(a, 'image');  clim(a, [-1 1]);  colormap(a, s.div);  colorbar(a);
        title(a, 'ROI x ROI r of the trial-mean responses', 'FontWeight', 'normal', 'FontSize', 7);
    else
        axis(a, 'off');
    end
    s.save(fh, P, fullfile(P.out_name, D.session), ['07_' fname '_C_state']);

    %% ---- D: per ROI
    if isbar && ~isempty(dirs)
        nc = min(6, ceil(sqrt(1.4 * (nSel + 1))));
    else
        nc = min(6, ceil(sqrt(1.4 * nSel)));
    end
    nr = ceil((nSel + isbar) / nc);
    fh = s.fig(['Per ROI: ' name], 22, min(36, 2 + 3 * nr));
    tl = tiledlayout(fh, nr, nc, 'TileSpacing', 'tight', 'Padding', 'compact');
    if isbar; s.title(tl, sprintf('%s | %s | per ROI, one trace per direction (0.3 s smoothing)', D.short, name));
    else; s.title(tl, sprintf('%s | %s | per ROI: mean +- SD over %d trials, grey = single trials', D.short, name, nTr)); end
    fsr = 1 / median(diff(rel));
    if isbar
        Md = nan(nSel, numel(rel), numel(dirs));
        for d = 1:numel(dirs); Md(:, :, d) = movmean(mean(R.A(sel, :, R.dir == dirs(d)), 3, 'omitnan'), max(1, round(0.3 * fsr)), 2); end
        yl = prctile(Md(:), [1 99]);
    else
        mu = mean(R.A(sel, :, :), 3, 'omitnan');  sd = std(R.A(sel, :, :), 0, 3, 'omitnan');
        yl = [prctile(mu(:) - sd(:), 1), prctile(mu(:) + sd(:), 99)];
    end
    yl = yl + 0.05 * diff(yl) * [-1 1];
    for j = 1:nSel
        a = nexttile(tl);  hold(a, 'on');
        if isbar
            hc = hsv(numel(dirs)) * 0.85;
            for d = 1:numel(dirs); plot(a, rel, Md(j, :, d), 'Color', hc(d, :), 'LineWidth', 0.9); end
        else
            T = reshape(R.A(sel(j), :, :), numel(rel), []);
            plot(a, rel, T, 'Color', [0.88 0.88 0.88], 'LineWidth', 0.3);
            s.shade(a, rel, mean(T, 2, 'omitnan'), std(T, 0, 2, 'omitnan'), s.col.dff, 1);
        end
        xline(a, 0, ':');  xlim(a, R.win);  ylim(a, yl);  a.FontSize = 6;
        title(a, sprintf('ROI %d  r %.2f p %.3f', sel(j), R.rel_r(sel(j)), R.rel_p(sel(j))), 'FontWeight', 'normal', 'FontSize', 6);
    end
    if isbar
        a = nexttile(tl);  hold(a, 'on');  hl = gobjects(numel(dirs), 1);
        for d = 1:numel(dirs); hl(d) = plot(a, nan, nan, 'Color', hc(d, :), 'LineWidth', 1.5); end
        legend(a, hl, compose('%g deg', dirs(:)), 'Location', 'west', 'FontSize', 6);  axis(a, 'off');
    end
    xlabel(tl, 's from onset', 'FontSize', 8);  ylabel(tl, 'dF/F - baseline', 'FontSize', 8);
    s.save(fh, P, fullfile(P.out_name, D.session), ['07_' fname '_D_per_roi']);
    %% bar direction tuning
    if isbar && ~isempty(dirs)
        am = rel >= R.resp(1) & rel <= R.resp(2);  amp = nan(nSel, numel(dirs));
        for d = 1:numel(dirs); amp(:, d) = mean(mean(R.A(sel, am, R.dir == dirs(d)), 2, 'omitnan'), 3, 'omitnan'); end
        fh = s.fig('Moving bar tuning', 10, min(26, 5 + 0.2 * nSel));
        a = axes(fh);  imagesc(a, 1:numel(dirs), 1:nSel, amp);  clim(a, [-1 1] * max(0.05, prctile(abs(amp(:)), 98)));  colormap(a, s.div);
        cb = colorbar(a);  cb.Label.String = sprintf('dF/F, %g-%g s', R.resp);
        xticks(a, 1:numel(dirs));  xticklabels(a, string(dirs));  yticks(a, 1:nSel);  yticklabels(a, string(sel));  a.YAxis.FontSize = 5;
        xlabel(a, 'bar direction (deg, reconstructed)');  ylabel(a, 'ROI');  title(a, sprintf('%s | direction tuning', D.short), 'FontWeight', 'normal');
        s.save(fh, P, fullfile(P.out_name, D.session), '07_bar_E_tuning');
    end
end
end

function borders(a, edges)
for e = edges(:).'; yline(a, e, 'w', 'LineWidth', 1); end
end
