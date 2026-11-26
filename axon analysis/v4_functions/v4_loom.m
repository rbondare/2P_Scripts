function T = v4_loom(D, G, P, B, R, grp, grp_lab)
% V4_LOOM  looming blocks with a recorded grey screen before and after (bracketed design), port of axon_analysis_V3 sections 9b and 9c.
%   9b  spontaneous activity in the last P.grey_win_s before the first disc against the first P.grey_win_s after the last frame, per block, in chunks:
%       event rate, SD, time above 3 SD, raw F change, behaviour; delta with bootstrap CI and label-exchange p; ref = same delta inside the pre window
%   9c  expanding against receding disc: evoked amplitude per class, chance from pseudo-trials in the grey windows, class difference (also adjusted for
%       evoked whisking)
%   grp / grp_lab: ROI groups (v4_spont) used as units
T = struct('loom_tbl', table(), 'cmp_tbl', table());
s = v4_style();  fs = D.fs;  tca = D.tca;  sel = G.sel(:).';
dffn = double(G.dffn);
units = grp;  lab = grp_lab;
if numel(units) > 4; units = units(1:4); lab = lab(1:4); end
if numel(units) ~= 1 || numel(units{1}) ~= numel(sel); units{end + 1} = sel; lab{end + 1} = 'all selected'; end
nU = numel(units);
U = cell2mat(cellfun(@(r) mean(dffn(r, :), 1), units(:), 'UniformOutput', false));
dirb = strings(height(B.blk), 1);  dirb(B.blk.key == "loom_expand") = "expand";  dirb(B.blk.key == "loom_recede") = "recede";
ccol = struct('expand', [0.85 0.45 0.05], 'recede', [0.10 0.40 0.80]);
%% 9b
lk = B.lk;
if isempty(lk)
    fprintf('9b: no looming block with a recorded grey screen before and after, skipped\n');
else
    nL = numel(lk);  nch = floor(P.grey_win_s / P.grey_chunk_s);
    w_sm = max(1, round(P.sig_smooth_s * fs));
    sm = movmean(U, w_sm, 2);  dev = sm - median(sm, 2);
    sig = sqrt(sum(dev .^ 2 .* (dev < 0), 2) ./ max(sum(dev < 0, 2), 1));
    up = dev > 3 * sig;  ev = [false(nU, 1), diff(up, 1, 2) == 1];
    Fc = D.F - P.neuropil_factor * D.Fneu;
    Ufc = cell2mat(cellfun(@(r) mean(Fc(r, :), 1), units(:), 'UniformOutput', false));
    bh_sig = {};  bh_lab = {};  bh_cam = false(1, 0);  tcam = D.X.tcam(:).';
    if isfield(D.Behav, 'WhiskAmp'); bh_sig{end + 1} = double(D.Behav.WhiskAmp(:)).'; bh_lab{end + 1} = 'whisking amplitude'; bh_cam(end + 1) = true; end
    if isfield(D.Behav, 'WhiskOn'); bh_sig{end + 1} = double(D.Behav.WhiskOn(:)).'; bh_lab{end + 1} = 'time whisking (fraction)'; bh_cam(end + 1) = true; end
    for b = {'PupilArea', 'pupil'; 'FacePadME', 'pad motion'; 'LocSpeed', 'ball (mm/s)'}.'
        if isfield(G.bn, b{1}); bh_sig{end + 1} = G.bn.(b{1}); bh_lab{end + 1} = b{2}; bh_cam(end + 1) = false; end %#ok<AGROW>
    end
    nBh = numel(bh_sig);
    ev_c = nan(nU, nL, 2, nch);  sd_c = ev_c;  act_c = ev_c;  fc_c = ev_c;  bh_c = nan(max(nBh, 1), nL, 2, nch);
    for i = 1:nL
        ref = mean(Ufc(:, tca >= B.pre_w(i, 1) & tca < B.pre_w(i, 2)), 2);
        for w = 1:2
            if w == 1; t0 = B.pre_w(i, 1); else; t0 = B.post_w(i, 1); end
            for c = 1:nch
                ta = t0 + (c - 1) * P.grey_chunk_s;  tb = t0 + c * P.grey_chunk_s;  ic = tca >= ta & tca < tb;
                if nnz(ic) < 0.5 * P.grey_chunk_s * fs; continue; end
                ev_c(:, i, w, c) = sum(ev(:, ic), 2) * 60 / P.grey_chunk_s;
                sd_c(:, i, w, c) = std(sm(:, ic), 0, 2);
                act_c(:, i, w, c) = mean(up(:, ic), 2);
                fc_c(:, i, w, c) = 100 * (mean(Ufc(:, ic), 2) ./ ref - 1);
                icm = tcam >= ta & tcam < tb;
                for q = 1:nBh
                    if bh_cam(q); bh_c(q, i, w, c) = mean(bh_sig{q}(icm), 'omitnan'); else; bh_c(q, i, w, c) = mean(bh_sig{q}(ic), 'omitnan'); end
                end
            end
        end
    end
    mt = {'event rate (/min)', 'SD of dF/F', 'time above 3 SD', 'raw F change (%)'};  md = {ev_c, sd_c, act_c, fc_c};
    cls = {'expand', dirb(lk) == "expand"; 'recede', dirb(lk) == "recede"; 'all', true(nL, 1)};
    wi = find(strcmp(bh_lab, 'whisking amplitude'), 1);
    W = [];  if ~isempty(wi); W = reshape(bh_c(wi, :, :, :), nL, 2, nch); end
    rows = cell(0, 13);
    rs = RandStream('mt19937ar', 'Seed', 3);
    for ci = 1:3
        bm = cls{ci, 2};  if ~any(bm); continue; end
        nbk = nnz(bm);
        for mi = 1:4 + nBh
            if mi <= 4; ul = 1:nU; else; ul = 1; end
            for u = ul
                if mi <= 4; Dm = reshape(md{mi}(u, :, :, :), nL, 2, nch); nm = mt{mi}; un = lab{u};
                else; Dm = reshape(bh_c(mi - 4, :, :, :), nL, 2, nch); nm = bh_lab{mi - 4}; un = 'behaviour'; end
                st = prepost(reshape(Dm(bm, 1, :), nbk, nch), reshape(Dm(bm, 2, :), nbk, nch), P.n_boot, rs);
                sa = struct('delta', NaN, 'p', NaN);
                if ~isempty(W) && mi <= 4
                    Dr = resid(Dm, W);  sa = prepost(reshape(Dr(bm, 1, :), nbk, nch), reshape(Dr(bm, 2, :), nbk, nch), P.n_boot, rs);
                end
                rows(end + 1, :) = {cls{ci, 1}, un, nm, st.pre, st.post, st.delta, st.ci(1), st.ci(2), st.p, st.ref, sa.delta, sa.p, nbk}; %#ok<AGROW>
            end
        end
    end
    T.loom_tbl = cell2table(rows, 'VariableNames', {'disc', 'unit', 'metric', 'pre', 'post', 'delta', 'ci_lo', 'ci_hi', 'p', 'ref_pre_halves', 'delta_whisk_adj', 'p_whisk_adj', 'n_blocks'});
    fprintf('\n9b spontaneous activity %g s before the first disc vs %g s after the last frame:\n', P.grey_win_s, P.grey_win_s);
    disp(T.loom_tbl(strcmp(T.loom_tbl.unit, lab{end}) | strcmp(T.loom_tbl.unit, 'behaviour'), :));
    %% figure 9b
    fh = s.fig('Looming: spontaneous activity before vs after', 22, 5.5 * nL + 8);
    tl = tiledlayout(fh, 3 * nL + 4, 4, 'TileSpacing', 'tight', 'Padding', 'compact');
    s.title(tl, sprintf('%s | spontaneous activity around the looming blocks (orange expanding, blue receding disc; grey = windows compared)', D.short));
    s1 = movmean(U, max(1, round(fs)), 2);  show = 1:min(nU, 4);
    for i = 1:nL
        k = lk(i);  tr = [B.a0(k) B.a1(k)] - B.blk.t0(k);  ia = tca >= B.a0(k) & tca <= B.a1(k);
        a = nexttile(tl, (i - 1) * 12 + 1, [2 4]);  hold(a, 'on');
        stp = 1.1 * max(range(s1(show, ia), 2));  top = numel(show) * stp;
        for wv = {B.pre_w(i, :), B.post_w(i, :)}; patch(a, [wv{1} fliplr(wv{1})] - B.blk.t0(k), [0 0 top top], [0.5 0.5 0.5], 'FaceAlpha', 0.18, 'EdgeColor', 'none'); end
        patch(a, [B.blk.t0(k) B.blk.t1(k) B.blk.t1(k) B.blk.t0(k)] - B.blk.t0(k), [0 0 top top], ccol.(char(dirb(k))), 'FaceAlpha', 0.25, 'EdgeColor', 'none');
        for q = 1:numel(show)
            plot(a, tca(ia) - B.blk.t0(k), s1(show(q), ia) - median(s1(show(q), ia)) + (numel(show) - q + 0.5) * stp, 'k', 'LineWidth', 0.5);
            text(a, tr(1), (numel(show) - q + 0.92) * stp, lab{show(q)}, 'FontSize', 6, 'Interpreter', 'none');
        end
        xlim(a, tr);  ylim(a, [0 top]);  yticks(a, []);  set(a, 'XTickLabel', []);
        title(a, sprintf('block %d, %s disc', k, dirb(k)), 'FontWeight', 'normal', 'FontSize', 7);
        a = nexttile(tl, (i - 1) * 12 + 9, [1 4]);
        if ~isempty(wi)
            ic = tcam >= B.a0(k) & tcam <= B.a1(k);  vw = bh_sig{wi}(ic);
            plot(a, tcam(ic) - B.blk.t0(k), vw, 'Color', s.col.whisk);
            if any(isfinite(vw)); ylim(a, [0, max(0.5, 1.2 * prctile(vw(isfinite(vw)), 99.5))]); end     % a few extreme frames must not flatten the rest
        end
        xlim(a, tr);  ylabel(a, 'whisking');  a.FontSize = 6;
        if i == nL; xlabel(a, 's from the first disc'); else; set(a, 'XTickLabel', []); end
    end
    pp = {mt{1}, md{1}; mt{2}, md{2}; mt{4}, md{4}};
    for q = 1:4
        a = nexttile(tl, 12 * nL + q, [4 1]);  hold(a, 'on');
        if q <= 3; Dm = reshape(pp{q, 2}(nU, :, :, :), nL, 2, nch); nm = pp{q, 1}; un = lab{end};
        elseif ~isempty(W); Dm = W; nm = 'whisking amplitude'; un = 'behaviour';
        else; axis(a, 'off'); continue; end
        prem = mean(Dm(:, 1, :), 3, 'omitnan');  postm = mean(Dm(:, 2, :), 3, 'omitnan');
        for i = 1:nL
            c = ccol.(char(dirb(lk(i))));  plot(a, [1 2], [prem(i) postm(i)], '-o', 'Color', c, 'MarkerFaceColor', c, 'MarkerSize', 4);
        end
        xlim(a, [0.6 2.4]);  xticks(a, [1 2]);  xticklabels(a, {'pre', 'post'});  title(a, nm, 'FontWeight', 'normal', 'FontSize', 7);
        txt = '';
        for ci = 1:2
            r = T.loom_tbl(strcmp(T.loom_tbl.disc, cls{ci, 1}) & strcmp(T.loom_tbl.unit, un) & strcmp(T.loom_tbl.metric, nm), :);
            if ~isempty(r); txt = [txt, sprintf('%s %+.2g, p %.3f (ref %+.2g)\n', cls{ci, 1}(1:3), r.delta, r.p, r.ref_pre_halves)]; end %#ok<AGROW>
        end
        text(a, 0.02, 0.98, txt, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 5.5);
    end
    s.save(fh, P, fullfile(P.out_name, D.session), '08_loom_spontaneous');
end

%% 9c
has = [isfield(R, 'loom_expand'), isfield(R, 'loom_recede')];
if isempty(B.grey_seg) || ~any(has)
    fprintf('9c: needs grey windows (chance level) and loom trials, skipped\n');
    return;
end
nm = {'loom_expand', 'loom_recede'};
Rk = R.(nm{find(has, 1)});  rel = Rk.rel;
lw = [P.loom_win_s; P.loom_win_s(1, 1), P.loom_win_s(end, 2)];
lwl = arrayfun(@(i) sprintf('%g-%g s', lw(i, 1), lw(i, 2)), 1:size(lw, 1), 'UniformOutput', false);
UT = cell(1, 2);  WV = cell(1, 2);
for c = find(has)
    A = R.(nm{c}).A;
    UT{c} = cell2mat(cellfun(@(r) mean(A(r, :, :), 1, 'omitnan'), units(:), 'UniformOutput', false));
    WV{c} = nan(1, R.(nm{c}).n);  if isfield(R.(nm{c}).ev, 'whisk'); WV{c} = R.(nm{c}).ev.whisk; end
end
% chance: pseudo-trials in the grey windows, aligned and baseline-subtracted like the real trials
cand = zeros(1, 0);
for q = 1:size(B.grey_seg, 1); cand = [cand, B.grey_seg(q, 1) + 2:0.5:B.grey_seg(q, 2) - lw(end, 2)]; end %#ok<AGROW>
Xs = v4_stim_traces(D, G, P);
Um = cell2mat(cellfun(@(r) mean(Xs(r, :), 1), units(:), 'UniformOutput', false));
if strcmp(P.stim_dt, 'native'); tb = tca; else; tb = G.t; end
Cn = align_trials_to_onsets(cand, Um, tb, -rel(1), rel(end), numel(rel));
bm = rel >= P.stim_base.loom_expand(1) & rel < P.stim_base.loom_expand(2);
Cn = Cn - mean(Cn(:, bm, :), 2, 'omitnan');
nC = size(Cn, 3);
ampf = @(X, w) reshape(mean(X(:, rel >= w(1) & rel < w(2), :), 2, 'omitnan'), size(X, 1), size(X, 3));
rs = RandStream('mt19937ar', 'Seed', 4);
rows = cell(0, 17);
for wi = 1:size(lw, 1)
    An = ampf(Cn, lw(wi, :));
    for u = 1:nU
        nn = zeros(1, 2);  mm = nan(1, 2);  ch = nan(1, 2);  pc = nan(1, 2);
        for c = find(has)
            ac = ampf(UT{c}, lw(wi, :));  ac = ac(u, :);
            idx = zeros(P.n_boot, numel(ac));
            for b = 1:P.n_boot; idx(b, :) = randperm(rs, nC, numel(ac)); end
            an = An(u, :);  nul = mean(an(idx), 2, 'omitnan');
            nn(c) = numel(ac);  mm(c) = mean(ac, 'omitnan');  ch(c) = mean(nul);
            pc(c) = (1 + sum(abs(nul - ch(c)) >= abs(mm(c) - ch(c)))) / (P.n_boot + 1);
        end
        d = NaN;  ci = [NaN NaN];  pp = NaN;  dadj = NaN;  ciadj = [NaN NaN];
        if all(has)
            ae = ampf(UT{1}, lw(wi, :));  ae = ae(u, :);  ar = ampf(UT{2}, lw(wi, :));  ar = ar(u, :);
            ne = numel(ae);  nr = numel(ar);  d = mean(ar, 'omitnan') - mean(ae, 'omitnan');
            pool = [ae ar];  dn = zeros(P.n_boot, 1);  db = dn;
            for b = 1:P.n_boot
                o = randperm(rs, ne + nr);  dn(b) = mean(pool(o(ne + 1:end)), 'omitnan') - mean(pool(o(1:ne)), 'omitnan');
                db(b) = mean(ar(randi(rs, nr, 1, nr)), 'omitnan') - mean(ae(randi(rs, ne, 1, ne)), 'omitnan');
            end
            ci = prctile(db, [2.5 97.5]);  pp = (1 + sum(abs(dn) >= abs(d))) / (P.n_boot + 1);
            X_ = [ones(ne + nr, 1), [WV{1}(:); WV{2}(:)], [zeros(ne, 1); ones(nr, 1)]];  y_ = pool(:);
            ok = all(isfinite([X_ y_]), 2);  Xo = X_(ok, :);  yo = y_(ok);  ie = find(Xo(:, 3) == 0);  ir = find(Xo(:, 3) == 1);
            if numel(ie) > 3 && numel(ir) > 3
                b0 = Xo \ yo;  dadj = b0(3);  ba = zeros(P.n_boot, 1);
                for b = 1:P.n_boot; ii = [ie(randi(rs, numel(ie), numel(ie), 1)); ir(randi(rs, numel(ir), numel(ir), 1))]; bb = Xo(ii, :) \ yo(ii); ba(b) = bb(3); end
                ciadj = prctile(ba, [2.5 97.5]);
            end
        end
        rows(end + 1, :) = {lab{u}, lwl{wi}, nn(1), mm(1), ch(1), pc(1), nn(2), mm(2), ch(2), pc(2), d, ci(1), ci(2), pp, dadj, ciadj(1), ciadj(2)}; %#ok<AGROW>
    end
end
T.cmp_tbl = cell2table(rows, 'VariableNames', {'unit', 'window', 'n_expand', 'mean_expand', 'chance_expand', 'p_expand', 'n_recede', 'mean_recede', 'chance_recede', 'p_recede', ...
    'recede_minus_expand', 'ci_lo', 'ci_hi', 'p_perm', 'adj_diff', 'adj_lo', 'adj_hi'});
fprintf('\n9c expanding vs receding disc (chance = pseudo-trials in the grey windows):\n');
disp(T.cmp_tbl(strcmp(T.cmp_tbl.unit, lab{end}), :));
%% figure 9c
fh = s.fig('Looming: expanding vs receding', 22, 4 * nU + 2);
tl = tiledlayout(fh, nU, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
s.title(tl, sprintf('%s | expanding (orange) vs receding (blue) disc; mean +- SEM; grey bars = amplitude windows', D.short));
cc = {ccol.expand, ccol.recede};
for u = 1:nU
    a = nexttile(tl, (u - 1) * 3 + 1, [1 2]);  hold(a, 'on');  h = gobjects(0);  lg = {};
    for c = find(has)
        h(end + 1) = s.sem(a, rel, reshape(UT{c}(u, :, :), numel(rel), []), cc{c}); lg{end + 1} = sprintf('%s (n %d)', nm{c}(6:end), size(UT{c}, 3)); %#ok<AGROW>
    end
    xline(a, 0, ':');  yline(a, 0, ':');  xlim(a, [rel(1) rel(end)]);  ylabel(a, lab{u}, 'Interpreter', 'none');
    legend(a, h, lg, 'FontSize', 6, 'Location', 'northeast');
    a = nexttile(tl, (u - 1) * 3 + 3);  hold(a, 'on');
    tt = T.cmp_tbl(strcmp(T.cmp_tbl.unit, lab{u}), :);
    bar(a, [tt.mean_expand, tt.mean_recede]);  colororder(a, [cc{1}; cc{2}]);
    plot(a, (1:height(tt)) - 0.15, tt.chance_expand, 'ks', 'MarkerSize', 4);  plot(a, (1:height(tt)) + 0.15, tt.chance_recede, 'ks', 'MarkerSize', 4);
    xticks(a, 1:height(tt));  xticklabels(a, tt.window);  ylabel(a, 'dF/F');
    title(a, sprintf('rec - exp (%s): %+.2f, p %.3f', tt.window{end}, tt.recede_minus_expand(end), tt.p_perm(end)), 'FontWeight', 'normal', 'FontSize', 7);
end
s.save(fh, P, fullfile(P.out_name, D.session), '09_loom_expand_vs_recede');
end

function st = prepost(Xpre, Xpost, n_boot, rs)
[nb, nc] = size(Xpre);
mm = @(X) mean(X, 2, 'omitnan');
obs = mean(mm(Xpost) - mm(Xpre), 'omitnan');
bi = repmat((1:nb).', 1, nc);  bs = zeros(n_boot, 1);
for b = 1:n_boot
    a = Xpre(sub2ind([nb nc], bi, randi(rs, nc, nb, nc)));  c = Xpost(sub2ind([nb nc], bi, randi(rs, nc, nb, nc)));
    bs(b) = mean(mm(c) - mm(a), 'omitnan');
end
Xall = [Xpre Xpost];  bi2 = repmat((1:nb).', 1, 2 * nc);  pn = zeros(n_boot, 1);
for b = 1:n_boot
    [~, o] = sort(rand(rs, nb, 2 * nc), 2);
    Xp = Xall(sub2ind([nb 2 * nc], bi2, o));
    pn(b) = mean(mm(Xp(:, nc + 1:end)) - mm(Xp(:, 1:nc)), 'omitnan');
end
h = floor(nc / 2);
p = (1 + sum(abs(pn) >= abs(obs))) / (n_boot + 1);  if ~isfinite(obs); p = NaN; end
st = struct('pre', mean(mm(Xpre), 'omitnan'), 'post', mean(mm(Xpost), 'omitnan'), 'delta', obs, 'ci', prctile(bs, [2.5 97.5]), 'p', p, ...
    'ref', mean(mm(Xpre(:, nc - h + 1:end)) - mm(Xpre(:, 1:h)), 'omitnan'));
end

function R = resid(Y, W)
R = nan(size(Y));  m = isfinite(Y) & isfinite(W);
if nnz(m) < 10 || std(W(m)) == 0; return; end
p = polyfit(W(m), Y(m), 1);  R = Y - polyval(p, W);
end
