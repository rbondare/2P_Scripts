function R = v4_stim(D, G, P, ons, keys, blks, spans)
% V4_STIM  stimulus / trial aligned responses, one struct per stimulus type.
%   ons    onset times (s), keys (string, e.g. "flash", "square"), blks (block number of every onset), spans [nBlocks x 2] block times (for the shifted null)
%   R.(key): rel (s), A [ROI x time x trial] (baseline subtracted), pop [time x trial] (population mean), amp [ROI x trial], pop_amp, blk, on,
%            beh.(name) [time x trial] (session z, baseline subtracted), pre.(name) / ev.(name) (state before / change in the response window),
%            rel_p / rel (trial reliability), dir (moving bar), null (shifted-onset test of the population response), mv (movement-removed, grid),
%            bleb [time x trial] (mean of the control blebs, same alignment and baseline) and null_bleb, [] without blebs
n = v4_num();  dt = G.dt;  tca = D.tca;  fs = D.fs;
ons = ons(:);  keys = string(keys(:));  blks = blks(:);
fin = isfinite(ons);  ons = ons(fin);  keys = keys(fin);  blks = blks(fin);
use_hp = strcmp(P.dff_source, 'best');           % 30 s high-pass on the stimulus traces for 'best' dF/F (as the Python figures); 'pipeline' = raw (as V3)
hp = @(v) v - n.nsmooth(v, P.hp_s / dt);
%% traces (see v4_stim_traces)
native = strcmp(P.stim_dt, 'native');
Xs = v4_stim_traces(D, G, P);
Xb = [];  Pb = [];
if isfield(G, 'bleb') && ~isempty(G.bleb)                % control blebs, processed like the ROIs
    Gb = struct('t', G.t, 'dt', G.dt, 'dff', G.bleb.dff, 'dffn', G.bleb.dffn);
    Db = D;  Db.nROI = G.bleb.n;
    Xb = v4_stim_traces(Db, Gb, P);
    Pb = G.bleb.pop;  if use_hp; Pb = hp(Pb); end
end
%% behaviour (session z on the grid)
bnames = {'whisk', 'pad', 'pupil', 'jaw', 'loco', 'lick'};  bnames = bnames(isfield(G.beh, bnames));
Z = struct();  for i = 1:numel(bnames); Z.(bnames{i}) = n.zs(G.beh.(bnames{i})); end
%% movement-removed population (stim_response.py: face, whisking, ball at lags -1..+3 s, trained outside [-3, +12] s of every onset)
Ph = hp(G.pop);  fam = intersect({'pad', 'whisk', 'loco'}, bnames, 'stable');  res = [];
if ~isempty(fam)
    mask = isfinite(Ph(:));
    for o = ons.'
        i1 = floor((o - 3 - G.e0) / dt) + 1;  i2 = floor((o + 12 - G.e0) / dt) + 1;
        mask(max(i1, 1):min(i2, G.nb)) = false;
    end
    lags = round((-1:0.4:3.0001) / dt);  Xd = zeros(G.nb, numel(fam) * numel(lags));  c = 0;
    for i = 1:numel(fam)
        v = hp(Z.(fam{i}));  v = v(:);
        for l = lags; c = c + 1;  Xd(:, c) = circshift(v, -l); end
    end
    Xt = Xd;  Xt(~mask, :) = NaN;  yt = Ph(:);  yt(~mask) = NaN;
    model = n.fitr(Xt, yt);
    if ~isempty(model); res = Ph(:).' - n.pred(model, Xd).'; end
end

R = struct();
rs = RandStream('mt19937ar', 'Seed', 3);
for key = unique(keys, 'stable').'
    k = char(key);
    if ~isfield(P.stim_win, k); continue; end
    m = keys == key;
    if sum(m) < P.stim_min_trials; continue; end
    on = ons(m);  bk = blks(m);
    w = P.stim_win.(k);
    if native
        nc = round(diff(w) * fs) + 1;  rel = linspace(w(1), w(2), nc);
        A = align_trials_to_onsets(on, Xs, tca, -w(1), w(2), nc);                         % ROI x time x trial
        outside = on + w(1) < tca(1) | on + w(2) > tca(end);
        A(:, :, outside) = NaN;
    else
        rel = w(1):dt:w(2) + 1e-9;  nc = numel(rel);
        idx = floor((on + rel - G.e0) / dt) + 1;                                          % trial x time
        A = nan(D.nROI, nc, numel(on));
        for r = 1:D.nROI
            V = nan(numel(on), nc);  ok = idx >= 1 & idx <= G.nb;  x = Xs(r, :);  V(ok) = x(idx(ok));
            A(r, :, :) = permute(V, [3 2 1]);
        end
    end
    bm = rel >= P.stim_base.(k)(1) & rel < P.stim_base.(k)(2);
    am = rel >= P.stim_resp.(k)(1) & rel <= P.stim_resp.(k)(2);
    A = A - mean(A(:, bm, :), 2, 'omitnan');
    S = struct('key', k, 'rel', rel, 'on', on, 'blk', bk, 'n', numel(on), 'win', w, 'base', P.stim_base.(k), 'resp', P.stim_resp.(k), 'A', A);
    S.pop = reshape(mean(A(G.sel, :, :), 1, 'omitnan'), nc, numel(on));
    S.amp = reshape(mean(A(:, am, :), 2, 'omitnan'), D.nROI, numel(on));
    S.pop_amp = mean(S.pop(am, :), 1, 'omitnan');
    %% behaviour at the same onsets
    relg = w(1):dt:w(2) + 1e-9;  S.relg = relg;
    idxg = floor((on + relg - G.e0) / dt) + 1;
    S.beh = struct();  S.pre = struct();  S.ev = struct();
    bmg = relg >= P.stim_base.(k)(1) & relg < P.stim_base.(k)(2);  amg = relg >= P.stim_resp.(k)(1) & relg <= P.stim_resp.(k)(2);
    for i = 1:numel(bnames)
        v = Z.(bnames{i});  V = nan(size(idxg));  ok = idxg >= 1 & idxg <= G.nb;  V(ok) = v(idxg(ok));
        S.pre.(bnames{i}) = mean(V(:, bmg), 2, 'omitnan').';
        V = V - mean(V(:, bmg), 2, 'omitnan');
        S.beh.(bnames{i}) = V.';
        S.ev.(bnames{i}) = mean(V(:, amg), 2, 'omitnan').';
    end
    %% movement-removed mean (grid)
    S.mv = [];
    if ~isempty(res)
        V = nan(size(idxg));  ok = idxg >= 1 & idxg <= G.nb;  V(ok) = res(idxg(ok));
        V = V - mean(V(:, bmg), 2, 'omitnan');
        Vr = nan(size(idxg));  Vr(ok) = Ph(idxg(ok));  Vr = Vr - mean(Vr(:, bmg), 2, 'omitnan');
        S.mv = struct('relg', relg, 'res', V.', 'raw', Vr.', 'res_amp', mean(V(:, amg), 2, 'omitnan').');
    end
    %% moving bar directions (random-number replay, as V3)
    S.dir = nan(1, numel(on));
    if strcmp(k, 'bar')
        for b = unique(bk).'
            order = reconstruct_direction_order(D.S(b), 'bar_orientations');
            j = find(bk == b);
            S.dir(j) = order(mod((0:numel(j) - 1), numel(order)) + 1);
        end
        rng(1);
    end
    %% shifted-onset null of the population response (onsets shifted within their block)
    base_x = G.pop;  if use_hp; base_x = Ph; end
    S.null = shift_test(base_x, G, on, spans(bk, :), P.stim_base.(k), P.stim_resp.(k), P.n_stim_shift, rs);
    if ~isempty(res)
        S.null_mv = shift_test(res, G, on, spans(bk, :), P.stim_base.(k), P.stim_resp.(k), P.n_stim_shift, rs);
    else
        S.null_mv = [];
    end
    %% trial reliability against independently circularly shifted trials (V3)
    grp = ones(1, numel(on));  if strcmp(k, 'bar'); grp = findgroups(S.dir); end
    if P.n_rel > 0
        [S.rel_r, S.rel_p] = trial_reliability(A, rel, grp, P.n_rel);
    else
        S.rel_r = nan(D.nROI, 1);  S.rel_p = nan(D.nROI, 1);            % the pooled script does not need it
    end
    %% control blebs at the same onsets
    S.bleb = [];  S.null_bleb = [];
    if ~isempty(Xb)
        if native
            Ab = align_trials_to_onsets(on, Xb, tca, -w(1), w(2), nc);
            Ab(:, :, outside) = NaN;
        else
            Ab = nan(size(Xb, 1), nc, numel(on));
            for r = 1:size(Xb, 1)
                V = nan(numel(on), nc);  ok = idx >= 1 & idx <= G.nb;  x = Xb(r, :);  V(ok) = x(idx(ok));
                Ab(r, :, :) = permute(V, [3 2 1]);
            end
        end
        Ab = Ab - mean(Ab(:, bm, :), 2, 'omitnan');
        S.bleb = reshape(mean(Ab, 1, 'omitnan'), nc, numel(on));
        S.null_bleb = shift_test(Pb, G, on, spans(bk, :), P.stim_base.(k), P.stim_resp.(k), P.n_stim_shift, RandStream('mt19937ar', 'Seed', 4));
        fprintf('  %-12s blebs %+.3f dF/F (shifted onsets: %+.3f, p %.3f)\n', k, S.null_bleb.obs, S.null_bleb.centre, S.null_bleb.p);
    end
    R.(k) = S;
    fprintf('  %-12s %3d trials | population response %+.3f dF/F (shifted onsets: %+.3f, p %.3f)%s | reliable ROIs (p < 0.01): %d of %d\n', k, S.n, S.null.obs, S.null.centre, S.null.p, ...
        mvtxt(S), sum(S.rel_p < 0.01), D.nROI);
end
end

function s = mvtxt(S)
s = '';  if ~isempty(S.null_mv); s = sprintf(' | movement removed %+.3f (p %.3f)', S.null_mv.obs, S.null_mv.p); end
end

function T = shift_test(x, G, on, sp, bw, aw, nn, rs)
% mean (response window - baseline window) over trials, against the same onsets shifted by 20-80 % of their block
dt = G.dt;  ok = isfinite(x(:));  y = x(:);  y(~ok) = 0;
cs = [0; cumsum(y)];  cn = [0; cumsum(double(ok))];
obs = mean(amp(on), 'omitnan');
[u, ~, ic] = unique(sp, 'rows');
nul = nan(nn, 1);
for j = 1:nn
    o2 = on;
    for g = 1:size(u, 1)
        m = ic == g;  dur = u(g, 2) - u(g, 1);
        if ~isfinite(dur) || dur <= 0; continue; end
        d = (0.2 + 0.6 * rand(rs)) * dur;
        o2(m) = u(g, 1) + mod(on(m) - u(g, 1) + d, dur);
    end
    nul(j) = mean(amp(o2), 'omitnan');
end
nul = nul(isfinite(nul));  c = mean(nul);
T = struct('obs', obs, 'centre', c, 'sd', std(nul), 'p', (1 + sum(abs(nul - c) >= abs(obs - c))) / (1 + numel(nul)), 'band', [prctile(nul, 2.5), prctile(nul, 97.5)]);

    function a = amp(o)
        a = wm(o, aw) - wm(o, bw);
    end
    function m = wm(o, w)
        i1 = floor((o + w(1) - G.e0) / dt);  i2 = floor((o + w(2) - G.e0) / dt) + 1;
        good = i1 >= 0 & i2 <= numel(y) & i2 > i1;
        i1 = min(max(i1, 0), numel(y));  i2 = min(max(i2, 0), numel(y));
        m = (cs(i2 + 1) - cs(i1 + 1)) ./ (cn(i2 + 1) - cn(i1 + 1));
        m(~good) = NaN;
    end
end

function [rel, p_rel] = trial_reliability(Cb, tcom, grp, n_perm)
% mean pairwise correlation between trials (from the onset on) per ROI, against independently circularly shifted trials (axon_analysis_V3)
pm   = @(M) mean(nonzeros(tril(corrcoef(M, 'Rows', 'pairwise'), -1)), 'omitnan');
nROI = size(Cb, 1);  ridx = find(tcom >= 0);
rel = nan(nROI, 1);  p_rel = nan(nROI, 1);
rs = RandStream('mt19937ar', 'Seed', 11);
for r = 1:nROI
    Mr = reshape(Cb(r, ridx, :), numel(ridx), []);
    Mr = Mr(:, any(isfinite(Mr), 1));  g = grp(any(isfinite(reshape(Cb(r, ridx, :), numel(ridx), [])), 1));
    if size(Mr, 2) < 3; continue; end
    rel(r) = mean(arrayfun(@(q) pm(Mr(:, g == q)), unique(g)), 'omitnan');
    nul = zeros(1, n_perm);
    for p = 1:n_perm
        sh = randi(rs, numel(ridx), 1, size(Mr, 2));
        Ms = Mr(sub2ind(size(Mr), mod((0:numel(ridx) - 1).' + sh, numel(ridx)) + 1, repmat(1:size(Mr, 2), numel(ridx), 1)));
        nul(p) = mean(arrayfun(@(q) pm(Ms(:, g == q)), unique(g)), 'omitnan');
    end
    p_rel(r) = (1 + sum(nul >= rel(r))) / (n_perm + 1);
end
end
