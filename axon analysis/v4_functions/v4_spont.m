function Q = v4_spont(D, G, P, C, e)
% V4_SPONT  spontaneous activity (epoch e of C.roi, built from the spontaneous block or the grey windows): recipe of axon_analysis_V3 section 10b.
%   units = mean of the selected ROIs and every ROI group (average linkage on the 1 s smoothed dF/F, r > P.grp_r_thr);
%   per unit and behaviour: r at lag 0, r at the best lag, shift p, partial r (the other behaviours regressed out) with its shift p; shift cloud of unit 1
n = v4_num();  fs = D.fs;  R = C.roi;
Q = struct('ok', false);
if isempty(e) || ~R.ok(e); return; end
sel = G.sel(:).';
dsm = movmean(double(G.dffn), max(1, round(P.sig_smooth_s * fs)), 2);
if numel(sel) >= 2
    gid = cluster(linkage(pdist(dsm(sel, :), 'correlation'), 'average'), 'cutoff', 1 - P.grp_r_thr, 'criterion', 'distance').';
else
    gid = ones(1, numel(sel));
end
gsz = accumarray(gid(:), 1).';  gmn = accumarray(gid(:), sel(:), [], @min).';
[~, gord] = sort(-1000 * gsz + gmn);  [~, gid] = ismember(gid, gord);
ng = max(gid);  grp = arrayfun(@(g) sel(gid == g), 1:ng, 'UniformOutput', false);
lab = cellfun(@(r) ['ROI ' regexprep(num2str(r), '\s+', ',')], grp, 'UniformOutput', false);
lab = cellfun(@(s) shorten(s), lab, 'UniformOutput', false);
gm = cell2mat(cellfun(@(r) mean(double(G.dffn(r, :)), 1), grp(:), 'UniformOutput', false));

ix = R.ixs{e};  seg = R.segs{e};  ne = numel(ix);  lags = R.lags;  fs5 = R.fs5;
ds_ = max(1, round(fs / 5));
Xg = movmean(gm, max(1, round(P.corr_smooth_s * fs)), 2);  Xg = Xg(:, 1:ds_:end);
U = [mean(R.Xs(sel, ix), 1); Xg(:, ix)];  U = (U - mean(U, 2)) ./ std(U, 0, 2);
units = [{'mean of selected ROIs'}, lab];  nU = size(U, 1);
Y = R.Y5(:, ix);
okb = find(mean(isfinite(Y), 2).' >= 0.7);
Yz = (Y - mean(Y, 2, 'omitnan')) ./ std(Y, 0, 2, 'omitnan');  Yz(~isfinite(Yz)) = 0;
nB = numel(R.beh);
r0 = nan(nU, nB);  rb = r0;  lg = r0;  pb = r0;  rp = r0;  pp = r0;
curve = cell(1, nB);  obsc = cell(1, nB);
rs = RandStream('mt19937ar', 'Seed', 4);
smin = min(round(P.shift_min_s * fs5), floor(0.25 * ne));
for b = okb
    y = Yz(b, :);
    ob = xc_lags(U, y, seg, lags);
    [~, bi] = max(abs(ob), [], 2);
    rb(:, b) = ob(sub2ind(size(ob), (1:nU).', bi));  lg(:, b) = lags(bi).' / fs5;  r0(:, b) = ob(:, lags == 0);
    [nmax, cur] = xc_shift_null(U, y, randi(rs, [smin, ne - smin], 1, P.n_shift), seg, lags);
    pb(:, b) = (1 + sum(nmax >= abs(rb(:, b)), 2)) / (P.n_shift + 1);
    obsc{b} = ob;  curve{b} = [n.pct2(cur.', 2.5); n.pct2(cur.', 97.5)];
    oth = setdiff(okb, b);
    if ~isempty(oth)
        Z = [ones(ne, 1), Yz(oth, :).'];
        ry = y.' - Z * (Z \ y.');  Rx = U.' - Z * (Z \ U.');
        rp(:, b) = corr(Rx, ry);
        sh = randi(rs, [smin, ne - smin], 1, P.n_shift);
        npart = corr(Rx, ry(mod((0:ne - 1).' - sh, ne) + 1));
        pp(:, b) = (1 + sum(abs(npart) >= abs(rp(:, b)), 2)) / (P.n_shift + 1);
    end
end
Q = struct('ok', true, 'units', {units}, 'groups', {grp}, 'grp_lab', {lab}, 'okb', okb, 'beh', {R.beh}, 'r0', r0, 'r_best', rb, 'lag', lg, 'p', pb, ...
    'r_partial', rp, 'p_partial', pp, 'lags_s', lags / fs5, 'curve', {curve}, 'obs', {obsc}, 'epoch', R.epochs{e}, 'len', R.len(e), ...
    'beh_cc', R.beh_cc(:, :, e), 'smin_s', smin / fs5);
end

function s = shorten(s)
if numel(s) > 28; s = [s(1:25) '...']; end
end

function r = xc_lags(X, y, seg, lags)
n = sum(seg(:, 2) - seg(:, 1) + 1);
r = zeros(size(X, 1), numel(lags));
for li = 1:numel(lags)
    lg = lags(li);  acc = zeros(size(X, 1), 1);
    for s = 1:size(seg, 1)
        a = seg(s, 1);  b = seg(s, 2);
        if lg >= 0; xa = X(:, a+lg:b); ya = y(a:b-lg); else; xa = X(:, a:b+lg); ya = y(a-lg:b); end
        acc = acc + xa * ya.';
    end
    r(:, li) = acc / (n - 1);
end
end

function [nul, curve] = xc_shift_null(X, y, shifts, seg, lags)
n = sum(seg(:, 2) - seg(:, 1) + 1);  ne = numel(y);
Ys = y(mod((0:ne-1).' - shifts(:).', ne) + 1);
nul = zeros(size(X, 1), numel(shifts));  curve = zeros(numel(lags), numel(shifts));
for li = 1:numel(lags)
    lg = lags(li);  acc = 0;
    for s = 1:size(seg, 1)
        a = seg(s, 1);  b = seg(s, 2);
        if lg >= 0; acc = acc + X(:, a+lg:b) * Ys(a:b-lg, :); else; acc = acc + X(:, a:b+lg) * Ys(a-lg:b, :); end
    end
    rr = acc / (n - 1);
    nul = max(nul, abs(rr));  curve(li, :) = rr(1, :);
end
end
