function C = v4_corr(D, G, P, epochs)
% V4_CORR  axon - behaviour correlations with the circular-shift control.
%   epochs: struct array with fields name, win (rows [t0 t1] in s); [] = whole recording
%   C.roi   per ROI x behaviour x epoch (recipe of axon_analysis_V3 section 10: native frames, 1 s moving mean, 5 Hz; r at lag 0 and at the best lag
%           within +-P.corr_max_lag_s; p = rank of |r best| among the highest |r| over lags of P.n_shift circularly shifted behaviours)
%   C.xc    population mean vs each behaviour at every lag (grid, band-pass P.xc_filter, recipe of the per-recording figures): r, 95 % band of the shifted
%           behaviour per lag, 95 % line of the highest |r| of a shift, p
%   C.perroi r of every ROI at one fixed lag + shift p (grid, same band-pass)
%   C.tuning population mean (z) per decile of each behaviour
n = v4_num();  fs = D.fs;  nROI = D.nROI;  tca = D.tca;  dt = G.dt;
if isempty(epochs); epochs = struct('name', 'whole recording', 'win', [tca(1) tca(end)]); end

%% ---- ROI x behaviour x epoch (V3)
order = {'PupilArea', 'WhiskIndex', 'JawME', 'FacePadME', 'EyeLidOpening', 'LocSpeed', 'LickRate', 'RigidShift'};
bn = order(isfield(G.bn, order));  nB = numel(bn);
ds_ = max(1, round(fs / 5));  fs5 = fs / ds_;  t5 = tca(1:ds_:end);
w = max(1, round(P.corr_smooth_s * fs));
Xs = movmean(double(G.dffn), w, 2);  Xs = Xs(:, 1:ds_:end);
Y5 = nan(nB, numel(t5));
for s = 1:nB; y = movmean(double(G.bn.(bn{s})), w, 'omitnan');  Y5(s, :) = y(1:ds_:end); end
L = round(P.corr_max_lag_s * fs5);  lags = -L:L;  nE = numel(epochs);
r = nan(nROI, nB, nE);  r0 = r;  lag = r;  p = r;  bcc = nan(nB, nB, nE);  elen = zeros(nE, 1);  eok = false(nE, 1);
rs = RandStream('mt19937ar', 'Seed', 1);
segs = cell(nE, 1);  ixs = cell(nE, 1);
for e = 1:nE
    seg = zeros(0, 2);  ix = [];
    for k = 1:size(epochs(e).win, 1)
        ii = find(t5 >= epochs(e).win(k, 1) & t5 <= epochs(e).win(k, 2));
        if numel(ii) > 2 * L + 5; seg(end + 1, :) = [numel(ix) + 1, numel(ix) + numel(ii)];  ix = [ix, ii]; end %#ok<AGROW>
    end
    ne = numel(ix);  elen(e) = ne / fs5;  segs{e} = seg;  ixs{e} = ix;
    if elen(e) < P.corr_min_epoch_s || nB == 0; continue; end
    eok(e) = true;
    Xe = Xs(:, ix);  Xe = (Xe - mean(Xe, 2)) ./ std(Xe, 0, 2);
    Ye = Y5(:, ix);
    smin = min(round(P.shift_min_s * fs5), floor(0.25 * ne));
    for s = 1:nB
        y = Ye(s, :);
        if mean(isfinite(y)) < 0.7; continue; end
        y = (y - mean(y, 'omitnan')) / std(y, 'omitnan');  y(~isfinite(y)) = 0;
        obs = xc_lags(Xe, y, seg, lags);
        [~, bi] = max(abs(obs), [], 2);
        r(:, s, e) = obs(sub2ind(size(obs), (1:nROI).', bi));  lag(:, s, e) = lags(bi) / fs5;  r0(:, s, e) = obs(:, lags == 0);
        nul = xc_shift_null(Xe, y, randi(rs, [smin, ne - smin], 1, P.n_shift), seg, lags);
        p(:, s, e) = (1 + sum(nul >= abs(r(:, s, e)), 2)) / (P.n_shift + 1);
    end
    bcc(:, :, e) = corrcoef(Ye.', 'Rows', 'pairwise');
end
C.roi = struct('r', r, 'r0', r0, 'lag', lag, 'p', p, 'beh', {bn}, 'epochs', {{epochs.name}}, 'ok', eok, 'len', elen, 'beh_cc', bcc, ...
    'shortened', 0.25 * elen < P.shift_min_s, 'fs5', fs5, 'Xs', Xs, 'Y5', Y5, 'segs', {segs}, 'ixs', {ixs}, 'lags', lags);

%% ---- population mean at every lag (grid)
if isempty(P.xc_filter)
    ws_ = max(1, round(P.corr_smooth_s / dt));                       % the smoothing of the ROI heatmaps
    flt = @(v) movmean(v, ws_, 'omitnan') - mean(v, 'omitnan');
else
    flt = @(v) n.nsmooth(v, P.xc_filter(1) / dt) - n.nsmooth(v, P.xc_filter(2) / dt);
end
gb = {'pupil', 'whisk', 'jaw', 'pad', 'eyelid', 'loco', 'shift', 'lick'};
gb = gb(isfield(G.beh, gb));
x = flt(G.pop);  nb = G.nb;
ml = round(P.xc_max_lag_s / dt);  xl = -ml:ml;
sep = round(P.shift_min_s / dt) + ml;  if nb < 2 * sep + 10; sep = floor(nb / 4); end
xc = struct('beh', {gb}, 'lags', xl * dt);
rs = RandStream('mt19937ar', 'Seed', 2);
for i = 1:numel(gb)
    y = flt(G.beh.(gb{i}));
    if mean(isfinite(y)) < 0.3; continue; end
    full_ = n.lagr(x, y);
    rr = full_(mod(xl, nb) + 1).';
    sh = randi(rs, [sep, nb - sep - 1], P.n_shift, 1);
    nul = full_(mod(sh + xl, nb) + 1);                       % shifts x lags
    pk = max(abs(nul), [], 2);
    [~, k] = max(abs(rr));
    xc.(gb{i}) = struct('r', rr, 'lo', n.pct2(nul, 2.5), 'mid', n.pct2(nul, 50), 'hi', n.pct2(nul, 97.5), 'peak95', n.pct(pk, 95), ...
        'p', (1 + sum(pk >= max(abs(rr)))) / (1 + P.n_shift), 'peak_r', rr(k), 'peak_lag', xl(k) * dt);
end
C.xc = xc;

%% ---- per ROI at one fixed lag, shift p (every lag at least shift_min_s away)
Xf = zeros(nROI, nb);
for i = 1:nROI; Xf(i, :) = flt(G.dff(i, :)); end
C.Xf = Xf;
per = struct();
for b = {'pad', 'whisk', 'pupil', 'jaw', 'loco', 'lick'}
    if ~isfield(G.beh, b{1}); continue; end
    y = flt(G.beh.(b{1}));
    lagb = 0;  if strcmp(b{1}, 'pupil'); lagb = round(P.pupil_lag_s / dt); end
    sep2 = round(P.shift_min_s / dt);  if nb < 2 * sep2 + 10; sep2 = floor(nb / 4); end
    rv = nan(nROI, 1);  pv = nan(nROI, 1);
    for i = 1:nROI
        full_ = n.lagr(Xf(i, :), y);
        rv(i) = full_(mod(lagb, nb) + 1);
        nul = full_(sep2 + 1:nb - sep2);
        pv(i) = (1 + sum(abs(nul) >= abs(rv(i)))) / (1 + numel(nul));
    end
    per.(b{1}) = struct('r', rv, 'p', pv, 'lag', lagb * dt);
end
C.perroi = per;

%% ---- tuning curves
z = n.zs(G.pop);  tun = struct();
for b = {'pupil', 'pad', 'whisk', 'jaw', 'loco'}
    if ~isfield(G.beh, b{1}); continue; end
    v = G.beh.(b{1});  bb = v;
    if strcmp(b{1}, 'pupil'); k = round(P.pupil_lag_s / dt);  bb = [v(k + 1:end), nan(1, k)]; end
    ok = isfinite(z) & isfinite(bb);
    if sum(ok) < 500; continue; end
    ed = arrayfun(@(q) n.pct(bb(ok), q), linspace(0, 100, P.tuning_bins + 1));
    which = min(max(sum(bb(:) >= ed(:).', 2), 1), P.tuning_bins);
    tun.(b{1}) = arrayfun(@(j) mean(z(ok & which.' == j), 'omitnan'), 1:P.tuning_bins);
end
C.tuning = tun;
end

function r = xc_lags(X, y, seg, lags)
% correlation of every row of X with y at each lag; X and y are z-scored over the epoch (concatenation of the segments); positive lag = X follows y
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
% the statistic of xc_lags for y circularly shifted by every value of shifts:  nul [rows of X x shifts] = max |r| over the lags;  curve = r of row 1 at every lag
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
