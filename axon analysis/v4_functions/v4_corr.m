function C = v4_corr(D, G, P, epochs)
% V4_CORR  axon - behaviour correlations with the circular-shift control.
%   epochs: struct array with fields name, win (rows [t0 t1] in s); [] = whole recording
%   C.roi   per ROI x behaviour x epoch (recipe of axon_analysis_V3 section 10: native frames, 1 s moving mean, 5 Hz; r at lag 0 and at the best lag
%           within +-P.corr_max_lag_s; p = rank of |r best| among the highest |r| over lags of P.n_shift circularly shifted behaviours)
%   C.xc    population mean vs each behaviour at every lag (grid, band-pass P.xc_filter, recipe of the per-recording figures): r, 95 % band of the shifted
%           behaviour per lag, 95 % line of the highest |r| of a shift, p
%   C.perroi r of every ROI at one fixed lag + shift p (grid, same band-pass)
%   with control blebs (G.bleb): C.xc.(beh).bleb (mean of the blebs vs the behaviour at every lag), bleb_lo / bleb_hi (2.5 / 97.5 % of the single
%   blebs), bleb_p (shift p of the highest |r|), bleb_peak_r; C.bleb_perroi.(beh) = r and p of every bleb, like C.perroi
%   C.tuning population mean (z) per decile of each behaviour
%   used by figures 4 and 6: C.agree (r of every ROI with the mean of the other population ROIs, shift p and 99 % chance level, blebs against the
%   population mean), C.tuning_dff (the deciles in dF/F, per ROI and blebs), C.roi.curve (r at every lag), C.roi.crit (99 % level of the shifted |r|),
%   C.roi.bleb_r (blebs per epoch), C.perroi.(beh).crit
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
crit = r;  curve = nan(nROI, numel(lags), nB, nE);
hasb = isfield(G, 'bleb') && ~isempty(G.bleb);
bleb_r = [];  Xbn = [];
if hasb; Xbn = movmean(double(G.bleb.dffn), w, 2);  Xbn = Xbn(:, 1:ds_:end);  bleb_r = nan(size(Xbn, 1), nB, nE); end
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
    if hasb; Xbe = Xbn(:, ix);  Xbe = (Xbe - mean(Xbe, 2)) ./ std(Xbe, 0, 2); end
    Ye = Y5(:, ix);
    smin = min(round(P.shift_min_s * fs5), floor(0.25 * ne));
    for s = 1:nB
        y = Ye(s, :);
        if mean(isfinite(y)) < 0.7; continue; end
        y = (y - mean(y, 'omitnan')) / std(y, 'omitnan');  y(~isfinite(y)) = 0;
        obs = xc_lags(Xe, y, seg, lags);
        [~, bi] = max(abs(obs), [], 2);
        r(:, s, e) = obs(sub2ind(size(obs), (1:nROI).', bi));  lag(:, s, e) = lags(bi) / fs5;  r0(:, s, e) = obs(:, lags == 0);
        curve(:, :, s, e) = obs;
        nul = xc_shift_null(Xe, y, randi(rs, [smin, ne - smin], 1, P.n_shift), seg, lags);
        p(:, s, e) = (1 + sum(nul >= abs(r(:, s, e)), 2)) / (P.n_shift + 1);
        for i = 1:nROI; crit(i, s, e) = n.pct(nul(i, :), 99); end         % |r| a shifted behaviour reaches in 1 % of the shifts
        if hasb                                                           % the blebs at their best lag, like the ROIs
            ob = xc_lags(Xbe, y, seg, lags);  [~, bj] = max(abs(ob), [], 2);
            bleb_r(:, s, e) = ob(sub2ind(size(ob), (1:size(ob, 1)).', bj));
        end
    end
    bcc(:, :, e) = corrcoef(Ye.', 'Rows', 'pairwise');
end
C.roi = struct('r', r, 'r0', r0, 'lag', lag, 'p', p, 'beh', {bn}, 'epochs', {{epochs.name}}, 'ok', eok, 'len', elen, 'beh_cc', bcc, ...
    'shortened', 0.25 * elen < P.shift_min_s, 'fs5', fs5, 'Xs', Xs, 'Y5', Y5, 'segs', {segs}, 'ixs', {ixs}, 'lags', lags, ...
    'curve', curve, 'crit', crit, 'bleb_r', bleb_r);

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
if hasb
    xb = flt(G.bleb.pop);
    Xbf = zeros(G.bleb.n, nb);  for i = 1:G.bleb.n; Xbf(i, :) = flt(G.bleb.dff(i, :)); end
    C.Xbf = Xbf;
end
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
    if hasb                                              % the same shifts for the blebs
        fb = n.lagr(xb, y);  rb = fb(mod(xl, nb) + 1).';
        one_ = zeros(size(Xbf, 1), numel(xl));
        for q = 1:size(Xbf, 1); f_ = n.lagr(Xbf(q, :), y);  one_(q, :) = f_(mod(xl, nb) + 1).'; end
        pkb = max(abs(fb(mod(sh + xl, nb) + 1)), [], 2);
        [~, kb] = max(abs(rb));
        xc.(gb{i}).bleb = rb;
        xc.(gb{i}).bleb_lo = n.pct2(one_, 2.5);  xc.(gb{i}).bleb_hi = n.pct2(one_, 97.5);
        xc.(gb{i}).bleb_p = (1 + sum(pkb >= max(abs(rb)))) / (1 + P.n_shift);
        xc.(gb{i}).bleb_peak_r = rb(kb);
    end
end
C.xc = xc;

%% ---- per ROI at one fixed lag, shift p (every lag at least shift_min_s away)
Xf = zeros(nROI, nb);
for i = 1:nROI; Xf(i, :) = flt(G.dff(i, :)); end
C.Xf = Xf;
per = struct();  bper = struct();
for b = {'pad', 'whisk', 'pupil', 'jaw', 'loco', 'lick'}
    if ~isfield(G.beh, b{1}); continue; end
    y = flt(G.beh.(b{1}));
    lagb = 0;  if strcmp(b{1}, 'pupil'); lagb = round(P.pupil_lag_s / dt); end
    sep2 = round(P.shift_min_s / dt);  if nb < 2 * sep2 + 10; sep2 = floor(nb / 4); end
    rv = nan(nROI, 1);  pv = nan(nROI, 1);  cv = nan(nROI, 1);
    for i = 1:nROI
        full_ = n.lagr(Xf(i, :), y);
        rv(i) = full_(mod(lagb, nb) + 1);
        nul = full_(sep2 + 1:nb - sep2);
        pv(i) = (1 + sum(abs(nul) >= abs(rv(i)))) / (1 + numel(nul));
        cv(i) = n.pct(abs(nul), 99);
    end
    per.(b{1}) = struct('r', rv, 'p', pv, 'lag', lagb * dt, 'crit', cv);
    if hasb
        rb = nan(G.bleb.n, 1);  pb = rb;
        for i = 1:G.bleb.n
            full_ = n.lagr(Xbf(i, :), y);
            rb(i) = full_(mod(lagb, nb) + 1);
            nul = full_(sep2 + 1:nb - sep2);
            pb(i) = (1 + sum(abs(nul) >= abs(rb(i)))) / (1 + numel(nul));
        end
        bper.(b{1}) = struct('r', rb, 'p', pb, 'lag', lagb * dt);
    end
end
C.perroi = per;
C.bleb_perroi = bper;

%% ---- agreement: every ROI against the mean of the OTHER ROIs of the population (same band-pass, lag 0), and the blebs against the population mean
sel = G.sel(:);
sep3 = round(P.shift_min_s / dt);  if nb < 2 * sep3 + 10; sep3 = floor(nb / 4); end
ag = struct('r', nan(nROI, 1), 'p', nan(nROI, 1), 'crit', nan(nROI, 1), 'bleb_r', []);
for i = 1:nROI
    oth = sel(sel ~= i);
    if isempty(oth); continue; end
    full_ = n.lagr(Xf(i, :), mean(Xf(oth, :), 1, 'omitnan'));
    ag.r(i) = full_(1);
    nul = full_(sep3 + 1:nb - sep3);
    ag.p(i) = (1 + sum(abs(nul) >= abs(ag.r(i)))) / (1 + numel(nul));
    ag.crit(i) = n.pct(abs(nul), 99);
end
if hasb
    mpop = mean(Xf(sel, :), 1, 'omitnan');
    ag.bleb_r = nan(G.bleb.n, 1);
    for i = 1:G.bleb.n; full_ = n.lagr(Xbf(i, :), mpop); ag.bleb_r(i) = full_(1); end
end
% the "odd ones" of figures 4 and 6: population ROIs agreeing clearly less than the typical one (r below the median - P.odd_drop), at most P.odd_max;
% when none is, the 2 lowest are shown and ag.clear = false
v = ag.r(sel);  [~, o] = sort(v, 'ascend');  o = o(isfinite(v(o)));
low = o(v(o) < median(v, 'omitnan') - P.odd_drop);
ag.clear = ~isempty(low);
if ag.clear; ag.odd = sel(low(1:min(P.odd_max, end))); else; ag.odd = sel(o(1:min(2, end))); end
C.agree = ag;

%% ---- tuning curves
z = n.zs(G.pop);  tun = struct();  tun_dff = struct();     % tun_dff: the same deciles in dF/F (change from the mean), per ROI and for the blebs
for b = {'pupil', 'pad', 'whisk', 'jaw', 'loco'}
    if ~isfield(G.beh, b{1}); continue; end
    v = G.beh.(b{1});  bb = v;
    if strcmp(b{1}, 'pupil'); k = round(P.pupil_lag_s / dt);  bb = [v(k + 1:end), nan(1, k)]; end
    ok = isfinite(z) & isfinite(bb);
    if sum(ok) < 500; continue; end
    ed = arrayfun(@(q) n.pct(bb(ok), q), linspace(0, 100, P.tuning_bins + 1));
    which = min(max(sum(bb(:) >= ed(:).', 2), 1), P.tuning_bins);
    tun.(b{1}) = arrayfun(@(j) mean(z(ok & which.' == j), 'omitnan'), 1:P.tuning_bins);
    d = struct('pop', decile_change(G.pop, ok, which, P.tuning_bins), 'roi', nan(nROI, P.tuning_bins), 'bleb', []);
    for i = 1:nROI; d.roi(i, :) = decile_change(G.dff(i, :), ok, which, P.tuning_bins); end
    if hasb; d.bleb = decile_change(G.bleb.pop, ok, which, P.tuning_bins); end
    tun_dff.(b{1}) = d;
end
C.tuning = tun;
C.tuning_dff = tun_dff;
end

function m = decile_change(x, ok, which, nbin)
% mean of x per behaviour decile minus its mean over all the bins used
x = x(:).';  ok = ok(:).' & isfinite(x);  which = which(:).';
m = arrayfun(@(j) mean(x(ok & which == j)), 1:nbin) - mean(x(ok));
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
