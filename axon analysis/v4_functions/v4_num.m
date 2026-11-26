function f = v4_num()
% V4_NUM  small numeric helpers that reproduce the numpy / scipy recipes of the Python analyses.   n = v4_num();  y = n.gauss(x, sigma)
f.pct     = @pct;        % numpy percentile (linear), NaN ignored
f.pct2    = @pct_cols;   % the same for every column of a matrix
f.match   = @do_match;   % optimal 1:k matching inside a caliper (Mahalanobis distance)
f.gauss   = @gauss;      % scipy gaussian_filter1d(mode='nearest') along the rows
f.nsmooth = @nsmooth;    % NaN-aware Gaussian smoothing (xs_common.nsmooth)
f.bin     = @bin_rows;   % mean of the finite samples in every grid bin
f.runprct = @runprct;    % scipy percentile_filter(mode='nearest'), row vector
f.medfilt = @medfilt;    % scipy median_filter(mode='nearest'), vector
f.zs      = @zs;         % z-score ignoring NaN
f.runs    = @runs;       % [first last] indices of the true stretches
f.wmean   = @wmean;      % mean of x over bins anchor + ks, NaN when too few are finite
f.take    = @take;       % x at anchors + ks (events x lags), NaN outside
f.fitr    = @fit_ridge;  % stim_response.fit_ridge
f.pred    = @predict_ridge;
f.lagr    = @lag_pearson;% Pearson r of x(t) with y(t + k) for every circular k
end

function q = pct(x, p)
x = sort(x(isfinite(x)));  x = x(:);  n = numel(x);  q = nan(size(p));
if n == 0; return; end
h = (n - 1) * p(:) / 100;  lo = floor(h);  hi = min(lo + 1, n - 1);
q(:) = x(lo + 1) + (h - lo) .* (x(hi + 1) - x(lo + 1));
end

function q = pct_cols(X, p)
q = nan(1, size(X, 2));
for j = 1:size(X, 2); q(j) = pct(X(:, j), p); end
end

function M = do_match(Zf, Zr, cal, k, C)
% Zf (events x features) and Zr (candidates x features), standardised; C their covariance (+ ridge).  Hungarian assignment without replacement,
% repeated k times; a pair is allowed only if EVERY feature differs by <= cal.  M{i} = rows of Zr matched to event i
[V, L] = eig((C + C.') / 2);  W = V * diag(diag(L) .^ -0.5) * V.';
M = cell(size(Zf, 1), 1);
if isempty(Zf) || isempty(Zr); return; end
cost = pdist2(Zf * W, Zr * W, 'squaredeuclidean');
cost(pdist2(Zf, Zr, 'chebychev') > cal) = Inf;
used = false(1, size(Zr, 1));
for it = 1:k
    c = cost;  c(:, used) = Inf;
    rows = find(any(isfinite(c), 2));  cols = find(any(isfinite(c), 1));
    if isempty(rows) || isempty(cols); break; end
    pairs = matchpairs(c(rows, cols), 1e8);
    if isempty(pairs); break; end
    for p = 1:size(pairs, 1)
        i = rows(pairs(p, 1));  j = cols(pairs(p, 2));
        M{i}(end + 1) = j;  used(j) = true;
    end
end
end

function y = gauss(x, sigma)
r = floor(4 * sigma + 0.5);  k = exp(-0.5 * ((-r:r) / sigma) .^ 2);  k = k / sum(k);
x = double(x);  col = iscolumn(x);  if col; x = x.'; end
y = conv2([repmat(x(:, 1), 1, r), x, repmat(x(:, end), 1, r)], k, 'valid');
if col; y = y.'; end
end

function r = nsmooth(x, sigma)
x = double(x);  m = isfinite(x);  y = x;  y(~m) = 0;
num = gauss(y, sigma);  den = gauss(double(m), sigma);
r = num ./ den;  r(den < 0.05) = NaN;
end

function out = bin_rows(t, X, edges)
t = t(:).';  if isvector(X); X = X(:).'; end
X = double(X);  nb = numel(edges) - 1;
idx = discretize(t, edges);  idx(t >= edges(end)) = NaN;
ok = isfinite(idx);
M = sparse(find(ok), idx(ok), 1, numel(t), nb);
fin = isfinite(X);  X(~fin) = 0;
s = X * M;  c = double(fin) * M;
out = full(s ./ c);  out(full(c) == 0) = NaN;
end

function y = runprct(x, w, p, step)
% value of rank floor(w*p/100) (0-based) in the window of w samples around every sample, edges padded with the first / last value
x = double(x(:)).';  n = numel(x);  h = floor(w / 2);
xp = [repmat(x(1), 1, h), x, repmat(x(end), 1, w - 1 - h)];
pos = unique([1:step:n, n]);  y0 = nan(1, numel(pos));  k = floor(w * p / 100) + 1;
for a = 1:2000:numel(pos)
    b = min(a + 1999, numel(pos));
    W = sort(xp((0:w - 1).' + pos(a:b)), 1);
    y0(a:b) = W(k, :);
end
if step == 1; y = y0; else; y = interp1(pos, y0, 1:n, 'linear'); end
end

function y = medfilt(x, k)
x = double(x(:));  h = floor(k / 2);
xp = [repmat(x(1), h, 1); x; repmat(x(end), h, 1)];
y = movmedian(xp, k);
y = y(h + 1:end - h);
end

function z = zs(v)
z = (v - mean(v(:), 'omitnan')) / std(v(:), 1, 'omitnan');
end

function R = runs(mask)
d = diff([false; mask(:); false]);
R = [find(d == 1), find(d == -1) - 1];
end

function V = take(x, anchors, ks)
x = x(:);  ii = anchors(:) + ks(:).';
V = nan(size(ii));  m = ii >= 1 & ii <= numel(x);  V(m) = x(ii(m));
end

function out = wmean(x, anchors, ks, mincov)
if nargin < 4; mincov = 0.7; end
V = take(x, anchors, ks);
n = sum(isfinite(V), 2);
out = sum(V, 2, 'omitnan') ./ max(n, 1);
out(n < mincov * numel(ks)) = NaN;
end

function model = fit_ridge(X, y)
% 5 contiguous folds, 25 samples purged around each, penalty chosen on the folds (stim_response.fit_ridge)
folds = 5;  purge = 25;  lams = [0.1 1 10 100 1000];
ok = all(isfinite(X), 2) & isfinite(y(:));  idx = find(ok);  n = numel(idx);  model = [];
if n < 400; return; end
Xt = X(idx, :);  yt = y(idx);  yt = yt(:);  mu = mean(Xt, 1);  sd = std(Xt, 1, 1) + 1e-9;  Z = (Xt - mu) ./ sd;  ym = mean(yt);
e = floor(linspace(0, n, folds + 1));  p = size(Z, 2);  best = inf;  bl = lams(1);
for lam = lams
    sse = 0;
    for f = 1:folds
        te = e(f) + 1:e(f + 1);
        tr = true(n, 1);  tr(max(1, e(f) - purge + 1):min(n, e(f + 1) + purge)) = false;
        w = (Z(tr, :).' * Z(tr, :) + lam * sum(tr) * eye(p) / 100) \ (Z(tr, :).' * (yt(tr) - mean(yt(tr))));
        sse = sse + sum((Z(te, :) * w + mean(yt(tr)) - yt(te)) .^ 2);
    end
    if sse < best; best = sse;  bl = lam; end
end
w = (Z.' * Z + bl * n * eye(p) / 100) \ (Z.' * (yt - ym));
model = struct('mu', mu, 'sd', sd, 'ym', ym, 'w', w);
end

function out = predict_ridge(model, X)
out = nan(size(X, 1), 1);  ok = all(isfinite(X), 2);
out(ok) = ((X(ok, :) - model.mu) ./ model.sd) * model.w + model.ym;
end

function full_r = lag_pearson(x, y)
% r of x(t) with y(t + k) for every circular offset k = 0..n-1, each over the samples where both are finite
x = x(:);  y = y(:);  n = numel(x);  mx = isfinite(x);  my = isfinite(y);
x0 = zeros(n, 1);  x0(mx) = x(mx) - mean(x(mx));  y0 = zeros(n, 1);  y0(my) = y(my) - mean(y(my));
cc = @(a, b) real(ifft(conj(fft(a)) .* fft(b)));
N  = max(round(cc(double(mx), double(my))), 1);
sx = cc(x0, double(my));  sy = cc(double(mx), y0);
cov = cc(x0, y0) - sx .* sy ./ N;
vx = cc(x0 .^ 2, double(my)) - sx .^ 2 ./ N;
vy = cc(double(mx), y0 .^ 2) - sy .^ 2 ./ N;
full_r = cov ./ sqrt(max(vx .* vy, 1e-30));
end
