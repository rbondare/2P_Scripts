function ok = v4_encoding_check()
% V4_ENCODING_CHECK  tests of the regression engine (v4_enc_engine / v4_enc_folds / the design columns of v4_encoding) on data with a known answer:
%   1 brute force   with one fixed penalty the held-out predictions equal a plain ridge fit on the same training rows (standardised columns, backslash)
%   2 oracle        signal = columns of one group x known weights + noise: R2 alone of that group = its true share, other groups ~ 0, shifted signal ~ 0
%   3 columns       lag_cols / event_cols on a tiny example
%   4 epochs        R2 is scored per epoch, with the resting baseline (a constant offset inside an epoch is something to explain)
P = v4_defaults();  dt = 0.2;  rs = RandStream('mt19937ar', 'Seed', 11);
res = {};
nb = 9000;  use = true(nb, 1);  use(1:300) = false;  use(4000:4100) = false;
F = v4_enc_folds(use, dt, P);
%% 1 brute force
p = 12;  X = randn(rs, nb, p);  X(:, 1) = X(:, 1) + 0.6 * X(:, 2);  Y = X(:, [2 5 7]) * [1; -0.5; 0.8] + 0.3 * randn(rs, nb, 3);  Y = [Y, randn(rs, nb, 2)];  Y(~use, :) = 0;  X(~use, :) = 0;
P1 = P;  P1.enc_alphas = 0.01;  J = [1 2 3 5 7 9];
ep = struct('all', use);
R = v4_enc_engine(X, Y, ep, struct('s', J), F, P1, {'s'}, size(Y, 2), 'all');
dmax = 0;
for f = 1:F.n_outer
    tr = F.outer{f}.train;  te = F.outer{f}.test;
    Z = X(tr, J);  mu = mean(Z, 1);  sd = std(Z, 1, 1);  Z = (Z - mu) ./ sd;  n = size(Z, 1);
    for k = 1:size(Y, 2)
        y = Y(tr, k);  w = (Z.' * Z + 0.01 * n * eye(numel(J))) \ (Z.' * (y - mean(y)));
        pr = ((X(te, J) - mu) ./ sd) * w + mean(y);
        dmax = max(dmax, max(abs(pr - R.s.pred(te, k))));
    end
end
res(end + 1, :) = {'brute-force ridge, max |prediction difference|', dmax, dmax < 1e-7};
%% 2 oracle: the true share of variance is known
X = randn(rs, nb, 30);  X(~use, :) = 0;
g1 = 1:10;  g2 = 11:20;  g3 = 21:30;
w = randn(rs, 10, 1);  sig = X(:, g1) * w;  sig = sig / std(sig(use));
noise = randn(rs, nb, 1) * sqrt(1.5);                    % signal variance 1, noise 1.5: true R2 = 1 / 2.5 = 0.40
y = sig + noise;  y = y - mean(y(use));  y(~use) = 0;
lo = round(P.enc_min_shift_s / dt);  rows = find(use);
Ysh = zeros(nb, 20);
for j = 1:20; s = randi(rs, [lo, numel(rows) - lo]);  Ysh(rows, j) = circshift(y(rows), s); end
subs = struct('g1', g1, 'g2', g2, 'g3', g3, 'all', 1:30);
R = v4_enc_engine(X, [y, Ysh], ep, subs, F, P, {}, 1, 'all');
r_g1 = R.g1.r2(1, 1);  r_g2 = R.g2.r2(1, 1);  r_all = R.all.r2(1, 1);  r_null = mean(R.all.r2(1, 2:end));
res(end + 1, :) = {'oracle, true group alone (true R2 0.40)', r_g1, abs(r_g1 - 0.40) < 0.05};
res(end + 1, :) = {'oracle, unrelated group alone (true 0)', r_g2, abs(r_g2) < 0.03};
res(end + 1, :) = {'oracle, all columns (true R2 0.40, less the cost of 20 useless columns)', r_all, r_all > 0.34 && r_all < 0.42};
res(end + 1, :) = {'oracle, shifted signal (chance, true 0)', r_null, abs(r_null) < 0.03};
%% 4 epochs and the resting baseline: an offset of +1 inside epoch "e1", known to the model through a column, is explained; unknown, it is not
X = randn(rs, nb, 4);  e1 = false(nb, 1);  e1(2000:2999) = true;  e1(6000:6999) = true;  X(:, 4) = double(e1);  X(~use, :) = 0;
y = 0.3 * X(:, 1) + 1.0 * e1 + 0.3 * randn(rs, nb, 1);  y(~use) = 0;
rest = use & ~e1;
ep2 = struct('all', use, 'e1', use & e1, 'rest', rest);
R = v4_enc_engine(X, y, ep2, struct('with', 1:4, 'without', 1:3), F, P, {}, 1, 'rest');
res(end + 1, :) = {'epoch with an offset the model knows: R2 in e1', R.with.r2(2), R.with.r2(2) > 0.9};
% without the column the intercept still carries part of the offset (e1 = 23 % of the usable rows): SST = 1 + 0.09 + 0.09 = 1.18 per row, SSE = (1 - 0.23)^2 + 0.09 = 0.68
% (the column x1 is known, its noise is not), R2 = 0.42, far below the 0.92 with the column
res(end + 1, :) = {'epoch with an offset the model does not know: R2 in e1 (analytic 0.42)', R.without.r2(2), abs(R.without.r2(2) - 0.42) < 0.05 && R.without.r2(2) < R.with.r2(2) - 0.3};
%% 3 columns
x = (1:10).';  lc = encoding_lag_cols(x, [0 0.4 0.8], dt, 10);
exp_ = [mean([1 2]), mean([3 4]); mean([2 3]), mean([4 5])];
res(end + 1, :) = {'lag_cols: boxcar means at t + lag', max(abs(lc(1:2, :) - exp_), [], 'all'), max(abs(lc(1:2, :) - exp_), [], 'all') < 1e-12 && all(isnan(lc(10, :)))};
xg = (1:12).';  xg(5) = NaN;  lg = encoding_lag_cols(xg, [0 0.4 0.8], dt, 10);          % a gap spoils only the windows that contain it
fin = isfinite(lg);
res(end + 1, :) = {'lag_cols: a NaN spoils only the windows that contain it (rows 1..8 of the first column are checked)', nnz(~fin(1:8, 1)), isequal(find(~fin(1:8, 1)).', [4 5]) && isequal(find(~fin(1:8, 2)).', [2 3]) && all(abs(lg(8, :) - [mean([8 9]) mean([10 11])]) < 1e-12)};
ec = encoding_event_cols(4, 12, [0 0.4 0.8], dt);
res(end + 1, :) = {'event_cols: kernel after an event at bin 4 (0-based)', nnz(ec), isequal(find(ec(:, 1)).', [5 6]) && isequal(find(ec(:, 2)).', [7 8])};
ok = all([res{:, 3}]);
fprintf('v4_encoding_check:\n');
for i = 1:size(res, 1)
    fprintf('  [%s] %-80s %+.4g\n', ternary(res{i, 3}, 'PASS', 'FAIL'), res{i, 1}, res{i, 2});
end
fprintf('  -> %s\n', ternary(ok, 'all pass', 'FAILED'));
end

function v = ternary(c, a, b)
if c; v = a; else; v = b; end
end

function C = encoding_lag_cols(x, edges_s, dt, ~)
C = v4_enc_cols('lag', x, edges_s, dt);
end

function C = encoding_event_cols(idx0, n, edges_s, dt)
C = v4_enc_cols('event', idx0, n, edges_s, dt);
end
