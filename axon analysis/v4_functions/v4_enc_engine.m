function R = v4_enc_engine(X, Y, epochs, subsets, F, P, keep, kkeep, base)
% V4_ENC_ENGINE  held-out ridge regression of many signals on many column subsets (MATLAB port of axon analysis/paper/encoding.py, Figure 6).
%   X        rows x p design (finite; the columns are standardised again on the training rows of every fit)
%   Y        rows x K signals (0 at unusable rows); the columns are fitted separately (own ridge penalty), all on the same folds
%   epochs   struct: epoch name -> logical rows x 1 (already restricted to usable rows).  R2 is scored separately in every epoch
%   subsets  struct: subset name -> column indices of X
%   F        folds from v4_enc_folds(use, dt, P)
%   keep     cell of subset names whose held-out predictions are returned (first kkeep signals);  base = name of the epoch that gives the resting baseline
%   R.(subset): r2 (epochs x K), sse, sst (epochs x K), alpha (outer folds x K), part (chunks x epochs x [sse sst n] of signal 1, for the bootstrap), pred (rows x kkeep)
%
%   R2 = 1 - SSE / SST over the held-out rows of an epoch; SST = squared deviation from the RESTING BASELINE (mean of the training rows of epoch `base`; the training mean
%   when it has fewer than P.enc_min_rows_base rows), so a response above rest counts as something to explain and a model that only knows the stimulus scores ~0 at rest.
%   The penalty of every signal is chosen on inner folds of the training data (the same scheme one level down).
if nargin < 7; keep = {}; end
if nargin < 8; kkeep = 1; end
if nargin < 9; base = ''; end
[nb, ~] = size(X);  K = size(Y, 2);
alphas = P.enc_alphas(:).';  nA = numel(alphas);
en = fieldnames(epochs);  nE = numel(en);
nOut = F.n_outer;  nCh = numel(F.alive);
[~, chi_all] = ismember(F.chunk, F.alive);                              % chunk number (1..nCh) of every row, 0 = unusable chunk
%% sufficient statistics of every row set: any column subset is then a small matrix problem
S = struct('tr', {cell(1, nOut)}, 'te', {cell(1, nOut)}, 'itr', {cell(1, nOut)}, 'ite', {cell(1, nOut)});
for f = 1:nOut
    o = F.outer{f};
    S.tr{f} = rowstats(X, Y, o.train);  S.te{f} = rowstats(X, Y, o.test);
    for g = 1:numel(o.inner)
        S.itr{f}{g} = rowstats(X, Y, o.inner(g).itr);  S.ite{f}{g} = rowstats(X, Y, o.inner(g).ite);
    end
end
R = struct();
names = fieldnames(subsets);
for si = 1:numel(names)
    nm = names{si};  J = subsets.(nm)(:).';
    sse = zeros(nE, K);  sst = zeros(nE, K);  part = zeros(nCh, nE, 3);  al_used = nan(nOut, K);
    do_keep = ismember(nm, keep);  pred = [];  if do_keep; pred = nan(nb, kkeep); end
    for f = 1:nOut
        o = F.outer{f};
        if ~any(o.test); continue; end
        %% penalty: summed held-out squared error over the inner folds
        err = zeros(nA, K);
        for g = 1:numel(o.inner)
            fit = enc_fit(J, S.itr{f}{g});
            for a = 1:nA
                [B, b0] = enc_coef(fit, alphas(a));
                err(a, :) = err(a, :) + enc_sse(J, S.ite{f}{g}, B, b0);
            end
        end
        [~, ia] = min(err, [], 1);  alk = alphas(ia);  al_used(f, :) = alk;
        fit = enc_fit(J, S.tr{f});  [B, b0] = enc_coef(fit, alk);
        rows = find(o.test);
        pr = X(rows, J) * B + b0;  res = Y(rows, :) - pr;
        ref = fit.my;
        if ~isempty(base) && isfield(epochs, base)
            rb = o.train & epochs.(base);
            if nnz(rb) >= P.enc_min_rows_base; ref = mean(Y(rb, :), 1); end
        end
        dev = Y(rows, :) - ref;
        ci = chi_all(rows);
        for e = 1:nE
            m = epochs.(en{e})(rows);
            if ~any(m); continue; end
            sse(e, :) = sse(e, :) + sum(res(m, :) .^ 2, 1);  sst(e, :) = sst(e, :) + sum(dev(m, :) .^ 2, 1);
            part(:, e, 1) = part(:, e, 1) + accumarray(ci(m), res(m, 1) .^ 2, [nCh 1]);
            part(:, e, 2) = part(:, e, 2) + accumarray(ci(m), dev(m, 1) .^ 2, [nCh 1]);
            part(:, e, 3) = part(:, e, 3) + accumarray(ci(m), 1, [nCh 1]);
        end
        if do_keep; pred(rows, :) = pr(:, 1:kkeep); end
    end
    R.(nm) = struct('r2', 1 - sse ./ sst, 'sse', sse, 'sst', sst, 'alpha', al_used, 'part', part, 'pred', pred);
end
end

function S = rowstats(X, Y, rows)
Xr = X(rows, :);  Yr = Y(rows, :);
S = struct('n', size(Xr, 1), 'sx', sum(Xr, 1).', 'G', Xr.' * Xr, 'sy', sum(Yr, 1), 'syy', sum(Yr .^ 2, 1), 'Xy', Xr.' * Yr);
end

function fit = enc_fit(J, S)
% eigendecomposition of the standardised Gram matrix of the columns J of one training set
n = S.n;  mx = S.sx(J) / n;  my = S.sy / n;
C = S.G(J, J) - n * (mx * mx.');
sd = sqrt(max(diag(C), 0) / n);  sd(sd < 1e-9) = 1;
Cn = C ./ (sd * sd.');
[V, W] = eig((Cn + Cn.') / 2);
fit = struct('n', n, 'mx', mx, 'my', my, 'sd', sd, 'w', max(diag(W), 0), 'V', V, 'Vc', V.' * ((S.Xy(J, :) - n * (mx * my)) ./ sd));
end

function [B, b0] = enc_coef(fit, alpha)
% ridge coefficients (original column units) for every signal; alpha: scalar or 1 x K
B = (fit.V * (fit.Vc ./ (fit.w + fit.n * alpha))) ./ fit.sd;
b0 = fit.my - fit.mx.' * B;
end

function sse = enc_sse(J, S, B, b0)
% squared error of the model (B, b0) on a row set, from its sufficient statistics
sse = S.syy - 2 * b0 .* S.sy - 2 * sum(S.Xy(J, :) .* B, 1) + S.n * b0 .^ 2 + 2 * b0 .* (S.sx(J).' * B) + sum((S.G(J, J) * B) .* B, 1);
end
