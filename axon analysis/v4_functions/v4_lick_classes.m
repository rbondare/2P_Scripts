function L = v4_lick_classes(D, G, T, P)
% V4_LICK_CLASSES  activity around the lick / trial classes (lick_classes.py): spontaneous wait lick, grey-break lick, hit (square onset and first lick),
%   miss (square onset).
%   L.(c).W [events x time] population 30 s high-passed, baseline P.lick_base subtracted, with behaviour and lick rate of the same events
%   L.(c).matched / late   movement-matched comparison (engine of cross_session/matched_behaviour.py): every event window is paired with P.lick_k windows of the
%     same session with the same pad motion, whisking, jaw, lick rate (and ball) in the window and the same pupil state before it; controls never touch
%     [-3, +12] s around a square onset (spont / grey: also [-3, +8] s around the class' own events).  matched = mean(event - its controls);
%     chance = the whole design circularly shifted; naive / reg / adj = unmatched difference, regression-adjusted, bias-corrected matched
%   (the behaviour-only surrogate benchmark of the Python run is not computed here)
n = v4_num();  dt = G.dt;  nb = G.nb;
L = struct();
if ~T.has_lick; return; end
hp = @(v) v - n.nsmooth(v, P.hp_s / dt);
x = hp(G.pop);
%% behaviour for matching: z-scored, then high-passed like the axon trace
beh = struct();
src = {'face', 'pad'; 'whisk', 'whisk'; 'jaw', 'jaw'; 'lick', 'lick'; 'loco', 'loco'; 'pupil', 'pupil'};
for i = 1:size(src, 1)
    if isfield(G.beh, src{i, 2}) && mean(isfinite(G.beh.(src{i, 2}))) > 0.3
        v = G.beh.(src{i, 2});
        beh.(src{i, 1}) = hp((v - mean(v, 'omitnan')) / std(v, 1, 'omitnan'));
    end
end
names = intersect({'face', 'whisk', 'jaw', 'lick', 'loco'}, fieldnames(beh).', 'stable');
blag = zeros(1, numel(names));
for i = 1:numel(names)                                   % lag of every behaviour to the axon (cross-correlation peak within +-4 s); jaw and lick: 0
    if ismember(names{i}, {'jaw', 'lick'}); continue; end
    full_ = xc_fft(x, beh.(names{i}));  ml = round(4 / dt);  lg = -ml:ml;
    [~, k] = max(abs(full_(mod(lg, nb) + 1)));  blag(i) = lg(k);
end
M = struct('nb', nb, 'dt', dt, 'names', {names}, 'blag', blag, 'has_pupil', isfield(beh, 'pupil'), 'cal', P.lick_cal, 'k', P.lick_k, 'n_null', P.licks_n_null);
M.beh = cell(1, numel(names));  for i = 1:numel(names); M.beh{i} = cumsums(beh.(names{i})); end
if M.has_pupil; M.pupil = cumsums(beh.pupil); end
M.y = cumsums(x);
sq = floor((T.on - G.e0) / dt);  sq = sq(sq >= 0 & sq < nb);            % 0-based bins

classes = {'spont', 'grey', 'hit_on', 'hit_lick', 'miss_on'};
tau = P.lick_win(1):dt:P.lick_win(2) + 1e-9;  ks = round(tau / dt);
bm = tau >= P.lick_base(1) - 1e-6 & tau <= P.lick_base(2) + 1e-6;
pad_lr = n.nsmooth(G.beh.lick, 1 / dt);
for ic = 1:numel(classes)
    c = classes{ic};
    bins = floor((T.ev.(c) - G.e0) / dt);  bins = bins(bins >= 0 & bins < nb);          % 0-based
    raw = bins(bins >= 50 & bins < nb - 80);
    S = struct('n', numel(raw), 't', G.e0 + (raw + 0.5) * dt, 'tau', tau);
    W = n.take(x, raw + 1, ks);
    S.W = W - mean(W(:, bm), 2, 'omitnan');
    S.bleb_W = [];                                       % control blebs at the same events
    if isfield(G, 'bleb') && ~isempty(G.bleb)
        V = n.take(hp(G.bleb.pop), raw + 1, ks);  S.bleb_W = V - mean(V(:, bm), 2, 'omitnan');
    end
    S.roi = nan(D.nROI, numel(ks));
    for r = 1:D.nROI
        V = n.take(G.dff(r, :), raw + 1, ks);  V = V - mean(V(:, bm), 2, 'omitnan');  S.roi(r, :) = mean(V, 1, 'omitnan');
    end
    S.beh = struct();
    for bname = {'pad', 'jaw', 'whisk', 'pupil', 'loco'}
        if isfield(G.beh, bname{1})
            V = n.take(n.zs(G.beh.(bname{1})), raw + 1, ks);  S.beh.(bname{1}) = V - mean(V(:, bm), 2, 'omitnan');
        end
    end
    S.lick_rate = n.take(pad_lr, raw + 1, ks);
    %% matched
    S.matched = [];  S.late = [];
    if numel(bins) >= P.match_min && P.run_matched
        block = {sq, 3, 12};
        if any(strcmp(c, {'spont', 'grey'})); block(end + 1, :) = {bins, 3, 8}; end
        S.matched = contrast(M, bins, P.lick_resp, block, 100 + ic);
        if any(strcmp(c, {'hit_on', 'hit_lick', 'miss_on'})); S.late = contrast(M, bins, P.lick_late, block, 200 + ic); end
    end
    L.(c) = S;
end
%% printout
fprintf('\nLick classes, response %g..%g s (30 s high-passed dF/F of the population, baseline %g..%g s); matched = event minus movement-matched windows\n', P.lick_resp, P.lick_base);
rm = tau >= P.lick_resp(1) & tau <= P.lick_resp(2);
for ic = 1:numel(classes)
    c = classes{ic};  S = L.(c);
    m = S.matched;  mt = 'too few events';
    if ~isempty(m) && isfinite(m.matched); mt = sprintf('matched %+.3f (chance %+.3f, p %.3f; %d of %d matched)', m.matched, m.chance, m.p, m.n_matched, m.n_focal); end
    fprintf('  %-9s n %4d | raw %+.3f | %s\n', c, S.n, mean(mean(S.W(:, rm), 2, 'omitnan'), 'omitnan'), mt);
end
end

function R = contrast(M, focal, spec, block, seed)
% one event class against the controls, with the shifted-design chance level
n = v4_num();  nb = M.nb;  dt = M.dt;
a = round(spec(1) / dt);  b = round(spec(2) / dt);
idx = (0:nb - 1).';
F = zeros(nb, numel(M.names) + M.has_pupil);
for i = 1:numel(M.names); F(:, i) = wstat(M.beh{i}, idx + a + M.blag(i), idx + b + M.blag(i)); end
if M.has_pupil; F(:, end) = wstat(M.pupil, idx + a - round(5 / dt), idx + a - round(1 / dt)); end      % pupil state before the window
y = wstat(M.y, idx + a, idx + b);
ok = all(isfinite(F), 2) & isfinite(y);
step = max(1, round(1 / dt));
Fv = F(ok, :);  Fv = Fv(1:step:end, :);
q = struct('F', F, 'y', y, 'ok', ok, 'mu', mean(Fv, 1), 'sd', std(Fv, 1, 1) + 1e-9, 'cand', (0:step:nb - 1).', 'a', a, 'b', b);
Z = (Fv - q.mu) ./ q.sd;  q.C = cov(Z) + 1e-3 * eye(size(Z, 2));
R = struct('n_events', numel(focal), 'n_focal', 0, 'n_matched', 0, 'matched', NaN, 'naive', NaN, 'reg', NaN, 'adj', NaN, 'chance', NaN, 'p', NaN);
obs = one(M, q, focal, block, 0, n);
if isempty(obs); return; end
for f = fieldnames(obs).'; R.(f{1}) = obs.(f{1}); end
if ~isfinite(obs.matched); return; end
rs = RandStream('mt19937ar', 'Seed', seed);
s0 = round(60 / dt);
sh = randi(rs, [s0, nb - s0 - 1], M.n_null, 1);
nul = nan(M.n_null, 1);
for j = 1:M.n_null
    e = one(M, q, focal, block, sh(j), n);
    if ~isempty(e); nul(j) = e.matched; end
end
nul = nul(isfinite(nul));
if numel(nul) >= 20
    R.chance = mean(nul);
    R.p = (1 + sum(abs(nul - R.chance) >= abs(R.matched - R.chance))) / (1 + numel(nul));
end
end

function e = one(M, q, focal, block, shift, n)
nb = M.nb;  dt = M.dt;
blocked = false(nb, 1);
for bi = 1:size(block, 1)
    ev = mod(block{bi, 1} + shift, nb);
    g0 = round(block{bi, 2} / dt);  g1 = round(block{bi, 3} / dt);
    for x = ev(:).'
        lo = min(max(x - g0 - q.b + 1, 0), nb);  hi = min(max(x + g1 - q.a, 0), nb);
        blocked(lo + 1:hi) = true;
    end
end
fa = mod(focal + shift, nb);  fa = fa(q.ok(fa + 1));
pool = q.cand(q.ok(q.cand + 1) & ~blocked(q.cand + 1));
e = [];
if numel(fa) < 3 || numel(pool) < 10; return; end
Zf = (q.F(fa + 1, :) - q.mu) ./ q.sd;  Zr = (q.F(pool + 1, :) - q.mu) ./ q.sd;
yf = q.y(fa + 1);  yr = q.y(pool + 1);
ym = mean(yr);  beta = (Zr.' * Zr + 0.01 * numel(yr) * eye(size(Zr, 2))) \ (Zr.' * (yr - ym));
Mt = n.match(Zf, Zr, M.cal, M.k, q.C);
has = ~cellfun(@isempty, Mt);  nm = sum(has);
e = struct('n_focal', numel(fa), 'n_matched', nm, 'naive', mean(yf) - mean(yr), 'reg', mean(yf - (Zf * beta + ym)), 'matched', NaN, 'adj', NaN);
if nm < 3; return; end
i = find(has);
yref = cellfun(@(j) mean(yr(j)), Mt(has));
zref = cell2mat(cellfun(@(j) mean(Zr(j, :), 1), Mt(has), 'UniformOutput', false));
d = yf(i) - yref(:);
e.matched = mean(d);  e.adj = mean(d - (Zf(i, :) - zref) * beta);
end

function c = cumsums(v)
v = v(:);  ok = isfinite(v);  v(~ok) = 0;
c = struct('s', [0; cumsum(v)], 'c', [0; cumsum(double(ok))]);
end

function m = wstat(c, i1, i2)
% mean over bins [i1, i2) (0-based) from cumulative sums, NaN when less than 80 % finite
N = numel(c.s) - 1;
good = i1 >= 0 & i2 <= N & i2 > i1;
p1 = min(max(i1, 0), N);  p2 = min(max(i2, 0), N);
cnt = c.c(p2 + 1) - c.c(p1 + 1);
good = good & cnt >= 0.8 * max(i2 - i1, 1);
m = (c.s(p2 + 1) - c.s(p1 + 1)) ./ cnt;
m(~good) = NaN;
end

function full_ = xc_fft(x, y)
% circular cross-correlation r(lag) of x(t) with y(t + lag), as xs_common.xcorr_fft
x = x(:);  y = y(:);  ok = isfinite(x) & isfinite(y);
x(~ok) = NaN;  y(~ok) = NaN;
full_ = real(ifft(conj(fft(zfill(x))) .* fft(zfill(y)))) / max(sum(ok), 1);
end

function z = zfill(v)
z = (v - mean(v, 'omitnan')) / std(v, 1, 'omitnan');
z(~isfinite(z)) = 0;
end
