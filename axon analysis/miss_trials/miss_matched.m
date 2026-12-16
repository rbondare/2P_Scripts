% miss_matched: behaviour-matched test of the miss-trial axon response, with a ladder of feature sets (lick only, whisk only, whisk + lick, + pupil state, everything).
% Engine = v4_lick_classes.m (cross_session/matched_behaviour.py): every miss square onset is paired with P.lick_k windows of the SAME session whose behaviour is the same
% in the response window (z-scored, 30 s high-passed, each behaviour shifted by its own lag to the axon) and, where chosen, the same pupil state 5-1 s before it;
% controls never touch [-3, +12] s around ANY square onset; a pair is allowed only if EVERY feature is within P.lick_cal SD.  Outcome = 30 s high-passed population
% dF/F averaged over the response window 0-3 s.  matched = mean(event - mean of its controls); chance = the whole design (events + blocked windows) circularly shifted.
% Differences to v4_lick_classes: the feature set is selectable, the observed pairs are kept (aligned traces), the chance runs also keep the naive estimate, balance table.
repo = 'C:\Users\rbondarenko\projects\2P_Scripts';
addpath(fullfile(repo, 'axon analysis', 'v4_functions'), repo, fullfile(repo, 'analysis_functions'), fullfile(repo, 'axon analysis'));
adir = fullfile(repo, 'axon analysis', 'plots', 'miss_trials');
P = v4_defaults();
P.blebs = 'off';  P.run_matched = false;  P.n_rel = 0;  P.save_figs = false;
P.dff_source = 'best';  P.roi_set = 'signal';  P.reward_rule = 'after_first_lick';
P.lick_resp = [0 3];
N_NULL = 300;
if ~exist('mode', 'var') || isempty(mode); mode = 'level'; end            % 'level': 30 s high-passed axon level in 0-3 s (v4_lick_classes) | 'change': minus the level in -3..-0.5 s, pre-window behaviour matched as well
out_file = iff_(strcmp(mode, 'level'), 'miss_matched.mat', 'miss_matched_change.mat');
sessions = {'AnimalRB24_261105_1423', 'AnimalRB24_261105_1520', 'AnimalRB24_261104_1540', 'AnimalRB24_261106_1317', 'AnimalRB24_261109_1506', ...
            'AnimalRB24_261111_1452', 'AnimalRB24_261111_1626', 'AnimalRB23_261112_1746'};
if exist('only', 'var') && ~isempty(only); sessions = only; end
if exist('strict', 'var') && strict; out_file = strrep(out_file, '.mat', '_strict.mat'); end
sets = struct('name', {'lick', 'whisk', 'whisk+lick', 'whisk+lick+pupil', 'all'}, ...
              'beh', {{'lick'}, {'whisk'}, {'whisk', 'lick'}, {'whisk', 'lick'}, {'face', 'whisk', 'jaw', 'lick', 'loco'}}, 'pupil', {false, false, false, true, true});
n = v4_num();
OUT = struct();
if exist('only', 'var') && ~isempty(only) && isfile(fullfile(adir, out_file)); L_ = load(fullfile(adir, out_file), 'OUT'); OUT = L_.OUT; end
for si = 1:numel(sessions)
    session = sessions{si};  key = matlab.lang.makeValidName(session);
    fprintf('\n=================== %s ===================\n', session);
    try
        t0 = tic;
        D = v4_load(session, P);  T = v4_task(D, P);  G = v4_signals(D, P);  G = v4_lick_signals(D, G, T, P);
        G = miss_fix_padded(D, G, P);
        dt = G.dt;  nb = G.nb;
        hp = @(v) v - n.nsmooth(v, P.hp_s / dt);
        x = hp(G.pop);
        beh = struct();
        src = {'face', 'pad'; 'whisk', 'whisk'; 'jaw', 'jaw'; 'lick', 'lick'; 'loco', 'loco'; 'pupil', 'pupil'};
        for i = 1:size(src, 1)
            if isfield(G.beh, src{i, 2}) && mean(isfinite(G.beh.(src{i, 2}))) > 0.3
                v = G.beh.(src{i, 2});  beh.(src{i, 1}) = hp((v - mean(v, 'omitnan')) / std(v, 1, 'omitnan'));
            end
        end
        names = intersect({'face', 'whisk', 'jaw', 'lick', 'loco'}, fieldnames(beh).', 'stable');
        blag = zeros(1, numel(names));
        for i = 1:numel(names)
            if ismember(names{i}, {'jaw', 'lick'}); continue; end
            full_ = xc_fft(x, beh.(names{i}));  ml = round(4 / dt);  lg = -ml:ml;
            [~, k] = max(abs(full_(mod(lg, nb) + 1)));  blag(i) = lg(k);
        end
        M = struct('nb', nb, 'dt', dt, 'names', {names}, 'blag', blag, 'has_pupil', isfield(beh, 'pupil'), 'cal', P.lick_cal, 'k', P.lick_k);
        M.beh = cell(1, numel(names));  for i = 1:numel(names); M.beh{i} = cumsums(beh.(names{i})); end
        if M.has_pupil; M.pupil = cumsums(beh.pupil); end
        M.y = cumsums(x);
        sq = floor((T.on - G.e0) / dt);  sq = sq(sq >= 0 & sq < nb);
        hit = isfinite(T.first_lick);
        classes = struct('miss', T.on(~hit), 'hit', T.on(hit));
        if exist('strict', 'var') && strict                    % strict miss: no lick at all 0..3 s after the square onset (as miss_scan's nolick03)
            nolick = true(T.n, 1);
            for t = 1:T.n
                rel = T.lick_t(T.lick_tr == t) - T.on(t);  nolick(t) = ~any(rel >= 0 & rel <= 3);
            end
            classes = struct('miss', T.on(nolick), 'hit', T.on(hit));
        end
        block = {sq, 3, 12};
        S = struct('names', {names}, 'blag', blag, 'n_trials', T.n, 'short', D.short);
        cls = {'miss', 'hit'};  if strcmp(mode, 'change') || (exist('strict', 'var') && strict); cls = {'miss'}; end   % hits do not depend on `strict`
        for cl = cls
            bins = floor((classes.(cl{1}) - G.e0) / dt);  bins = bins(bins >= 0 & bins < nb);
            raw = bins(bins >= 50 & bins < nb - 80);
            for si2 = 1:numel(sets)
                st = sets(si2);
                if st.pupil && ~M.has_pupil; continue; end
                R = contrast(M, raw, P.lick_resp, block, 100 + si2, st, N_NULL, n, mode);
                fld = matlab.lang.makeValidName(st.name);
                S.(cl{1}).(fld) = R;
                fprintf('  %-4s %-17s events %3d, matched %3d | naive %+.3f | matched %+.3f (chance %+.3f, 95%% [%+.3f %+.3f], p %.3f) | adj %+.3f\n', cl{1}, st.name, R.n_focal, R.n_matched, R.naive, R.matched, R.chance, R.null_lo, R.null_hi, R.p, R.adj);
            end
        end
        %% aligned traces for the observed pairs of the whisk+lick set (miss)
        tau = -5:dt:12 + 1e-9;  ks = round(tau / dt);
        TR = struct('tau', tau);
        R = S.miss.whisk_lick;
        trc = struct();
        if strcmp(mode, 'change'); trc = struct(); end
        trc.axon = x;  for nm = fieldnames(beh).'; trc.(nm{1}) = beh.(nm{1}); end
        if strcmp(mode, 'level'); trcn = fieldnames(trc).'; else; trcn = {}; end
        for nm = trcn
            Wf = n.take(trc.(nm{1}), R.pairs.fa + 1, ks);
            Wc = nan(size(Wf));
            for i = 1:size(Wf, 1)
                j = R.pairs.ctrl{i};  if isempty(j); continue; end
                Wc(i, :) = mean(n.take(trc.(nm{1}), R.pairs.pool(j) + 1, ks), 1, 'omitnan');
            end
            TR.(nm{1}) = struct('event', Wf, 'ctrl', Wc, 'matched', R.pairs.has);
        end
        S.traces = TR;
        S.secs = toc(t0);
        OUT.(key) = S;
        fprintf('%s done in %.0f s\n', session, toc(t0));
        save(fullfile(adir, out_file), 'OUT', '-v7.3');
    catch ME
        fprintf(2, 'FAILED %s: %s\n', session, getReport(ME));
        OUT.(key) = struct('error', ME.message);
    end
end
save(fullfile(adir, out_file), 'OUT', '-v7.3');
fprintf('\nALL DONE\n');

%% ------------------------------------------------------------------------------------------------------------------------------------------------------------------
function R = contrast(M, focal, spec, block, seed, st, n_null, n, mode)
nb = M.nb;  dt = M.dt;
a = round(spec(1) / dt);  b = round(spec(2) / dt);
idx = (0:nb - 1).';
F = zeros(nb, numel(M.names) + M.has_pupil);                       % every behaviour (balance is reported for all), the set picks its columns
for i = 1:numel(M.names); F(:, i) = wstat(M.beh{i}, idx + a + M.blag(i), idx + b + M.blag(i)); end
if M.has_pupil; F(:, end) = wstat(M.pupil, idx + a - round(5 / dt), idx + a - round(1 / dt)); end
y = wstat(M.y, idx + a, idx + b);
cols = find(ismember(M.names, st.beh));
if st.pupil && M.has_pupil; cols(end + 1) = size(F, 2); end %#ok<AGROW>
featn = [M.names, repmat({'pupil'}, 1, M.has_pupil)];
if strcmp(mode, 'change')
    p0 = round(-3 / dt);  p1 = round(-0.5 / dt);                    % baseline of the response (as the figure): outcome = window - baseline, and the baseline behaviour is matched too
    y = y - wstat(M.y, idx + p0, idx + p1);
    Fp = zeros(nb, numel(M.names));
    for i = 1:numel(M.names); Fp(:, i) = wstat(M.beh{i}, idx + p0 + M.blag(i), idx + p1 + M.blag(i)); end
    cols = [cols, size(F, 2) + find(ismember(M.names, st.beh))];
    F = [F, Fp];  featn = [featn, strcat(M.names, '_pre')];
end
ok = all(isfinite(F), 2) & isfinite(y);
step = max(1, round(1 / dt));
Fv = F(ok, :);  Fv = Fv(1:step:end, :);
q = struct('F', F, 'y', y, 'ok', ok, 'mu', mean(Fv, 1), 'sd', std(Fv, 1, 1) + 1e-9, 'cand', (0:step:nb - 1).', 'a', a, 'b', b, 'cols', cols);
Z = (Fv - q.mu) ./ q.sd;  q.C = cov(Z(:, cols)) + 1e-3 * eye(numel(cols));
R = struct('n_events', numel(focal), 'n_focal', 0, 'n_matched', 0, 'matched', NaN, 'naive', NaN, 'reg', NaN, 'adj', NaN, 'chance', NaN, 'p', NaN, 'null_lo', NaN, 'null_hi', NaN, ...
    'null_matched', [], 'null_naive', [], 'y_event', NaN, 'y_ctrl', NaN, 'smd_before', [], 'smd_after', [], 'feat', {featn}, 'pairs', []);
obs = one(M, q, focal, block, 0, n, true);
if isempty(obs); return; end
for f = fieldnames(obs).'; R.(f{1}) = obs.(f{1}); end
if ~isfinite(obs.matched); return; end
rs = RandStream('mt19937ar', 'Seed', seed);
s0 = round(60 / dt);
sh = randi(rs, [s0, nb - s0 - 1], n_null, 1);
nm = nan(n_null, 1);  nn = nm;
for j = 1:n_null
    e = one(M, q, focal, block, sh(j), n, false);
    if ~isempty(e); nm(j) = e.matched;  nn(j) = e.naive; end
end
ok2 = isfinite(nm);  R.null_matched = nm(ok2);  R.null_naive = nn(ok2);
if sum(ok2) >= 20
    R.chance = mean(nm(ok2));
    R.p = (1 + sum(abs(nm(ok2) - R.chance) >= abs(R.matched - R.chance))) / (1 + sum(ok2));
    R.null_lo = prctile(nm(ok2), 2.5);  R.null_hi = prctile(nm(ok2), 97.5);
end
end

function e = one(M, q, focal, block, shift, n, keep)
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
Zfs = Zf(:, q.cols);  Zrs = Zr(:, q.cols);
ym = mean(yr);  beta = (Zrs.' * Zrs + 0.01 * numel(yr) * eye(size(Zrs, 2))) \ (Zrs.' * (yr - ym));
Mt = n.match(Zfs, Zrs, M.cal, M.k, q.C);
has = ~cellfun(@isempty, Mt);  nm = sum(has);
e = struct('n_focal', numel(fa), 'n_pool', numel(pool), 'n_matched', nm, 'naive', mean(yf) - mean(yr), 'reg', mean(yf - (Zfs * beta + ym)), 'matched', NaN, 'adj', NaN);
if nm < 3; return; end
i = find(has);
yref = cellfun(@(j) mean(yr(j)), Mt(has));
zref = cell2mat(cellfun(@(j) mean(Zrs(j, :), 1), Mt(has), 'UniformOutput', false));
d = yf(i) - yref(:);
e.matched = mean(d);  e.adj = mean(d - (Zfs(i, :) - zref) * beta);
if keep
    e.y_event = mean(yf(i));  e.y_ctrl = mean(yref);
    e.smd_before = mean(Zf, 1) - mean(Zr, 1);
    zall = cell2mat(cellfun(@(j) mean(Zr(j, :), 1), Mt(has), 'UniformOutput', false));
    e.smd_after = mean(Zf(i, :), 1) - mean(zall, 1);
    e.pairs = struct('fa', fa, 'pool', pool, 'ctrl', {Mt}, 'has', has, 'd', d);
end
end

function c = cumsums(v)
v = v(:);  ok = isfinite(v);  v(~ok) = 0;
c = struct('s', [0; cumsum(v)], 'c', [0; cumsum(double(ok))]);
end

function m = wstat(c, i1, i2)
N = numel(c.s) - 1;
good = i1 >= 0 & i2 <= N & i2 > i1;
p1 = min(max(i1, 0), N);  p2 = min(max(i2, 0), N);
cnt = c.c(p2 + 1) - c.c(p1 + 1);
good = good & cnt >= 0.8 * max(i2 - i1, 1);
m = (c.s(p2 + 1) - c.s(p1 + 1)) ./ cnt;
m(~good) = NaN;
end

function full_ = xc_fft(x, y)
x = x(:);  y = y(:);  ok = isfinite(x) & isfinite(y);
x(~ok) = NaN;  y(~ok) = NaN;
full_ = real(ifft(conj(fft(zfill(x))) .* fft(zfill(y)))) / max(sum(ok), 1);
end

function z = zfill(v)
z = (v - mean(v, 'omitnan')) / std(v, 1, 'omitnan');
z(~isfinite(z)) = 0;
end

function v = iff_(c, a, b)
if c; v = a; else; v = b; end
end
