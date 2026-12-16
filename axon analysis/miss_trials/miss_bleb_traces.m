% miss_bleb_traces: control blebs and UNBINNED (frame-rate) traces for the strict-miss figure -> plots/miss_trials/miss_bleb_strict.mat
%   strict miss = no lick at all 0..3 s after the square onset.  Blebs: your picks for 11-05 14:23 / 15:20; 11-04 15:40 has none, so the automatic
%   proposals are used (P.blebs = 'proposed', NOT checked by you).  Blebs are processed exactly like the axon ROIs (v4_dff, 30 s high-pass).
%   Traces: nearest imaging / camera frame, no binning and no smoothing filter (licking: counts in 0.1 s bins).  The only smoothing left upstream is the
%   60 ms Gaussian inside the whisking index.  Needs miss_matched_strict.mat (matched pairs) and, for 11-04, the extracted bleb cache.
repo = 'C:\Users\rbondarenko\projects\2P_Scripts';
addpath(fullfile(repo, 'axon analysis', 'v4_functions'), repo, fullfile(repo, 'analysis_functions'), fullfile(repo, 'axon analysis'));
adir = fullfile(repo, 'axon analysis', 'plots', 'miss_trials');
P = v4_defaults();
P.run_matched = false;  P.n_rel = 0;  P.save_figs = false;  P.dff_source = 'best';  P.roi_set = 'signal';  P.reward_rule = 'after_first_lick';
P.stim_win.square = [-5 12];  P.stim_base.square = [-3 -0.5];  P.stim_resp.square = [0 3];  P.lick_resp = [0 3];
M = load(fullfile(adir, 'miss_matched_strict.mat'), 'OUT');  OUT = M.OUT;
sessions = {'AnimalRB24_261104_1540', 'AnimalRB24_261105_1423', 'AnimalRB24_261105_1520'};
source = {'proposed', 'picked', 'picked'};
if exist('only', 'var') && ~isempty(only); k_ = ismember(sessions, only); sessions = sessions(k_); source = source(k_); end
n = v4_num();
tau = (-5:1 / 30:12).';  ltau = (-4.95:0.1:11.95).';
E = struct('tau', tau, 'ltau', ltau);
for s = 1:numel(sessions)
    session = sessions{s};  key = matlab.lang.makeValidName(session);
    fprintf('\n=================== %s (%s blebs) ===================\n', session, source{s});
    Q = P;  Q.blebs = source{s};
    D = v4_load(session, Q);  T = v4_task(D, Q);  G = v4_signals(D, Q);  G = v4_lick_signals(D, G, T, Q);  G = v4_blebs(D, G, Q);
    assert(~isempty(G.bleb), 'no blebs for %s', session);
    dt = G.dt;  tca = double(D.tca(:));
    hit = isfinite(T.first_lick);  hit = hit(:);
    nolick = true(T.n, 1);
    for t = 1:T.n
        rel = T.lick_t(T.lick_tr == t) - T.on(t);  nolick(t) = ~any(rel >= 0 & rel <= 3);
    end
    on = double(T.on(:));

    %% native traces (frames): axons and blebs, each unit minus its own 30 s Gaussian baseline (as v4_stim)
    X = v4_stim_traces(D, G, P);
    Gb = struct('t', G.t, 'dt', G.dt, 'dff', G.bleb.dff, 'dffn', G.bleb.dffn);  Db = D;  Db.nROI = G.bleb.n;
    Xb = v4_stim_traces(Db, Gb, P);
    ax = mean(X(G.sel, :), 1, 'omitnan').';  bl = mean(Xb, 1, 'omitnan').';
    %% whisking on camera frames, in session-z units of the grid trace; slow baseline from the grid for the matched panel
    tc = double(D.X.tcam(:));  w = double(D.X.WhiskIndex(:));  w = log(max(w, 1e-6));  w(~isfinite(double(D.X.WhiskIndex(:)))) = NaN;
    mu = mean(G.beh.whisk, 'omitnan');  sd = std(G.beh.whisk, 1, 'omitnan');  w = (w - mu) / sd;
    ok = isfinite(w) & isfinite(tc);  tcw = tc(ok);  w = w(ok);  [tcw, iu] = unique(tcw);  w = w(iu);
    near_w = @(tq) gapnan(interp1(tcw, w, tq, 'nearest', NaN), interp1(tcw, tcw, tq, 'nearest', NaN), tq, P.max_interp_s);
    wz = (G.beh.whisk - mu) / sd;  wslow = n.nsmooth(wz, P.hp_s / dt);
    lm = mean(G.beh.lick, 'omitnan');  ls = std(G.beh.lick, 1, 'omitnan');  lz = (G.beh.lick - lm) / ls;  lslow = n.nsmooth(lz, P.hp_s / dt);
    slow_at = @(v, tq) interp1(G.t(:), v(:), tq, 'linear', NaN);
    near_a = @(v, tq) interp1(tca, v, tq, 'nearest', NaN);
    lick_at = @(t0) (reshape(histcounts(T.lick_t - t0, [ltau - 0.05; ltau(end) + 0.05]), [], 1) / 0.1 - lm) / ls;

    %% a: hit and strict miss, baseline -3..-0.5 s subtracted per trial, mean over trials
    bm = tau >= -3 & tau < -0.5;  lbm = ltau >= -3 & ltau < -0.5;
    grp = {'miss', nolick; 'hit', hit};
    for g = 1:2
        tr = find(grp{g, 2});  A = nan(numel(tau), numel(tr));  B = A;  W = A;  Lk = nan(numel(ltau), numel(tr));
        for i = 1:numel(tr)
            tq = on(tr(i)) + tau;
            A(:, i) = near_a(ax, tq);  B(:, i) = near_a(bl, tq);  W(:, i) = near_w(tq);  Lk(:, i) = lick_at(on(tr(i)));
        end
        base = @(V, m) V - mean(V(m, :), 1, 'omitnan');
        E.(['a_axon_' grp{g, 1}])(:, s) = mean(base(A, bm), 2, 'omitnan');
        E.(['a_bleb_' grp{g, 1}])(:, s) = mean(base(B, bm), 2, 'omitnan');
        E.(['a_whisk_' grp{g, 1}])(:, s) = mean(base(W, bm), 2, 'omitnan');
        E.(['a_lick_' grp{g, 1}])(:, s) = mean(base(Lk, lbm), 2, 'omitnan');
        E.(['a_n_' grp{g, 1}])(s) = numel(tr);
    end

    %% c: the matched pairs of miss_matched_strict (whisking + licking), at frame rate, levels (not baseline-subtracted)
    pr = OUT.(key).miss.whisk_lick.pairs;  bins = floor((on(nolick) - G.e0) / dt);  on_m = on(nolick);
    ev = find(pr.has);  na = nan(numel(tau), numel(ev));
    C = struct('axon', {na, na}, 'bleb', {na, na}, 'whisk', {na, na}, 'lick', {nan(numel(ltau), numel(ev)), nan(numel(ltau), numel(ev))});
    yb = n.nsmooth(G.bleb.pop, P.hp_s / dt);  yb = G.bleb.pop - yb;  nb = G.nb;
    lvl = @(b) mean(yb(max(b + 1, 1):min(b + round(3 / dt), nb)), 'omitnan');
    d_bleb = nan(numel(ev), 1);
    for i = 1:numel(ev)
        k = ev(i);  j = find(bins == pr.fa(k), 1);  assert(~isempty(j), 'event bin without an onset');
        off = on_m(j) - (G.e0 + pr.fa(k) * dt);
        times = {on_m(j), G.e0 + pr.pool(pr.ctrl{k}) * dt + off};
        for c = 1:2
            tt = times{c};  Aa = nan(numel(tau), numel(tt));  Bb = Aa;  Ww = Aa;  Ll = nan(numel(ltau), numel(tt));
            for u = 1:numel(tt)
                tq = tt(u) + tau;
                Aa(:, u) = near_a(ax, tq);  Bb(:, u) = near_a(bl, tq);
                Ww(:, u) = near_w(tq) - slow_at(wslow, tq);  Ll(:, u) = lick_at(tt(u)) - slow_at(lslow, tt(u) + ltau);
            end
            C(c).axon(:, i) = mean(Aa, 2, 'omitnan');  C(c).bleb(:, i) = mean(Bb, 2, 'omitnan');
            C(c).whisk(:, i) = mean(Ww, 2, 'omitnan');  C(c).lick(:, i) = mean(Ll, 2, 'omitnan');
        end
        d_bleb(i) = lvl(pr.fa(k)) - mean(arrayfun(lvl, pr.pool(pr.ctrl{k})));
    end
    for f = {'axon', 'bleb', 'whisk', 'lick'}
        E.(['c_' f{1} '_event'])(:, s) = mean(C(1).(f{1}), 2, 'omitnan');
        E.(['c_' f{1} '_ctrl'])(:, s) = mean(C(2).(f{1}), 2, 'omitnan');
    end
    E.f_bleb_matched(s) = mean(d_bleb, 'omitnan');

    %% f: is the dip in the blebs?  same statistics for strict misses, per unit, and after regressing the blebs out of the axons
    on_key = repmat("square", T.n, 1);  spans = [T.sub_t0, T.sub_t1];  D.X.on_t = T.on;
    R = v4_stim(D, G, P, T.on(nolick), on_key(nolick), T.sub(nolick), spans);  S = R.square;
    E.f_axon(s) = S.null.obs;  E.f_axon_p(s) = S.null.p;  E.f_bleb(s) = S.null_bleb.obs;  E.f_bleb_p(s) = S.null_bleb.p;
    E.f_bleb_lo(s) = S.null_bleb.band(1);  E.f_bleb_hi(s) = S.null_bleb.band(2);  E.f_axon_lo(s) = S.null.band(1);  E.f_axon_hi(s) = S.null.band(2);
    units = mean(S.amp(G.sel, :), 2, 'omitnan');  E.f_units_axon{s} = units(:);
    bu = nan(size(Xb, 1), 1);  rm = tau >= 0 & tau <= 3;
    for u = 1:size(Xb, 1)
        V = nan(numel(tau), sum(nolick));  o = on(nolick);
        for i = 1:numel(o); V(:, i) = near_a(Xb(u, :).', o(i) + tau); end
        bu(u) = mean(mean(V(rm, :), 1, 'omitnan') - mean(V(bm, :), 1, 'omitnan'), 'omitnan');
    end
    E.f_units_bleb{s} = bu;
    % regression: axon population (grid, 30 s high-passed) on the first 5 principal components of the blebs, fitted away from all squares
    Ph = G.pop - n.nsmooth(G.pop, P.hp_s / dt);  Bg = G.bleb.dff - n.nsmooth(G.bleb.dff, P.hp_s / dt);
    good = all(isfinite(Bg), 1) & isfinite(Ph);
    Z = (Bg - mean(Bg(:, good), 2)) ./ (std(Bg(:, good), 1, 2) + 1e-9);  Z(:, ~good) = 0;
    away = good;
    for t = 1:T.n; away(G.t >= on(t) - 3 & G.t <= on(t) + 12) = false; end
    [U, ~, ~] = svd(Z(:, away), 'econ');  nc = min(5, size(U, 2));
    Pc = [ones(1, G.nb); U(:, 1:nc).' * Z];
    beta = Ph(away) / Pc(:, away);  res = Ph - beta * Pc;  res(~good) = NaN;
    G2 = G;  G2.pop = res;
    R2 = v4_stim(D, G2, P, T.on(nolick), on_key(nolick), T.sub(nolick), spans);
    E.f_axon_res(s) = R2.square.null.obs;  E.f_axon_res_p(s) = R2.square.null.p;
    E.f_r2(s) = 1 - var(Ph(away) - beta * Pc(:, away), 1) / var(Ph(away), 1);
    E.f_n_bleb(s) = G.bleb.n;  E.f_n_axon(s) = numel(G.sel);  E.f_source{s} = source{s};  E.f_n_miss(s) = sum(nolick);
    E.f_bleb_bright(s) = G.bleb.bright;  E.f_fs(s) = D.fs;  E.f_nc(s) = nc;
    E.f_sd_bleb(s) = median(std(Bg(:, good), 1, 2));
    Ag = G.dff(G.sel, :) - n.nsmooth(G.dff(G.sel, :), P.hp_s / dt);  E.f_sd_axon(s) = median(std(Ag(:, good), 1, 2));
    fprintf(['strict misses %d | axons %+.3f (p %.3f) | %d blebs %+.3f (p %.3f, chance [%+.3f %+.3f]) | axons after bleb regression %+.3f (p %.3f, R2 %.2f)\n' ...
        '  single blebs: %d of %d below 0, range [%+.3f %+.3f] | single axon ROIs: %d of %d below 0, median %+.3f | matched blebs %+.3f | SD bleb %.3f axon %.3f | bright x%.1f, fs %.1f\n'], ...
        sum(nolick), E.f_axon(s), E.f_axon_p(s), G.bleb.n, E.f_bleb(s), E.f_bleb_p(s), E.f_bleb_lo(s), E.f_bleb_hi(s), E.f_axon_res(s), E.f_axon_res_p(s), E.f_r2(s), ...
        sum(bu < 0), numel(bu), min(bu), max(bu), sum(units < 0), numel(units), median(units), E.f_bleb_matched(s), E.f_sd_bleb(s), E.f_sd_axon(s), G.bleb.bright, D.fs);
end
E.sessions = sessions;
if ~(exist('only', 'var') && ~isempty(only))
    save(fullfile(adir, 'miss_bleb_strict.mat'), '-struct', 'E', '-v7');
    fprintf('saved miss_bleb_strict.mat\n');
end

function v = gapnan(v, t_near, tq, maxgap)
v(abs(t_near - tq) > maxgap) = NaN;
end
