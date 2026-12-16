function L = v4_lick_predict(D, G, T, P, E)
% V4_LICK_PREDICT  how OFTEN does a lick bout come with an axon response (not: does the average respond)?  One number per bout and per signal, tested against chance.
%   Response of a bout = mean signal in P.lick_resp (0..3 s after the bout starts) minus the mean in P.lick_base (-3..-0.5 s).
%   Chance     all bout times of a class shifted TOGETHER by one random offset >= P.lp_min_shift_s (P.lp_n_shift times, circular): the same number of bouts, the same
%              clustering, but not the licking.  The responses of every shifted bout are pooled: "has a response" = above their P.lp_prct percentile (below the
%              100 - P.lp_prct percentile: a decrease), so a random moment qualifies about 5 % of the time.  p = share of shifts with at least as large a fraction.
%   Variants   raw    the regression signal (population / ROI, drift removed)
%              beyond the signal minus its held-out prediction from everything but the licking columns (whisking, face motion, pupil, locomotion, square, pump, grey):
%                     is there a response beyond the movements that come with licking?  (E.res_nolick, v4_encoding)
%   Classes    all isolated bouts (no lick for P.lick_quiet_s before) | spontaneous (wait + grey break) | wait | grey break | first lick of the hit trials (after a square)
%   L.(variant).(class): per signal (E.series): n, resp_mean, resp_chance, p_mean, f_up, f_up_chance, p_up, f_dn, f_dn_chance, p_dn, auc (0.5 = chance), thr_up, thr_dn;
%   plus ev_b0 (grid bins of the bouts), ev_r (population response of each bout), ev_up (above the threshold)
n = v4_num();  dt = G.dt;  nb = G.nb;
L = struct('ok', false);
if ~T.has_lick || ~E.ok || ~isfield(E, 'res_nolick'); return; end
iso = T.bout_on(T.bout_iso);
spw = intersect(T.ev.spont(:), iso(:));  spg = intersect(T.ev.grey(:), iso(:));
cl = struct('name', {'all', 'spont', 'wait', 'grey', 'hit'}, 'label', {'all isolated bouts', 'spontaneous bouts (wait + grey break)', 'spontaneous, in the wait', 'spontaneous, in a grey break', 'first lick of hit trials (after the square)'}, ...
    't', {iso(:), sort([spw; spg]), spw, spg, T.ev.hit_lick(:)});
kr = round(P.lick_resp(1) / dt):round(P.lick_resp(2) / dt);  kb = round(P.lick_base(1) / dt):round(P.lick_base(2) / dt);
s0 = round(P.lp_min_shift_s / dt);
rs = RandStream('mt19937ar', 'Seed', 21);
sh = randi(rs, [s0, nb - s0], P.lp_n_shift, 1);
V = struct('raw', E.Y, 'beyond', E.res_nolick);
L.ok = true;  L.classes = {cl.name};  L.labels = {cl.label};  L.series = E.series;  L.kind = E.kind;  L.roi = E.roi;  L.n_shift = P.lp_n_shift;
L.resp = P.lick_resp;  L.base = P.lick_base;  L.prct = P.lp_prct;
for vn = fieldnames(V).'
    Rall = window_resp(V.(vn{1}), kr, kb);
    for c = 1:numel(cl)
        b0 = floor((cl(c).t - G.e0) / dt) + 1;  b0 = b0(b0 >= 1 & b0 <= nb);
        L.(vn{1}).(cl(c).name) = analyse(Rall, b0, sh, nb, P, n);
    end
end
rows = {};
ir = find(E.kind == 1);
for c = 1:numel(cl)
    a = L.raw.(cl(c).name);  b = L.beyond.(cl(c).name);
    if a.n < P.lp_min_n || ~isfinite(a.f_up(1)); continue; end
    rows(end + 1, :) = {cl(c).label, a.n, 100 * a.f_up(1), 100 * a.f_up_chance(1), a.p_up(1), a.auc(1), a.a_equiv(1), 100 * b.f_up(1), b.p_up(1), b.auc(1), ...
        100 * median(a.f_up(ir), 'omitnan'), sum(a.p_up(ir) < 0.05), sum(b.p_up(ir) < 0.05), numel(ir)}; %#ok<AGROW>
end
vn_ = {'class', 'bouts', 'raw_pct_with_response', 'chance_pct', 'raw_p', 'raw_auc', 'raw_equiv_SD_every_bout', 'beyond_pct', 'beyond_p', 'beyond_auc', 'axon_median_pct_raw', 'axons_p05_raw', 'axons_p05_beyond', 'n_axons'};
if isempty(rows); L.tbl = table(); else; L.tbl = cell2table(rows, 'VariableNames', vn_); end
print_summary(D, L, E, P);
end

function R = window_resp(Y, kr, kb)
% response at every grid bin: mean(Y over kr) - mean(Y over kb) (offsets in bins, inclusive); NaN with less than 80 % finite samples.  -> K x nb
[nb, K] = size(Y);
ok = isfinite(Y);  Z = Y;  Z(~ok) = 0;
cs = [zeros(1, K); cumsum(Z, 1)];  cn = [zeros(1, K); cumsum(double(ok), 1)];
b = (1:nb).';
wm = @(k) win_mean(cs, cn, b, k(1), k(end), nb);
R = (wm(kr) - wm(kb)).';
end

function m = win_mean(cs, cn, b, k1, k2, nb)
lo = b + k1;  hi = b + k2;
valid = lo >= 1 & hi <= nb;
loc = min(max(lo, 1), nb);  hic = min(max(hi, 1), nb);
s = cs(hic + 1, :) - cs(loc, :);  c = cn(hic + 1, :) - cn(loc, :);
m = s ./ c;
m(~valid | c < 0.8 * (k2 - k1 + 1), :) = NaN;
end

function out = analyse(Rall, b0, sh, nb, P, n)
K = size(Rall, 1);  nev = numel(b0);  nsh = numel(sh);
f = {'resp_mean', 'resp_chance', 'p_mean', 'f_up', 'f_up_chance', 'p_up', 'f_dn', 'f_dn_chance', 'p_dn', 'auc', 'thr_up', 'thr_dn', 'n_used', 'sd_chance', 'a_equiv'};
out = struct();  for i = 1:numel(f); out.(f{i}) = nan(1, K); end
out.n = nev;  out.inj_amp = [0.5 1 2];  out.f_inj = nan(K, 3);  out.ev_b0 = b0(:);  out.ev_r = nan(nev, 1);  out.ev_up = false(nev, 1);  out.ev_dn = false(nev, 1);
if nev < P.lp_min_n; return; end
idxm = mod(b0(:) - 1 + sh(:).', nb) + 1;                          % events x shifts
for k = 1:K
    r = Rall(k, b0).';  fin = isfinite(r);
    M = reshape(Rall(k, idxm(:)), nev, nsh);
    pool = M(isfinite(M));
    if nnz(fin) < P.lp_min_n || numel(pool) < 2000; continue; end
    tu = n.pct(pool, P.lp_prct);  td = n.pct(pool, 100 - P.lp_prct);
    rr = r(fin);
    nfin = sum(isfinite(M), 1);  good = nfin >= 0.5 * nnz(fin);          % shifts with enough finite bouts
    fu = sum(M > tu, 1) ./ max(nfin, 1);  fd = sum(M < td, 1) ./ max(nfin, 1);  mn = sum(M, 1, 'omitnan') ./ max(nfin, 1);
    fu = fu(good);  fd = fd(good);  mn = mn(good);
    out.n_used(k) = nnz(fin);  out.thr_up(k) = tu;  out.thr_dn(k) = td;  sdc = std(pool);  out.sd_chance(k) = sdc;
    out.f_inj(k, :) = arrayfun(@(a) mean(pool + a * sdc > tu), out.inj_amp);       % share of bouts above the threshold if EVERY bout carried a response of a x SD of the chance responses
    out.f_up(k) = mean(rr > tu);  out.f_up_chance(k) = mean(fu);  out.p_up(k) = (1 + sum(fu >= out.f_up(k) - 1e-12)) / (1 + numel(fu));
    out.f_dn(k) = mean(rr < td);  out.f_dn_chance(k) = mean(fd);  out.p_dn(k) = (1 + sum(fd >= out.f_dn(k) - 1e-12)) / (1 + numel(fd));
    out.resp_mean(k) = mean(rr);  c = mean(mn);  out.resp_chance(k) = c;
    out.p_mean(k) = (1 + sum(abs(mn - c) >= abs(out.resp_mean(k) - c) - 1e-12)) / (1 + numel(mn));
    rk = tiedrank([rr; pool]);  na = numel(rr);
    out.auc(k) = (sum(rk(1:na)) - na * (na + 1) / 2) / (na * numel(pool));
    if k == 1                                                       % the size of a response, present in EVERY bout, that would give the observed share (SD of the chance responses)
        [spu, iu] = unique(sort(pool), 'last');  cdf = iu / numel(pool);  ag = 0:0.02:4;
        fg = arrayfun(@(a) 1 - interp1(spu, cdf, min(max(tu - a * sdc, spu(1)), spu(end))), ag);
        [fg, iu2] = unique(fg);  ag = ag(iu2);
        if numel(fg) >= 2; out.a_equiv(k) = interp1(fg, ag, min(max(out.f_up(k), fg(1)), fg(end))); end
    end
    if k == 1
        out.ev_r = r;  out.ev_up = fin & r > tu;  out.ev_dn = fin & r < td;
    end
end
end

function print_summary(D, L, E, P)
fprintf('\n%s: does a lick bout come with an axon response?  response %g..%g s minus %g..%g s; "response" = above the %g th percentile of %d shifted-bout responses\n', ...
    D.short, P.lick_resp, P.lick_base, P.lp_prct, L.n_shift);
fprintf('  %-44s %5s | %-30s | %-30s\n', '', 'bouts', 'population: share with a response', 'signal-like ROIs: median share, ROIs with p < 0.05');
for vn = {'raw', 'beyond'}
    fprintf('  -- %s\n', ternary(strcmp(vn{1}, 'raw'), 'raw signal', 'beyond movement (signal minus the prediction without the licking columns)'));
    for c = 1:numel(L.classes)
        s = L.(vn{1}).(L.classes{c});
        if s.n < P.lp_min_n || ~isfinite(s.f_up(1)); fprintf('  %-44s %5d | too few bouts\n', L.labels{c}, s.n); continue; end
        ir = find(E.kind == 1);
        pu = s.p_up(ir);  pu = pu(isfinite(pu));
        fprintf('  %-44s %5d | up %4.1f %% (chance %4.1f %%, p %.3f) AUC %.2f | up %4.1f %% (chance %.1f %%), %d of %d ROIs\n', L.labels{c}, s.n, ...
            100 * s.f_up(1), 100 * s.f_up_chance(1), s.p_up(1), s.auc(1), 100 * median(s.f_up(ir), 'omitnan'), 100 * median(s.f_up_chance(ir), 'omitnan'), sum(pu < 0.05), numel(pu));
    end
end
end

function v = ternary(c, a, b)
if c; v = a; else; v = b; end
end
