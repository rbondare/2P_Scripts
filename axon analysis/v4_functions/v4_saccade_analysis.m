function A = v4_saccade_analysis(D, G, P, stim_t)
% V4_SACCADE_ANALYSIS  saccade-locked axon activity (port of saccade_valid/sv_common.py + sv_run.py).
%   Only saccades with no stimulus onset from -P.sacc_free(1) s before to P.sacc_free(2) s after.  Axon = population mean, 30 s high-passed, in SD of the recording.
%   A.events   mean around saccades + chance (all saccade times circularly shifted >= 60 s)
%   A.groups   the same split by whisking (on >= 80 % / off <= 20 % of -0.4..+0.4 s) and pupil (dilating > +0.5 SD change / steady within +-0.5 SD)
%   A.match    each saccade against a moment without one that has the same face motion, whisking, pupil, body-video motion, brain shift (and ball speed)
%              before, during and after; chance = shifted saccade times through the same matching (it is NOT zero); 'behonly' = what behaviour alone predicts
n = v4_num();  dt = G.dt;  nb = G.nb;
A = struct();
S = v4_saccade_detect(D, P);
A.S = S;
hp = @(v) v - n.nsmooth(v, P.hp_s / dt);
x = hp(G.pop);  sd = std(x(isfinite(x)), 1);  x = x / sd;  A.sd = sd;
% stimulus-free bins
free = true(nb, 1);
sb = floor((stim_t(:) - G.e0) / dt) + 1;  sb = sb(sb >= 1 & sb <= nb);
g_after = round(-P.sacc_free(1) / dt);  g_before = round(P.sacc_free(2) / dt);
for s = sb.'
    lo = max(1, s - g_before + 1);  hi = min(nb, s + g_after - 1);
    free(lo:hi) = false;
end
b = floor((S.t - G.e0) / dt) + 1;
sacc_all = b(b >= 1 & b <= nb);
sacc = sacc_all(free(sacc_all));
A.n_all = numel(sacc_all);  A.n = numel(sacc);  A.rate = S.rate;  A.thr = S.thr;
A.t_free = G.e0 + (sacc - 0.5) * dt;
ks = round(P.sacc_win(1) / dt):round(P.sacc_win(2) / dt);  A.lags = ks * dt;
if numel(sacc) < P.match_min
    A.msg = sprintf('only %d saccades away from stimuli', numel(sacc));
    A.events = [];  A.groups = [];  A.match = [];
    return;
end
kof = @(w) round(w(1) / dt):round(w(2) / dt);
allb = (1:nb).';
M = n.take(x, allb, ks);                                     % bins x lags
%% states of every bin (so that shifted times are classified like saccades)
f = n.wmean(G.whisk_on, allb, kof([-0.4 0.4]), 0.8);
ws = nan(nb, 1);  ws(f >= 0.8) = 1;  ws(f <= 0.2) = 0;
chg = n.wmean(G.diam, allb, kof([1 2]), 0.7) - n.wmean(G.diam, allb, kof([-1 -0.2]), 0.7);
psd = std(chg(free & isfinite(chg)), 1);  chg = chg / psd;
grp = struct('all', true(nb, 1), 'whisk_on', ws == 1, 'whisk_off', ws == 0, 'pupil_dil', chg > 0.5, 'pupil_steady', abs(chg) <= 0.5);
rs = RandStream('mt19937ar', 'Seed', 5);
s0 = round(60 / dt);
shifts = randi(rs, [s0, nb - s0 - 1], P.sacc_n_shift, 1);
gn = fieldnames(grp);
res = struct();
for g = 1:numel(gn)
    m = grp.(gn{g});
    ev = sacc(m(sacc));
    res.(gn{g}).n = numel(ev);
    res.(gn{g}).mean = mean(M(ev, :), 1, 'omitnan');
    res.(gn{g}).sem = std(M(ev, :), 0, 1, 'omitnan') / sqrt(max(1, numel(ev)));
    res.(gn{g}).null = nan(P.sacc_n_shift, numel(ks));
end
for j = 1:P.sacc_n_shift
    s = mod(sacc - 1 + shifts(j), nb) + 1;  s = s(free(s));
    for g = 1:numel(gn)
        m = grp.(gn{g});  t = s(m(s));
        if ~isempty(t); res.(gn{g}).null(j, :) = mean(M(t, :), 1, 'omitnan'); end
    end
end
for g = 1:numel(gn)
    r = res.(gn{g});
    r.stats = window_stats(r.mean, r.null, A.lags, P);
    r.band = [n.pct2(r.null, 2.5); n.pct2(r.null, 97.5)];  r.centre = n.pct2(r.null, 50);
    r = rmfield(r, 'null');
    res.(gn{g}) = r;
end
A.events = struct('W', M(sacc, :), 't', A.t_free);
A.bleb = [];                                             % control blebs at the same saccades, in SD of the AXON trace (same scale)
Mb = [];
if isfield(G, 'bleb') && ~isempty(G.bleb)
    xb = hp(G.bleb.pop) / sd;
    Mb = n.take(xb, allb, ks);
    A.bleb = struct('n', G.bleb.n, 'mean', mean(Mb(sacc, :), 1, 'omitnan'), 'sem', std(Mb(sacc, :), 0, 1, 'omitnan') / sqrt(numel(sacc)), 'match_diff', []);
end
A.groups = res;
A.grp_mask = grp;
%% behaviour-matched comparison
A.match = [];
if ~P.run_matched; return; end
if isempty(D.extras) || isempty(D.extras.body)
    fprintf('Saccade matching skipped: no body motion in the extras (export_v4_extras.py)\n'); return;
end
if abs(D.extras.body_check_lag) > 2 || D.extras.body_check_r < 0.3
    fprintf('Saccade matching skipped: the body-video alignment check failed\n'); return;
end
beh = struct();
zz = @(v) hp((v - mean(v, 'omitnan')) / std(v, 1, 'omitnan'));
src = {'face', 'pad'; 'whisk', 'whisk'; 'pupil', 'pupil'; 'shift', 'shift'; 'loco', 'loco'};
for i = 1:size(src, 1)
    if isfield(G.beh, src{i, 2}) && mean(isfinite(G.beh.(src{i, 2}))) > 0.3; beh.(src{i, 1}) = zz(G.beh.(src{i, 2})); end
end
names = cellstr(string(D.extras.body_names(:)));
tc = double(D.X.tcam(:)).';
if size(D.extras.body, 1) ~= numel(tc); fprintf('Saccade matching skipped: body motion does not fit the recording\n'); return; end
for c = 1:numel(names)
    beh.(['body_' strtrim(names{c})]) = zz(n.bin(tc, double(D.extras.body(:, c)).', G.edges));
end
feats = {'face', 'whisk', 'pupil', 'body_all', 'body_chest', 'body_ear', 'body_ball', 'shift'};
if isfield(beh, 'loco'); feats{end + 1} = 'loco'; end
feats = feats(isfield(beh, feats));
bins = [-1.4 -0.6; -0.4 0.4; 0.6 1.6];  pupil_late = [1.8 2.6];
F = [];
for i = 1:numel(feats)
    bb = bins;  if strcmp(feats{i}, 'pupil'); bb = [bins; pupil_late]; end
    for q = 1:size(bb, 1); F = [F, n.wmean(beh.(feats{i}), allb, kof(bb(q, :)), 0.7)]; end %#ok<AGROW>
end
ok = all(isfinite(F), 2) & isfinite(x(:));
mu = mean(F(ok, :), 1);  sdF = std(F(ok, :), 1, 1) + 1e-9;
obs = once(sacc, sacc_all, true);
if isempty(obs); fprintf('Saccade matching: too few matched saccades\n'); return; end
rs = RandStream('mt19937ar', 'Seed', 7);
sh = randi(rs, [s0, nb - s0 - 1], P.match_n_shift, 1);
nul = nan(P.match_n_shift, numel(ks));  gm = {'whisk_on', 'whisk_off', 'pupil_dil', 'pupil_steady'};
nulg = struct();  for g = 1:numel(gm); nulg.(gm{g}) = nul; end
for j = 1:P.match_n_shift
    r = once(mod(sacc - 1 + sh(j), nb) + 1, mod(sacc_all - 1 + sh(j), nb) + 1, false);
    if isempty(r); continue; end
    nul(j, :) = r.diff;
    for g = 1:numel(gm)
        m = grp.(gm{g})(r.fm);
        if sum(m) >= P.match_min; nulg.(gm{g})(j, :) = mean(M(r.fm(m), :) - M(r.rm(m), :), 1, 'omitnan'); end
    end
end
mm = struct('n', numel(obs.fm), 'n_focal', obs.n_focal, 'diff', obs.diff, 'adj', obs.adj, 'focal', mean(M(obs.fm, :), 1, 'omitnan'), ...
    'ref', mean(M(obs.rm, :), 1, 'omitnan'), 'band', [n.pct2(nul, 2.5); n.pct2(nul, 97.5)], 'centre', n.pct2(nul, 50), ...
    'smd_before', mean(abs(obs.smd_before)), 'smd_after', mean(abs(obs.smd_after)), 'features', {feats});
mm.stats = window_stats(obs.diff, nul, A.lags, P);
mm.by_group = struct();
for g = 1:numel(gm)
    m = grp.(gm{g})(obs.fm);
    if sum(m) < P.match_min; continue; end
    d = mean(M(obs.fm(m), :) - M(obs.rm(m), :), 1, 'omitnan');
    mm.by_group.(gm{g}) = struct('n', sum(m), 'diff', d, 'stats', window_stats(d, nulg.(gm{g}), A.lags, P), ...
        'band', [n.pct2(nulg.(gm{g}), 2.5); n.pct2(nulg.(gm{g}), 97.5)]);
end
mm.behonly = [];  mm.behonly_r2 = NaN;
[pred, r2] = behaviour_only();
if any(isfinite(pred))
    Tp = n.take(pred, allb, ks);
    mm.behonly = mean(Tp(obs.fm, :) - Tp(obs.rm, :), 1, 'omitnan');  mm.behonly_r2 = r2;
end
if ~isempty(Mb); A.bleb.match_diff = mean(Mb(obs.fm, :) - Mb(obs.rm, :), 1, 'omitnan'); end
A.match = mm;

    function r = once(focal_all, block, adjust)
        focal = focal_all(ok(focal_all) & free(focal_all));
        near = false(nb, 1);  h = round(1.6 / dt);
        for q_ = block(:).'; near(max(1, q_ - h):min(nb, q_ + h)) = true; end
        pool = find(ok & free & ~near);
        r = [];
        if numel(focal) < P.match_min || numel(pool) < 50; return; end
        Zf = (F(focal, :) - mu) ./ sdF;  Zr = (F(pool, :) - mu) ./ sdF;
        C = cov(Zr) + 0.05 * eye(size(Zr, 2));
        Mt = n.match(Zf, Zr, P.sacc_cal, 1, C);
        has = ~cellfun(@isempty, Mt);
        if sum(has) < P.match_min; return; end
        i_ = find(has);  j_ = cellfun(@(c) c(1), Mt(has));
        fm = focal(i_);  rm = pool(j_);
        r = struct('fm', fm, 'rm', rm, 'n_focal', numel(focal), 'diff', mean(M(fm, :) - M(rm, :), 1, 'omitnan'));
        if adjust
            Y = M(pool, :);  col = mean(Y, 1, 'omitnan');  bad = ~isfinite(Y);  Y(bad) = 0;  Y = Y + bad .* col;  Y = Y - mean(Y, 1);
            Xr = Zr - mean(Zr, 1);  [nn, pp] = size(Xr);
            B = (Xr.' * Xr + 0.01 * nn * eye(pp)) \ (Xr.' * Y);
            r.adj = mean((M(fm, :) - M(rm, :)) - (Zf(i_, :) - Zr(j_, :)) * B, 1, 'omitnan');
            r.smd_before = mean(Zf, 1) - mean(Zr, 1);  r.smd_after = mean(Zf(i_, :) - Zr(j_, :), 1);
        end
    end

    function [out, r2] = behaviour_only()
        % held-out ridge prediction of the axon trace from every behaviour at lags -2..+2 s, trained away from saccades (+-2 s) and stimuli
        names_ = feats;  lg = -10:10;  Xd = zeros(nb, numel(names_) * numel(lg));  c_ = 0;
        for i_ = 1:numel(names_)
            v = beh.(names_{i_});  v = v(:);
            for l = lg; c_ = c_ + 1;  Xd(:, c_) = circshift(v, -l); end
        end
        okx = all(isfinite(Xd), 2) & isfinite(x(:));
        near = false(nb, 1);  h = round(2 / dt);
        for q_ = sacc_all(:).'; near(max(1, q_ - h):min(nb, q_ + h)) = true; end
        train = okx & free & ~near;
        out = nan(nb, 1);  idx_ = find(okx);  e = floor(linspace(0, numel(idx_), 9));
        xv = x(:);
        for f_ = 1:8
            te = idx_(e(f_) + 1:e(f_ + 1));
            tr = train;  tr(max(1, te(1) - 25):min(nb, te(end) + 25)) = false;
            Xt = Xd;  Xt(~tr, :) = NaN;  yt = xv;  yt(~tr) = NaN;
            model = n.fitr(Xt, yt);
            if ~isempty(model); out(te) = n.pred(model, Xd(te, :)); end
        end
        m_ = isfinite(out) & isfinite(xv);
        r2 = 1 - var(xv(m_) - out(m_), 1) / var(xv(m_), 1);
    end
end

function s = window_stats(obs, nul, lags, P)
% before / after window means (and after - before) against the chance distribution; p two-sided around the chance centre
bw = lags >= P.sacc_before(1) - 1e-6 & lags <= P.sacc_before(2) + 1e-6;
aw = lags >= P.sacc_after(1) - 1e-6 & lags <= P.sacc_after(2) + 1e-6;
val = {mean(obs(bw), 'omitnan'), mean(obs(aw), 'omitnan'), mean(obs(aw), 'omitnan') - mean(obs(bw), 'omitnan')};
nv = {mean(nul(:, bw), 2, 'omitnan'), mean(nul(:, aw), 2, 'omitnan'), mean(nul(:, aw), 2, 'omitnan') - mean(nul(:, bw), 2, 'omitnan')};
nm = {'before', 'after', 'rise'};
s = struct();
for i = 1:3
    v = nv{i};  v = v(isfinite(v));  c = mean(v);
    s.(nm{i}) = struct('obs', val{i}, 'chance', c, 'p', (1 + sum(abs(v - c) >= abs(val{i} - c))) / (1 + numel(v)));
end
end
