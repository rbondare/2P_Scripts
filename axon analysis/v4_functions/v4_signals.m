function G = v4_signals(D, P)
% V4_SIGNALS  traces, ROI classes and behaviour on two time bases:
%   grid   (G.t, 0.2 s)      recipe of the Python figures (cross_session/xs_common.py): events, matching, stimulus models, cross-correlation
%   native (D.tca, frames)   recipe of axon_analysis_V3: stimulus views (stim_dt = 'native'), ROI x behaviour correlations, spontaneous panels
n = v4_num();  dt = P.dt;  X = D.X;  tca = D.tca;  fs = D.fs;
G = struct();  G.dt = dt;
t0 = tca(1);  nb = floor((tca(end) - t0) / dt);
G.edges = t0 + dt * (0:nb);  G.t = G.edges(1:end - 1) + dt / 2;  G.nb = nb;  G.e0 = t0;

%% ROI classes (V3 criterion on the native pipeline dF/F)
Fc = D.F - P.neuropil_factor * D.Fneu;
[G.sig, G.neuropil, G.slow_ratio] = signal_like(D.dFF_pipe, Fc, fs, P);
G.noise = ~G.sig & ~G.neuropil;
if ischar(P.roi_set) || isstring(P.roi_set)
    switch char(P.roi_set)
        case 'signal'; sel = find(G.sig);
            if numel(sel) < P.min_sig; sel = (1:D.nROI).'; fprintf('Fewer than %d signal-like ROIs: the population mean uses ALL ROIs\n', P.min_sig); end
        case 'all'; sel = (1:D.nROI).';
        otherwise; error('roi_set must be ''signal'', ''all'' or a list');
    end
else
    sel = P.roi_set(:);
end
G.sel = sel(:);

%% dF/F
Fg = n.bin(tca, D.F, G.edges);  Fng = n.bin(tca, D.Fneu, G.edges);
w = floor(2 * P.base_win_s / dt) + 1;  step = max(1, round(P.base_step_s / dt));
Fcg = Fg - P.neuropil_factor * Fng;  F0g = nan(size(Fcg));
for r = 1:D.nROI
    x = Fcg(r, :);  bad = ~isfinite(x);
    if all(bad); continue; end
    if any(bad); k = find(~bad);  x(bad) = interp1(k, x(k), find(bad), 'linear', 'extrap'); x(1:k(1)) = Fcg(r, k(1));  x(k(end):end) = Fcg(r, k(end)); end
    F0g(r, :) = n.gauss(n.runprct(x, w, P.base_prct, step), P.base_smooth_s / dt);
end
G.dff_best = (Fcg - F0g) ./ max(F0g, P.dff_floor);
G.dff_pipe = n.bin(tca, D.dFF_pipe, G.edges);
tg = G.t;
F0n = interp1(tg(:), F0g.', min(max(tca(:), tg(1)), tg(end)), 'linear').';
if D.nROI == 1; F0n = F0n(:).'; end
G.dffn_best = (Fc - F0n) ./ max(F0n, P.dff_floor);
switch P.dff_source
    case 'best';     G.dff = G.dff_best;  G.dffn = G.dffn_best;
    case 'pipeline'; G.dff = G.dff_pipe;  G.dffn = D.dFF_pipe;
    otherwise; error('dff_source must be ''best'' or ''pipeline''');
end
G.pop  = mean(G.dff(G.sel, :), 1, 'omitnan');        % population, grid
G.popn = mean(G.dffn(G.sel, :), 1, 'omitnan');       % population, native
G.noisepop = [];  if sum(G.noise) >= 3; G.noisepop = mean(G.dff(G.noise, :), 1, 'omitnan'); end

%% camera behaviour on the grid (Python recipe: motion traces as log, pupil NaN on bad frames)
G.beh = struct();
tc = double(X.tcam(:)).';
if numel(tc) > 10
    pb = double(X.PupilBad(:)).' > 0;
    G = addbeh(G, n, tc, X, 'pupil', 'PupilArea', false, pb);
    G = addbeh(G, n, tc, X, 'pad', 'FacePadME', true, []);
    G = addbeh(G, n, tc, X, 'whisk', 'WhiskIndex', true, []);
    G = addbeh(G, n, tc, X, 'eyelid', 'EyeLidOpening', false, []);
    G = addbeh(G, n, tc, X, 'jaw', 'JawME', true, []);
    diam = sqrt(max(double(X.PupilArea(:)).', 0));  diam(pb) = NaN;
    G.diam = n.bin(tc, diam, G.edges);
    G.whisk_on = n.bin(tc, double(X.WhiskOn(:)).', G.edges);
else
    G.diam = nan(1, nb);  G.whisk_on = nan(1, nb);
end

%% ball: speed per bin from the readings (xs_common rule for "usable")
G.loco_ok = false;  G.loco_note = 'no ball readings';  G.speed = nan(1, nb);
lt = double(X.loco_t(:)).';
if numel(lt) > 100
    fw = double(X.loco_fwd(:)).';  sd = double(X.loco_side(:)).';
    idx = discretize(lt, G.edges);  ok = isfinite(idx) & isfinite(fw) & isfinite(sd);
    sf = accumarray(idx(ok).', fw(ok).', [nb 1]).';  ss = accumarray(idx(ok).', sd(ok).', [nb 1]).';  cn = accumarray(idx(ok).', 1, [nb 1]).';
    sp = hypot(sf, ss) / dt;  sp(cn == 0) = NaN;
    cov_ = mean(isfinite(sp));  runf = mean(sp(isfinite(sp)) > 50);
    G.loco_ok = cov_ >= 0.7 && runf < 0.7;
    G.loco_note = sprintf('coverage %.0f%%, running %.0f%% of covered time', 100 * cov_, 100 * runf);
    G.speed = sp;
    if G.loco_ok; G.beh.loco = log1p(sp); end
end

%% registration (brain) shift
G.shift = [];
if ~isempty(D.fall)
    xo = double(D.fall.ops.xoff(:)).';  yo = double(D.fall.ops.yoff(:)).';
    if numel(xo) == D.nT
        wf = bitor(int32(floor(100 * fs)), int32(1));  wf = double(wf);
        h = floor(wf / 2);
        um = @(v) movmean([repmat(v(1), 1, h), v, repmat(v(end), 1, h)], wf);
        mx = um(xo);  my = um(yo);  mx = mx(h + 1:end - h);  my = my(h + 1:end - h);
        shn = hypot(xo - mx, yo - my);
        G.shift = n.bin(tca, shn, G.edges);  G.beh.shift = G.shift;
        G.rigid_n = hypot(xo - median(xo), yo - median(yo));            % V3 definition (native)
    end
end

%% behaviour on the imaging frames (V3 recipe)
G.bn = struct();
if numel(tc) > 10
    names = {'PupilArea', 'WhiskIndex', 'JawME', 'FacePadME', 'EyeLidOpening'};
    for i = 1:numel(names)
        x = double(X.(names{i})(:)).';
        ok = isfinite(x);
        if mean(ok) < 0.3; continue; end
        tv = tc(ok);
        xi = interp1(tv, x(ok), tca, 'linear', NaN);
        ix = interp1(tv, 1:numel(tv), tca, 'nearest', 'extrap');
        xi(abs(tv(ix) - tca) > P.max_interp_s) = NaN;
        G.bn.(names{i}) = xi;
    end
end
% ball speed per stimulus block, only when the ball log has one value per trigger (V3 section 3 / task V1)
loc = nan(1, D.nT);
for k = 1:numel(D.Loc)
    L = D.Loc(k);
    if ~isfield(L, 'Triggers_sec') || isempty(L.Triggers_sec) || ~isfield(L, 'Forward_mm') || isempty(D.LocNon(k).Values); continue; end
    nv = size(D.LocNon(k).Values, 1);  nt = numel(L.Triggers_sec);
    syn = ~isfield(L, 'SyncInfo') || ~isfield(L.SyncInfo, 'ok') || L.SyncInfo.ok;
    if ~syn && isfield(L, 'SyncInfo') && isfield(L.SyncInfo, 'n_triggers'); nt = L.SyncInfo.n_triggers; end
    if ~(abs(nv - nt) <= 2 && nv > 1 && (syn || abs(nv - nt) <= 1)); continue; end
    m = min([numel(L.Triggers_sec), numel(L.Forward_mm), numel(L.SideRight_mm)]);
    tt = double(L.Triggers_sec(1:m));  tt = tt(:).';  dtl = median(diff(tt));
    fwd = double(L.Forward_mm(1:m));  sid = double(L.SideRight_mm(1:m));
    inc = hypot(fwd(:).' - median(fwd), sid(:).' - median(sid));
    sp = movmean(inc, max(1, round(P.sig_smooth_s / dtl))) / dtl;
    ii = tca >= tt(1) & tca <= tt(end);
    loc(ii) = interp1(tt, sp, tca(ii), 'linear');
end
if any(isfinite(loc)); G.bn.LocSpeed = loc; end
if isfield(G, 'rigid_n'); G.bn.RigidShift = G.rigid_n; end
G.lick_t = zeros(0, 1);          % filled by v4_task for lick-task recordings (adds G.beh.lick and G.bn.LickRate)
fprintf('ROIs: %d signal-like, %d noise-like, %d neuropil-limited; population mean = %d ROIs (%s dF/F); ball: %s\n', ...
    sum(G.sig), sum(G.noise), sum(G.neuropil), numel(G.sel), P.dff_source, G.loco_note);
end

function G = addbeh(G, n, tc, X, name, field, dolog, mask)
v = double(X.(field)(:)).';
if numel(v) ~= numel(tc); return; end
if ~isempty(mask); v(mask) = NaN; end
if dolog; k = isfinite(v); v(k) = log(max(v(k), 1e-6)); end
b = n.bin(tc, v, G.edges);
if mean(isfinite(b)) > 0.3; G.beh.(name) = b; end
end

function [sig, neuropil, slow_ratio] = signal_like(dFF, Fc, fs, P)
% xs_common.signal_like_v3 (V3 section 5): slow variance vs white-noise expectation, mostly upward events, Fc > 0
dFF = double(dFF);  w = max(1, round(P.sig_smooth_s * fs));  nR = size(dFF, 1);
h1 = floor(w / 2);  h2 = w - 1 - h1;
xp = [repmat(dFF(:, 1), 1, h1), dFF, repmat(dFF(:, end), 1, h2)];
dsm = movmean(xp, [h1 h2], 2);  dsm = dsm(:, h1 + 1:end - h2);
dev = dsm - median(dsm, 2);  neg = dev < 0;
sn = max(sqrt(sum(dev .^ 2 .* neg, 2) ./ max(sum(neg, 2), 1)), 1e-7);
dd = diff(dFF, 1, 2);
hf = 1.4826 * median(abs(dd - median(dd, 2)), 2) / sqrt(2);
up = dev > 3 * sn;  dn = dev < -3 * sn;
evp = sum(diff([false(nR, 1), up], 1, 2) == 1, 2);
evn = sum(diff([false(nR, 1), dn], 1, 2) == 1, 2);
slow_ratio = var(dsm, 1, 2) ./ (hf .^ 2 / w + 1e-12);
neuropil = mean(Fc <= 0, 2) > 0.01;
sig = ~neuropil & slow_ratio >= P.slow_ratio_thr & evp >= 2 * max(evn, 1);
end
