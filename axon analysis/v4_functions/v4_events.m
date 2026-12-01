function E = v4_events(G, P, times, o)
% V4_EVENTS  axon activity (and behaviour) around a set of event times, with a circular-shift chance level.
%   o.win, o.base, o.resp   s relative to the event;  o.n_shift  shifts of ALL event times by one random offset >= 60 s
%   o.axon (optional)       grid trace (default: population G.pop);  o.roi (default true): ROI x time average
%   E.n, E.t (event times kept), E.lags, E.W (events x time, baseline subtracted), E.mean, E.sem, E.band (95 % of shifted), E.R (response - baseline),
%   E.p, E.R_events, E.R_null (mean of shifts), E.Wb / E.beh_mean (behaviour, session z), E.roi (ROI x time), E.pre (baseline level per event)
%   E.bleb: the same for the mean of the control blebs (G.bleb, from v4_blebs) when the axon trace is the population mean; [] without blebs
%   E.z: the same events as a session z-score of the axon trace, NOT baseline subtracted: W (events x time), mean, sem, band (95 % of shifted)
n = v4_num();  dt = G.dt;
if ~isfield(o, 'axon') || isempty(o.axon); o.axon = G.pop; end
if ~isfield(o, 'roi'); o.roi = true; end
if ~isfield(o, 'n_shift'); o.n_shift = P.event_n_shift; end
x = o.axon(:);  nb = numel(x);
ks = round(o.win(1) / dt):round(o.win(2) / dt);  lags = ks * dt;
bm = lags >= o.base(1) - 1e-6 & lags <= o.base(2) + 1e-6;
rm = lags >= o.resp(1) - 1e-6 & lags <= o.resp(2) + 1e-6;
times = times(:);
idx = floor((times - G.e0) / dt) + 1;
ok = idx >= 1 & idx <= nb;  idx = idx(ok);  times = times(ok);
W = n.take(x, idx, ks);
if isempty(W); W = zeros(0, numel(ks)); end
ok = mean(isfinite(W), 2) >= 0.8 & any(isfinite(W(:, bm)), 2);
W = W(ok, :);  idx = idx(ok);  times = times(ok);
E = struct('n', numel(idx), 't', times, 'idx', idx, 'lags', lags, 'win', o.win, 'base', o.base, 'resp', o.resp);
pre = mean(W(:, bm), 2, 'omitnan');
E.pre = pre;  E.W = W - pre;
E.mean = mean(E.W, 1, 'omitnan');
E.sem = std(E.W, 0, 1, 'omitnan') ./ sqrt(max(1, sum(isfinite(E.W), 1)));
E.R_events = mean(E.W(:, rm), 2, 'omitnan');
E.R = mean(E.R_events, 'omitnan');
E.band = nan(2, numel(ks));  E.p = NaN;  E.R_null = NaN;
%% the same events as a session z-score, not baseline subtracted
mu = mean(x, 'omitnan');  sd = std(x, 1, 'omitnan');
Z = (n.take(x, idx, ks) - mu) / sd;
if isempty(Z); Z = zeros(0, numel(ks)); end
E.z = struct('W', Z, 'mean', mean(Z, 1, 'omitnan'), 'sem', std(Z, 0, 1, 'omitnan') ./ sqrt(max(1, sum(isfinite(Z), 1))), 'band', nan(2, numel(ks)));
if E.n >= 3
    s0 = round(60 / dt);  if nb <= 2 * s0 + 1; s0 = floor(nb / 4); end
    rs = RandStream('mt19937ar', 'Seed', 3);
    sh = randi(rs, [s0, nb - s0], o.n_shift, 1);
    nulT = nan(o.n_shift, numel(ks));  nulR = nan(o.n_shift, 1);  nulZ = nan(o.n_shift, numel(ks));
    for j = 1:o.n_shift
        jj = mod(idx - 1 + sh(j), nb) + 1;
        Wn = n.take(x, jj, ks);
        nulZ(j, :) = (mean(Wn, 1, 'omitnan') - mu) / sd;
        Wn = Wn - mean(Wn(:, bm), 2, 'omitnan');
        nulT(j, :) = mean(Wn, 1, 'omitnan');
        nulR(j) = mean(mean(Wn(:, rm), 2, 'omitnan'), 'omitnan');
    end
    E.band = [n.pct2(nulT, 2.5); n.pct2(nulT, 97.5)];
    E.z.band = [n.pct2(nulZ, 2.5); n.pct2(nulZ, 97.5)];
    nulR = nulR(isfinite(nulR));  c = mean(nulR);
    E.R_null = c;  E.p = (1 + sum(abs(nulR - c) >= abs(E.R - c))) / (1 + numel(nulR));
end
%% control blebs around the same events, against the same shifts
E.bleb = [];
if isfield(G, 'bleb') && ~isempty(G.bleb) && E.n > 0 && isequaln(x, G.pop(:))
    y = G.bleb.pop(:);
    V = n.take(y, idx, ks);  V = V - mean(V(:, bm), 2, 'omitnan');
    B = struct('n', G.bleb.n, 'W', V, 'mean', mean(V, 1, 'omitnan'), 'sem', std(V, 0, 1, 'omitnan') ./ sqrt(max(1, sum(isfinite(V), 1))), ...
        'R', mean(mean(V(:, rm), 2, 'omitnan'), 'omitnan'), 'R_null', NaN, 'p', NaN);
    if E.n >= 3
        nul = nan(o.n_shift, 1);
        for j = 1:o.n_shift
            Wn = n.take(y, mod(idx - 1 + sh(j), nb) + 1, ks);
            Wn = Wn - mean(Wn(:, bm), 2, 'omitnan');
            nul(j) = mean(mean(Wn(:, rm), 2, 'omitnan'), 'omitnan');
        end
        nul = nul(isfinite(nul));  c = mean(nul);
        B.R_null = c;  B.p = (1 + sum(abs(nul - c) >= abs(B.R - c))) / (1 + numel(nul));
    end
    E.bleb = B;
end
%% behaviour around the same events (session z-score, baseline subtracted)
E.Wb = struct();  E.beh_mean = struct();
for b = {'pupil', 'pad', 'whisk', 'jaw', 'loco', 'lick'}
    if ~isfield(G.beh, b{1}); continue; end
    z = n.zs(G.beh.(b{1}));
    V = n.take(z, idx, ks);
    V = V - mean(V(:, bm), 2, 'omitnan');
    E.Wb.(b{1}) = V;  E.beh_mean.(b{1}) = mean(V, 1, 'omitnan');
end
%% ROI x time average
E.roi = [];
if o.roi && E.n > 0
    E.roi = nan(size(G.dff, 1), numel(ks));
    for r = 1:size(G.dff, 1)
        V = n.take(G.dff(r, :), idx, ks);
        V = V - mean(V(:, bm), 2, 'omitnan');
        E.roi(r, :) = mean(V, 1, 'omitnan');
    end
end
end
