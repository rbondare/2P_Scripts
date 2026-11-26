function [ev, tr] = v4_pupil(D, G, P)
% V4_PUPIL  pupil dilations and their class (port of pupil_dilation/pupil_events.py).
%   tr     diameter trace on the camera clock: t, q (% of the 99.5th percentile), s (0.2 s median), fs
%   ev     table: i / peak (samples), t / t_peak (s), pre (diameter at start, %), rise (%), dur (s), slow, cls, cond (screen condition), still (1 / 0 / NaN)
%   rule   rise from a local low to the next high of >= P.pupil_delta; start = last sample at or below low + P.pupil_onset_frac of the rise; duration >= P.pupil_min_dur
%   cls    'screen luminance' (<= 11 s after a flash or block edge, <= 32 s after a full-field flash) | 'time-locked' (0.2-2 s after loom / bar / square) |
%          'spontaneous' (> 6 s after the last of those, none in the next 0.2 s, not corridor) | 'during stimulation' (the rest)
n = v4_num();  X = D.X;
t = double(X.tcam(:));
area = double(X.PupilArea(:));  area(double(X.PupilBad(:)) > 0 | area <= 0) = NaN;
d = 2 * sqrt(area / pi);  ref = n.pct(d, 99.5);  q = 100 * d / ref;
fs = 1 / median(diff(t));  ok = isfinite(q);  idx = find(ok);
brk = find(diff(t(idx)) > P.pupil_gap_s);
a = [idx(1); idx(brk + 1)];  b = [idx(brk); idx(end)];
s = nan(numel(q), 1);  k = bitor(round(P.pupil_med_s * fs), 1);
for j = 1:numel(a)
    r = a(j):b(j);
    if numel(r) < floor(2 * fs); continue; end
    y = interp1(t(r(ok(r))), q(r(ok(r))), t(r), 'linear', 'extrap');
    if P.pupil_med_s > 0; y = n.medfilt(y, k); end
    s(r) = y;
end
tr = struct('t', t, 'q', q, 's', s, 'fs', fs, 'ref_px', ref);

%% events
fin = isfinite(s);  gap = [false; diff(t) > P.pupil_gap_s];
first = fin & ([true; ~fin(1:end - 1)] | gap);  last = fin & [~fin(2:end) | gap(2:end); true];
A = find(first);  B = find(last);
E = zeros(0, 7);
for j = 1:numel(A)
    x = s(A(j):B(j));
    pr = turning(x, P.pupil_delta);
    for m = 1:size(pr, 1)
        lo = pr(m, 1);  hi = pr(m, 2);
        if lo == 1; continue; end                                    % already rising when the data start: start unknown
        on = lo - 1 + find(x(lo:hi) <= x(lo) + P.pupil_onset_frac * (x(hi) - x(lo)), 1, 'last');
        i = A(j) - 1 + on;  p = A(j) - 1 + hi;  dur = t(p) - t(i);
        if dur < P.pupil_min_dur; continue; end
        E(end + 1, :) = [i, p, t(i), t(p), s(i), s(p) - s(i), dur]; %#ok<AGROW>
    end
end
ev = array2table(E, 'VariableNames', {'i', 'peak', 't', 't_peak', 'pre', 'rise', 'dur'});
ev.slow = ev.dur > P.pupil_slow_s;

%% classes
on = double(X.on_t(:));  key = string(X.on_key(:));  span = reshape(double(X.blk_span), [], 2);  bkey = string(X.blk_key(:));
edges = span(all(isfinite(span), 2), :);  edges = edges(:);
locked = ismember(key, ["loom_expand", "loom_recede", "bar", "square"]);
wo = double(X.WhiskOn(:));
loco_t = [];  loco_v = [];
if G.loco_ok; loco_t = G.t(:);  loco_v = G.speed(:); end
N = height(ev);  cls = strings(N, 1);  cond = strings(N, 1);  still = nan(N, 1);
for e = 1:N
    T = ev.t(e);
    since = @(mask) min([inf; T - on(mask & on <= T)]);
    lum = (~isempty(on) && (since(key == "flash") <= 11 || since(key == "fff") <= 32)) || any((T - edges >= -0.5) & (T - edges <= 11));
    corridor = any(startsWith(bkey, "other") & span(:, 1) <= T & T <= span(:, 2));
    dt = inf;  if ~isempty(on); dt = since(locked); end
    if lum
        cls(e) = "screen luminance";
    elseif corridor
        cls(e) = "during stimulation";
    elseif dt >= 0.2 && dt <= 2.0
        cls(e) = "time-locked";
    elseif dt > 6 && ~any(locked & on > T & on <= T + 0.2)
        cls(e) = "spontaneous";
    else
        cls(e) = "during stimulation";
    end
    inside = find(span(:, 1) <= T & T <= span(:, 2), 1);
    if ~isempty(inside)
        cond(e) = bkey(inside);
    else
        nx = find(span(:, 1) - T > 0 & span(:, 1) - T <= 45);
        if isempty(nx); cond(e) = "none"; else; [~, m] = min(span(nx, 1)); cond(e) = bkey(nx(m)); end
    end
    w = wo(t >= T - 1 & t < T + 1.5);
    if numel(wo) == numel(t) && ~isempty(w) && mean(isfinite(w)) >= 0.5
        st = mean(w(isfinite(w))) <= 0.10;
        if st && ~isempty(loco_t)
            v = loco_v(loco_t >= T - 1 & loco_t <= T + 1.5);
            if any(isfinite(v)) && mean(v(isfinite(v))) >= 30; st = false; end
        end
        still(e) = st;
    end
end
ev.cls = cls;  ev.cond = cond;  ev.still = still;
end

function out = turning(x, delta)
% (low, high) index pairs: rises of at least delta, ended by a fall of at least delta (or the end of the stretch)
out = zeros(0, 2);  lo = 1;  hi = 1;  up = false;
for i = 2:numel(x)
    v = x(i);
    if up
        if v > x(hi)
            hi = i;
        elseif x(hi) - v >= delta
            out(end + 1, :) = [lo hi]; %#ok<AGROW>
            up = false;  lo = i;
        end
    else
        if v < x(lo)
            lo = i;
        elseif v - x(lo) >= delta
            up = true;  hi = i;
        end
    end
end
if up; out(end + 1, :) = [lo hi]; end
end
