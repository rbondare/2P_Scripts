function [ev, tr] = v4_pupil(D, G, P, T)
% V4_PUPIL  pupil dilations and their class.  Detection as pupil_dilation/pupil_events.py; the classes are the 2026-11-27 definition.
%   T      v4_task result for a lick / passive-square recording; leave out or [] for a visual recording
%   tr     diameter trace on the camera clock: t, q (% of the 99.5th percentile), s (0.2 s median), fs;  tr.grey / tr.pause (intervals used, s),
%          tr.min_grey / tr.min_pause (minutes with pupil data), tr.chance.(stimulus) = struct(n_onsets, n_events, expected)
%   ev     table: i / peak (samples), t / t_peak (s), pre (diameter at start, %), rise (%), dur (s), slow, cls, lat (s since the onset of its stimulus),
%          cond (screen condition), still (1 / 0 / NaN)
%   rule   rise from a local low to the next high of >= P.pupil_delta; start = last sample at or below low + P.pupil_onset_frac of the rise; duration >= P.pupil_min_dur
%   cls    "spontaneous"  starts inside a dedicated grey period (spontaneous block, recorded grey before / after looming), from P.pupil_grey_skip_s after its start
%          "task pause"   starts in a pause between the task sub-sessions (screen darker than in the task: kept apart), same skip
%          "flash" / "fff" / "bar" / "loom_expand" / "loom_recede" / "square"
%                         starts within P.pupil_stim_win.(key) after an onset of that stimulus (the most recent one).  Not proof that the stimulus caused it:
%                         compare with tr.chance.(key).expected
%          "other"        everything else (between onsets, around block edges, corridor)
if nargin < 4; T = []; end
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

%% screen periods and stimulus onsets
if isempty(T)
    on = double(X.on_t(:));  key = string(X.on_key(:));  span = reshape(double(X.blk_span), [], 2);
    sp = span(double(X.on_blk(:)), :);                                   % block of every onset
    B = [];  evalc('B = v4_blocks(D, P);');
    m = B.blk.key == "spont";           grey = [B.blk.t0(m), B.blk.t1(m)];
    m = B.blk.grey_pre > 0;             grey = [grey; B.blk.t0(m) - B.blk.grey_pre(m), B.blk.t0(m)];
    m = B.blk.grey_post > 0;            grey = [grey; B.blk.t1(m), B.blk.t1(m) + B.blk.grey_post(m)];
    pause = zeros(0, 2);
else
    on = double(T.on(:));  key = repmat("square", numel(on), 1);
    span = [T.sub_t0(:), T.sub_t1(:)];  sp = span(T.sub(:), :);
    grey = zeros(0, 2);  pause = zeros(0, 2);
    if ~isempty(T.brk); pause = [[T.brk.t0].', [T.brk.t1].']; end
end
ok_on = isfinite(on);  on = on(ok_on);  key = key(ok_on);  sp = sp(ok_on, :);
grey = skip_start(join_(grey), P.pupil_grey_skip_s);
pause = skip_start(join_(pause), P.pupil_grey_skip_s);
inside = @(T_, iv) any(T_(:) >= iv(:, 1).' & T_(:) <= iv(:, 2).', 2);
tr.grey = grey;  tr.pause = pause;
tr.min_grey = sum(inside(t(fin), grey)) / fs / 60;  tr.min_pause = sum(inside(t(fin), pause)) / fs / 60;

%% classes
bkey = string(X.blk_key(:));  bspan = reshape(double(X.blk_span), [], 2);
wo = double(X.WhiskOn(:));
loco_t = [];  loco_v = [];
if G.loco_ok; loco_t = G.t(:);  loco_v = G.speed(:); end
N = height(ev);  cls = repmat("other", N, 1);  cond = strings(N, 1);  still = nan(N, 1);  lat = nan(N, 1);
keys_ = unique(key, 'stable').';
keys_ = keys_(isfield(P.pupil_stim_win, cellstr(keys_)));
for e = 1:N
    Te = ev.t(e);
    if ~isempty(grey) && inside(Te, grey)
        cls(e) = "spontaneous";
    elseif ~isempty(pause) && inside(Te, pause)
        cls(e) = "task pause";
    else
        for k = keys_
            w = P.pupil_stim_win.(char(k));
            d = Te - on(key == k);  d = d(d >= w(1) & d <= w(2));
            if ~isempty(d) && ~(min(d) >= lat(e)); lat(e) = min(d);  cls(e) = k; end        % the most recent onset wins
        end
    end
    in_ = find(bspan(:, 1) <= Te & Te <= bspan(:, 2), 1);
    if ~isempty(in_)
        cond(e) = bkey(in_);
    else
        nx = find(bspan(:, 1) - Te > 0 & bspan(:, 1) - Te <= 45);
        if isempty(nx); cond(e) = "none"; else; [~, m] = min(bspan(nx, 1)); cond(e) = bkey(nx(m)); end
    end
    w = wo(t >= Te - 1 & t < Te + 1.5);
    if numel(wo) == numel(t) && ~isempty(w) && mean(isfinite(w)) >= 0.5
        st = mean(w(isfinite(w))) <= 0.10;
        if st && ~isempty(loco_t)
            v = loco_v(loco_t >= Te - 1 & loco_t <= Te + 1.5);
            if any(isfinite(v)) && mean(v(isfinite(v))) >= 30; st = false; end
        end
        still(e) = st;
    end
end
ev.cls = cls;  ev.lat = lat;  ev.cond = cond;  ev.still = still;

%% how many dilations would fall after each stimulus by chance (onsets shifted within their block)
tr.chance = struct();
free = true(N, 1);
if N > 0
    if ~isempty(grey); free = free & ~inside(ev.t, grey); end
    if ~isempty(pause); free = free & ~inside(ev.t, pause); end
end
te = ev.t(free);
rs = RandStream('mt19937ar', 'Seed', 9);
for k = keys_
    m = key == k;  o = on(m);  s_ = sp(m, :);  w = P.pupil_stim_win.(char(k));
    [u, ~, ic] = unique(s_, 'rows');
    c = zeros(P.pupil_chance_n, 1);
    for it = 1:P.pupil_chance_n
        o2 = o;
        for g = 1:size(u, 1)
            q = ic == g;  dur = u(g, 2) - u(g, 1);
            if ~isfinite(dur) || dur <= 0; continue; end
            o2(q) = u(g, 1) + mod(o(q) - u(g, 1) + (0.2 + 0.6 * rand(rs)) * dur, dur);
        end
        c(it) = sum(any(te - o2.' >= w(1) & te - o2.' <= w(2), 2));
    end
    tr.chance.(char(k)) = struct('n_onsets', numel(o), 'n_events', sum(cls == k), 'expected', mean(c));
end
fprintf('Pupil dilations: %d | spontaneous (grey, %.1f min) %d | task pause (%.1f min) %d | other %d\n', N, tr.min_grey, sum(cls == "spontaneous"), ...
    tr.min_pause, sum(cls == "task pause"), sum(cls == "other"));
for k = keys_
    c = tr.chance.(char(k));  w = P.pupil_stim_win.(char(k));
    fprintf('  after %-12s (%g..%g s of %3d onsets): %3d dilations, %.0f expected by chance\n', k, w, c.n_onsets, c.n_events, c.expected);
end
end

function iv = join_(iv)
% union of intervals [t0 t1]
if isempty(iv); iv = zeros(0, 2); return; end
iv = sortrows(iv);  out = iv(1, :);
for i = 2:size(iv, 1)
    if iv(i, 1) <= out(end, 2) + 1; out(end, 2) = max(out(end, 2), iv(i, 2)); else; out(end + 1, :) = iv(i, :); end %#ok<AGROW>
end
iv = out;
end

function iv = skip_start(iv, s)
if isempty(iv); return; end
iv(:, 1) = iv(:, 1) + s;
iv = iv(iv(:, 2) > iv(:, 1), :);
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
