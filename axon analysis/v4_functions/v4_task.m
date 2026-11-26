function T = v4_task(D, P)
% V4_TASK  trial structure, lick clock, reward rule, lick bouts and lick classes of a square-task recording (task_analysis V1 sections 2-3,
%   task_deep_dive/dd_common, lick_classes).  Passive recordings without a spout: has_lick = false, trials only.
%   T.on / tr0 / st_end / tr1 / sub / lvl / hit / lick_t / lick_tr / bout_on / rew_t / rew_kind / sp_on (licking starts: isolated wait bouts) /
%   T.brk (grey breaks) / T.cls (class of every bout) / T.ev (event times per lick class: spont, grey, hit_on, hit_lick, miss_on)
S = D.S(1);  tca = D.tca;
assert(isfield(S, 'Training') && S.Training == 1 && isfield(S, 'lickData') && isfield(S, 'FrameValid'), 'This script needs one training Stimuli struct (square task) with lickData and FrameValid');
lick_sz = size(S.lickData);
T = struct();
T.has_lick = lick_sz(1) > 0 && lick_sz(2) > 0 && any(isfinite(str2double(S.lickData(:))));
nTr = size(S.TimeStimulusFrame, 2);  n_rec = nTr;
if T.has_lick && lick_sz(2) < nTr; nTr = lick_sz(2); end
sub = ceil((1:nTr).' / S.trials);
Fi = S.Frameinfo;
n_w1 = size(Fi.frame_count_wait1, 1);  n_st = size(Fi.frame_count_stim, 1);  n_w2 = size(Fi.frame_count_wait2, 1);
rows_st = n_w1 + (1:n_st);  rows_w2 = n_w1 + n_st + (1:n_w2);
FT = S.TimeStimulusFrame;  FV = S.FrameValid & isfinite(FT);
tr0 = nan(nTr, 1);  on = tr0;  st_end = tr0;  tr1 = tr0;  fr_dt = tr0;
for t = 1:nTr
    i0 = find(FV(:, t), 1);  js = rows_st(FV(rows_st, t));  jw = rows_w2(FV(rows_w2, t));
    if isempty(i0) || isempty(js) || isempty(jw); continue; end
    fr_dt(t) = median(diff(FT(js, t)));
    tr0(t) = FT(i0, t);  on(t) = FT(js(1), t);  st_end(t) = FT(js(end), t) + fr_dt(t);  tr1(t) = FT(jw(end), t) + fr_dt(t);
end
assert(~any(isnan(on)), 'some trials have no valid stimulus frames');
T.n = nTr;  T.n_rec = n_rec;  T.sub = sub;  T.tr0 = tr0;  T.on = on;  T.st_end = st_end;  T.tr1 = tr1;
T.sub_t0 = accumarray(sub, tr0, [], @min);  T.sub_t1 = accumarray(sub, tr1, [], @max);
T.waits = S.waitTimes(1:nTr, :);
n_to = S.timeoutHistory(:);  T.n_to = n_to(1:nTr);
%% reward rule, per trial
sp = S.specParams;
T.rdel = sp.RewardDelay;  T.rmode = sp.RewardMode;  lvl_s = sp.level;
has_lh = isfield(S, 'levelHistory') && numel(S.levelHistory) >= nTr;
if has_lh; T.lvl = double(S.levelHistory(1:nTr)); else; T.lvl = lvl_s * ones(1, nTr); end
T.lvl = T.lvl(:);
T.lvl_gui = lvl_s;  if isfield(S, 'level'); T.lvl_gui = S.level; end
T.lw = [S.lickWindowMin S.lickWindowMax];
T.contrast = NaN;  if isfield(sp, 'StimulusContrast'); T.contrast = sp.StimulusContrast; end
%% licks on the 2P clock
lick_t = zeros(0, 1);  lick_tr = zeros(0, 1);  T.clock_note = 'no lick data';
if T.has_lick
    rf1 = str2double(S.redFrames(1, 1:nTr)).' / 1000;  rf2 = nan(nTr, 1);
    if size(S.redFrames, 1) > 1; for t = 1:nTr; if ~isempty(S.redFrames{2, t}); rf2(t) = str2double(S.redFrames{2, t}) / 1000; end; end; end
    if sum(rf1 > 1) >= 5
        rf_use = rf1;  ok = isfinite(rf1);
        for it = 1:8
            tol = 0.2;  if it > 3; tol = 0.03; end
            pf = polyfit(tr0(ok), rf_use(ok), 1);
            r1 = rf1 - polyval(pf, tr0);  r2 = rf2 - polyval(pf, tr0);
            rf_use = rf1;  sw = isfinite(r2) & abs(r2) < abs(r1);  rf_use(sw) = rf2(sw);
            ok = abs(rf_use - polyval(pf, tr0)) < tol;
        end
        slope = pf(1);  icpt = pf(2);
        dev = 1e3 * (rf_use - polyval(pf, tr0));
        T.clock_note = sprintf('one line fits %d of %d trials within 20 ms (Arduino %.3f %% slow)', sum(abs(dev) <= 20), nTr, 100 * (1 - slope));
    else
        assert(isfield(D.Behav, 'FacePadME'), 'lick log without red-frame anchors needs Behav.FacePadME to find the Arduino clock');
        [icpt, slope, anc] = clock_from_motion(S.lickData, D.X.tcam(:).', double(D.Behav.FacePadME(:)).', tca(end));
        T.clock_note = sprintf('NO red-frame anchors: clock estimated from the face motion at the licks (z %.1f), precision ~0.2 s', anc);
    end
    for t = 1:nTr
        ld = str2double(S.lickData(:, t));  ld = ld(isfinite(ld));
        lick_t = [lick_t; (ld(:) / 1000 - icpt) / slope];  lick_tr = [lick_tr; t * ones(numel(ld), 1)]; %#ok<AGROW>
    end
    [lick_t, o] = sort(lick_t);  lick_tr = lick_tr(o);
    dup = [false; diff(lick_t) < 0.002];  lick_t(dup) = [];  lick_tr(dup) = [];
end
T.lick_t = lick_t;  T.lick_tr = lick_tr;
T.cap = size(S.lickData, 1);
%% bouts
[bon, boff, bn] = find_bouts(lick_t, P.lick_gap_s, P.lick_min_n);
prev = arrayfun(@(a) max([-inf; lick_t(lick_t < a - 1e-6)]), bon);
iso = bon - prev >= P.lick_quiet_s;
T.bout_on = bon;  T.bout_off = boff;  T.bout_n = bn;  T.bout_iso = iso;
[T.rew_t, T.trig_t, T.rew_kind] = reward_times(on, st_end, lick_t, T.lvl, T.rdel, T.rmode, P.reward_rule);
%% per trial
hit = false(nTr, 1);  lat1 = nan(nTr, 1);  cons_on = lat1;  fl = lat1;
for t = 1:nTr
    rel = lick_t - on(t);
    hit(t) = any(rel >= T.lw(1) & rel <= T.lw(2));
    j = find(rel >= T.lw(1) & rel <= P.cons_max_s, 1);  if ~isempty(j); lat1(t) = rel(j); end
    m = lick_tr == t & rel >= T.lw(1) & rel < T.lw(2);
    if any(m); fl(t) = min(lick_t(m)); end
    if any(T.rew_kind(t) == [3 4])
        jb = find(iso & bon <= T.trig_t(t) + 1e-6 & boff >= T.trig_t(t) - 1e-6, 1);
    else
        jb = find(iso & bon - T.rew_t(t) >= T.lw(1) & bon - T.rew_t(t) <= P.cons_max_s, 1);
    end
    if ~isempty(jb); cons_on(t) = bon(jb); end
end
T.hit = hit;  T.lat1 = lat1;  T.cons_on = cons_on;  T.first_lick = fl;
%% grey breaks between the sub-sessions and after the last trial (dd_common)
gaps = tca(find(diff(tca) > 1.5 * median(diff(tca))));
T.brk = struct('t0', {}, 't1', {}, 'kind', {});
nsub = numel(T.sub_t0);
for b = 1:nsub
    tr_in = find(sub == b);  if isempty(tr_in); continue; end
    t_end = T.sub_t1(b);  last = tr_in(end);
    if b < nsub; g = gaps(gaps > t_end - 1);  if ~isempty(g); stop = g(1); else; stop = T.sub_t0(b + 1); end; kind = 'brk';
    else; stop = tca(end); kind = 'tail'; end
    lk = lick_t(lick_tr == last);
    if numel(lk) >= 242; stop = min(stop, max(lk)); end
    if strcmp(kind, 'tail') && nTr < n_rec; continue; end
    t0 = t_end + 0.5;
    if stop - t0 < 20; continue; end
    T.brk(end + 1) = struct('t0', t0, 't1', stop, 'kind', kind);
end
%% lick classes of the bouts
cls = strings(numel(bon), 1);  cls(:) = "other";
seg = zeros(0, 4);                                   % trial, t0, t1, ends in square
for t = 1:nTr
    w = T.waits(t, :);  w = w(w > 0);  if isempty(w); continue; end
    bnd = tr0(t) + [0 cumsum(w)];  bnd(end) = on(t);
    for k = 1:numel(w); seg(end + 1, :) = [t, bnd(k), bnd(k + 1), k == numel(w)]; end %#ok<AGROW>
end
for i = 1:numel(bon)
    x = bon(i);
    jb = find(arrayfun(@(s) x >= s.t0 && x < s.t1, T.brk), 1);
    if ~isempty(jb); cls(i) = string(T.brk(jb).kind); continue; end
    t = find(tr0 <= x, 1, 'last');
    if isempty(t) || x > tr1(t) + 0.5; continue; end
    tau = x - on(t);
    if x < on(t)
        j = find(seg(:, 1) == t & seg(:, 2) <= x + 1e-9 & seg(:, 3) > x, 1);
        if ~isempty(j)
            tte = seg(j, 3) - x;
            if tte > P.wait_ant_s; cls(i) = "wait_early"; elseif seg(j, 4); cls(i) = "ant_sq"; else; cls(i) = "ant_to"; end
        end
    elseif x < on(t) + T.lw(2)
        if tau >= T.lw(1); cls(i) = "win_other"; else; cls(i) = "win_early"; end
    elseif tau < T.lw(2) + 3
        cls(i) = "post_a";
    else
        cls(i) = "post_b";
    end
end
cls(ismember(bon, cons_on(isfinite(cons_on)))) = "rew";
T.cls = cls;
%% events per lick class
ev = struct();
ev.spont = bon(cls == "wait_early");
b = [bon(cls == "brk"); bon(cls == "tail")];
g = zeros(0, 1);
for x = b.'
    j = find(arrayfun(@(s) x >= s.t0 && x < s.t1, T.brk), 1);
    if ~isempty(j) && x - T.brk(j).t0 >= P.grey_min_s; g(end + 1, 1) = x; end %#ok<AGROW>
end
ev.grey = sort(g);
ev.hit_on = on(isfinite(fl));  ev.hit_lick = fl(isfinite(fl));  ev.miss_on = on(~isfinite(fl));
if ~T.has_lick; ev = struct('spont', zeros(0, 1), 'grey', zeros(0, 1), 'hit_on', zeros(0, 1), 'hit_lick', zeros(0, 1), 'miss_on', zeros(0, 1)); end
T.ev = ev;
% licking starts: isolated bouts (no lick for lick_quiet_s before) in the wait period (task_analysis V1 'spontaneous bouts')
sp = zeros(0, 1);
for t = 1:nTr
    jb = find(iso & bon >= tr0(t) + 0.5 & bon <= on(t) - P.spont_margin_s);
    sp = [sp; bon(jb)]; %#ok<AGROW>
end
T.sp_on = sp;
%% printout
fprintf('\nTask: %d trials in %d sub-sessions, GUI level %g (trial levels 1/2/3: %d/%d/%d), contrast %g %%, RewardDelay %g s, lick window %g-%g s\n', ...
    nTr, nsub, T.lvl_gui, sum(T.lvl == 1), sum(T.lvl == 2), sum(T.lvl == 3), T.contrast, T.rdel, T.lw);
if T.rdel > 0 && strcmp(P.reward_rule, 'after_first_lick')
    fprintf('  NOTE: pump %g s after the first lick (reward_rule = after_first_lick) is your statement, NOT confirmed in the rig code\n', T.rdel);
end
if T.has_lick
    k = arrayfun(@(i) sum(T.rew_kind == i), 0:4);
    fprintf('  licks: %d (%s); %d bouts, %d isolated\n  pumps: none %d, at onset %d, onset + delay %d, at first lick %d, first lick + delay %d\n', ...
        numel(lick_t), T.clock_note, numel(bon), sum(iso), k);
    fprintf('  hits %d of %d (%.0f %%) | lick classes: spontaneous wait %d, grey break %d, hit %d, miss %d | grey breaks %d\n', ...
        sum(isfinite(fl)), nTr, 100 * mean(isfinite(fl)), numel(ev.spont), numel(ev.grey), numel(ev.hit_on), numel(ev.miss_on), numel(T.brk));
else
    fprintf('  NO LICK DATA (no spout): lick classes are skipped\n');
end
end

function [on, off, n] = find_bouts(t, gap, min_n)
t = t(:);
if isempty(t); on = zeros(0, 1);  off = on;  n = on;  return; end
ends = [find(diff(t) > gap); numel(t)];  starts = [1; ends(1:end - 1) + 1];
n = ends - starts + 1;  keep = n >= min_n;
on = t(starts(keep));  off = t(ends(keep));  n = n(keep);
end

function [rew_t, trig_t, kind] = reward_times(on_t, st_end, lick_t, lvl_t, rdel, rmode, rule)
% pump time of every trial (the pump TTL is not logged), as axon_analysis_task_analysis_V1
% kind: 0 no pump, 1 at the square onset, 2 onset + RewardDelay (timer), 3 at the first lick, 4 first lick + RewardDelay
n = numel(on_t);  rew_t = nan(n, 1);  trig_t = nan(n, 1);  kind = zeros(n, 1);
if rmode == 0; return; end
for t = 1:n
    j = find(lick_t >= on_t(t) & lick_t <= st_end(t), 1);
    if ~isempty(j); trig_t(t) = lick_t(j); end
    L = lvl_t(t);
    if L == 3
        if isfinite(trig_t(t))
            if rdel > 0 && strcmp(rule, 'after_first_lick'); rew_t(t) = trig_t(t) + rdel; kind(t) = 4; else; rew_t(t) = trig_t(t); kind(t) = 3; end
        end
    elseif L == 1 || L == 2
        if rdel == 0
            rew_t(t) = on_t(t);  kind(t) = 1;
        elseif strcmp(rule, 'after_first_lick') && isfinite(trig_t(t))
            rew_t(t) = trig_t(t) + rdel;  kind(t) = 4;
        elseif strcmp(rule, 'copy_of_code') && isfinite(trig_t(t)) && trig_t(t) - on_t(t) <= rdel
            rew_t(t) = trig_t(t);  kind(t) = 3;
        else
            rew_t(t) = on_t(t) + rdel;  kind(t) = 2;
        end
    else
        rew_t(t) = on_t(t);  kind(t) = 1;
    end
end
end

function [icpt, slope, z] = clock_from_motion(lickData, tcam, fpme, tmax)
% t_Arduino = icpt + slope * t_2P, found from the face-pad motion at the lick times (task_analysis V1)
ld = str2double(lickData(:));  ld = sort(ld(isfinite(ld)) / 1000);
tg = (0:0.02:tmax).';
f = interp1(tcam(isfinite(fpme)), fpme(isfinite(fpme)), tg, 'linear', 'extrap');
f = f - smoothdata(f, 'gaussian', 250);  f = smoothdata(f, 'gaussian', 10);  f = (f - mean(f)) / std(f);
cs = -200:0.1:300;  s = arrayfun(@(c) stat(ld, tg, f, c, 0), cs);
[s0, k] = max(s);  z = (s0 - mean(s)) / std(s);
best = -inf;  icpt = cs(k);  slope = 1;
for b = -0.0010:0.00005:0.0001
    for c = cs(k) - 2:0.05:cs(k) + 2
        v = stat(ld, tg, f, c, b);
        if v > best; best = v;  icpt = c;  slope = 1 + b; end
    end
end
end

function v = stat(ld, tg, f, c, b)
t = (ld - c) / (1 + b);  ok = t > 0 & t < tg(end);
v = mean(interp1(tg, f, t(ok))) * sqrt(nnz(ok));
end
