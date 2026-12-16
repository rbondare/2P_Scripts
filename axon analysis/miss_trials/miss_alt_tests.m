% miss_alt_tests: other explanations of the lower axon level at miss squares (3 recordings with a drop)
%   1 common mode: the same response in the noise-like ROIs and in the control blebs (1423, 1520 have picked blebs)
%   2 state before the square: 30 s high-passed axon level 8-5, 5-3, 3-0.5 s before the onset, miss minus hit
%   3 trial history: wait length, time-outs, previous outcome, trials since the last hit, time since the last pump, position in the session; do they differ for misses
%     and does the miss coefficient survive adjusting for them (together with the trial's behaviour)?
%   4 who falls first: latency of the half-way point to the minimum of the miss-aligned mean of axon, whisking, face, pupil, ball (bootstrap over trials)
repo = 'C:\Users\rbondarenko\projects\2P_Scripts';
addpath(fullfile(repo, 'axon analysis', 'v4_functions'), repo, fullfile(repo, 'analysis_functions'), fullfile(repo, 'axon analysis'));
adir = fullfile(repo, 'axon analysis', 'plots', 'miss_trials');
P = v4_defaults();
P.run_matched = false;  P.n_rel = 0;  P.save_figs = false;  P.dff_source = 'best';  P.roi_set = 'signal';  P.reward_rule = 'after_first_lick';
P.stim_win.square = [-5 12];  P.stim_base.square = [-3 -0.5];  P.stim_resp.square = [0 3];
sessions = {'AnimalRB24_261104_1540', 'AnimalRB24_261105_1423', 'AnimalRB24_261105_1520'};
if exist('only', 'var') && ~isempty(only); sessions = only; end
n = v4_num();
AL = struct();
for si = 1:numel(sessions)
    session = sessions{si};  key = matlab.lang.makeValidName(session);
    fprintf('\n=================== %s ===================\n', session);
    Q = P;  if ~ismember(session, {'AnimalRB24_261105_1423', 'AnimalRB24_261105_1520'}); Q.blebs = 'off'; end
    D = v4_load(session, Q);  T = v4_task(D, Q);  G = v4_signals(D, Q);  G = v4_lick_signals(D, G, T, Q);  G = v4_blebs(D, G, Q);
    D.X.on_t = T.on;  dt = G.dt;
    on_key = repmat("square", T.n, 1);  spans = [T.sub_t0, T.sub_t1];
    R = v4_stim(D, G, Q, T.on, on_key, T.sub, spans);  S = R.square;
    hit = isfinite(T.first_lick);  miss = ~hit;
    A = struct();
    %% 1 common mode
    noise = ~G.sig(:);
    amp = S.amp;
    A.sig = [mean(mean(amp(G.sel, miss), 1, 'omitnan')), mean(mean(amp(G.sel, hit), 1, 'omitnan'))];
    A.noise = [mean(mean(amp(noise, miss), 1, 'omitnan')), mean(mean(amp(noise, hit), 1, 'omitnan'))];
    A.n_noise = sum(noise);
    pn = mean(amp(noise, :), 1, 'omitnan');  ps = mean(amp(G.sel, :), 1, 'omitnan');
    A.noise_se = [std(pn(miss), 'omitnan') / sqrt(sum(miss)), std(pn(hit), 'omitnan') / sqrt(sum(hit))];
    A.sig_se = [std(ps(miss), 'omitnan') / sqrt(sum(miss)), std(ps(hit), 'omitnan') / sqrt(sum(hit))];
    A.bleb = [NaN NaN];
    if ~isempty(S.bleb)
        rel = S.rel(:);  ba = mean(S.bleb(rel >= 0 & rel <= 3, :), 1, 'omitnan');  A.bleb = [mean(ba(miss), 'omitnan'), mean(ba(hit), 'omitnan')];  A.n_bleb = G.bleb.n;
    end
    fprintf('1 common mode (response 0-3 s, dF/F):  signal-like miss %+.3f (SEM %.3f) hit %+.3f | noise-like (%d ROIs) miss %+.3f (SEM %.3f) hit %+.3f | blebs miss %+.3f hit %+.3f\n', ...
        A.sig(1), A.sig_se(1), A.sig(2), A.n_noise, A.noise(1), A.noise_se(1), A.noise(2), A.bleb);
    %% 2 state before the square
    x = G.pop - n.nsmooth(G.pop, Q.hp_s / dt);
    wins = [-8 -5; -5 -3; -3 -0.5];
    pre = nan(T.n, size(wins, 1));
    for k = 1:size(wins, 1)
        i1 = floor((T.on + wins(k, 1) - G.e0) / dt) + 1;  i2 = floor((T.on + wins(k, 2) - G.e0) / dt);
        for t = 1:T.n; if i1(t) >= 1 && i2(t) <= numel(x); pre(t, k) = mean(x(i1(t):i2(t)), 'omitnan'); end; end
    end
    A.pre = [mean(pre(miss, :), 1, 'omitnan') - mean(pre(hit, :), 1, 'omitnan')];
    A.pre_se = sqrt(std(pre(miss, :), 0, 1, 'omitnan') .^ 2 / sum(miss) + std(pre(hit, :), 0, 1, 'omitnan') .^ 2 / sum(hit));
    A.pre_miss = mean(pre(miss, :), 1, 'omitnan');  A.pre_hit = mean(pre(hit, :), 1, 'omitnan');
    fprintf('2 axon level before the square, miss minus hit (-8..-5 / -5..-3 / -3..-0.5 s): %s (SEM %s)\n', sprintf('%+.3f ', A.pre), sprintf('%.3f ', A.pre_se));
    %% 3 trial history
    trial = (1:T.n).';  wait = T.on - T.tr0;  nto = double(T.n_to(:));
    prev_hit = [0.5; double(hit(1:end - 1))];
    since_hit = zeros(T.n, 1);  c = 0;  for t = 1:T.n; since_hit(t) = c; if hit(t); c = 0; else; c = c + 1; end; end
    tsr = nan(T.n, 1);  for t = 2:T.n; pr = T.rew_t(1:t - 1);  pr = pr(isfinite(pr)); if ~isempty(pr); tsr(t) = T.on(t) - max(pr); end; end
    tsr(isnan(tsr)) = median(tsr, 'omitnan');
    frac = trial / T.n;
    H = [wait, nto, prev_hit, since_hit, tsr, frac];  hn = {'wait length (s)', 'time-outs in the wait', 'previous trial hit', 'trials since last hit', 'time since last pump (s)', 'position in session'};
    A.hist_miss = mean(H(miss, :), 1, 'omitnan');  A.hist_hit = mean(H(hit, :), 1, 'omitnan');  A.hn = hn;
    A.hist_t = arrayfun(@(j) welch_t(H(miss, j), H(hit, j)), 1:size(H, 2));
    for j = 1:size(H, 2); fprintf('   %-26s miss %7.2f  hit %7.2f  (t %+.1f)\n', hn{j}, A.hist_miss(j), A.hist_hit(j), A.hist_t(j)); end
    A.pre_tr = pre;  A.H = H;  A.amp = S.pop_amp(:);  A.miss = miss;  A.sub = T.sub;
    A.ev = [S.ev.whisk(:), S.ev.pad(:), S.ev.pupil(:), S.ev.loco(:)];
    A.after_miss = [mean(S.pop_amp(miss & prev_hit == 0), 'omitnan'), mean(S.pop_amp(miss & prev_hit == 1), 'omitnan'), sum(miss & prev_hit == 0), sum(miss & prev_hit == 1)];
    fprintf('   miss response after a miss %+.3f (n %d), after a hit %+.3f (n %d)\n', A.after_miss(1), A.after_miss(3), A.after_miss(2), A.after_miss(4));
    AL.(key) = A;
    if ~isempty(D.extras); fprintf('   body channels: %s\n', strjoin(cellstr(string(D.extras.body_names(:))).', ', ')); end
end

%% 3b: adjusted miss coefficient, pooled over the three recordings (recording-specific intercepts, covariates z-scored per recording)
ks = fieldnames(AL);
sets = {'none', 'behaviour', 'history', 'behaviour + history'};
rng(3);  nperm = 3000;
fprintf('\n3 miss coefficient (dF/F), pooled over the three recordings, label permutation inside sub-sessions (%d)\n', nperm);
for si = 1:numel(sets)
    [bm, ~] = fit_set(AL, ks, si, false);
    nul = zeros(nperm, 1);  for p = 1:nperm; nul(p) = fit_set(AL, ks, si, true); end
    fprintf('   %-20s %+.3f  (chance 95%% [%+.3f, %+.3f], p %.4f)\n', sets{si}, bm, prctile(nul, 2.5), prctile(nul, 97.5), (1 + sum(abs(nul) >= abs(bm))) / (nperm + 1));
end

%% 3c: misses after a hit vs after a miss (the dip as a change of state?)
fprintf('\n5 miss trials by the outcome of the trial before (response 0-3 s; axon level -3..-0.5 s before the onset)\n');
resp = [];  prv = [];  prl = [];  sb = [];  rec = [];
for i = 1:numel(ks)
    A = AL.(ks{i});  j = find(A.miss & A.H(:, 3) ~= 0.5);
    resp = [resp; A.amp(j)]; prv = [prv; A.H(j, 3)]; prl = [prl; A.pre_tr(j, 3)]; sb = [sb; A.sub(j) + 100 * i]; rec = [rec; i * ones(numel(j), 1)]; %#ok<AGROW>
    fprintf('   %s: after hit %+.3f (n %d, pre-level %+.3f) | after miss %+.3f (n %d, pre-level %+.3f)\n', ks{i}, mean(A.amp(j(A.H(j, 3) == 1)), 'omitnan'), sum(A.H(j, 3) == 1), mean(A.pre_tr(j(A.H(j, 3) == 1), 3), 'omitnan'), ...
        mean(A.amp(j(A.H(j, 3) == 0)), 'omitnan'), sum(A.H(j, 3) == 0), mean(A.pre_tr(j(A.H(j, 3) == 0), 3), 'omitnan'));
end
for what = {'response', 'pre-level'}
    if strcmp(what{1}, 'response'); v = resp; else; v = prl; end
    d0 = mean(v(prv == 1), 'omitnan') - mean(v(prv == 0), 'omitnan');
    nul = zeros(nperm, 1);
    for p = 1:nperm
        pp = prv;  for u = unique(rec).'; jj = find(rec == u); pp(jj) = prv(jj(randperm(numel(jj)))); end
        nul(p) = mean(v(pp == 1), 'omitnan') - mean(v(pp == 0), 'omitnan');
    end
    fprintf('   pooled %-10s after hit %+.3f (n %d) minus after miss %+.3f (n %d) = %+.3f (chance 95%% [%+.3f, %+.3f], p %.4f)\n', what{1}, mean(v(prv == 1), 'omitnan'), sum(prv == 1), mean(v(prv == 0), 'omitnan'), sum(prv == 0), d0, prctile(nul, 2.5), prctile(nul, 97.5), (1 + sum(abs(nul) >= abs(d0))) / (nperm + 1));
end

%% 4 who falls first (miss-aligned means from miss_scan.mat)
load(fullfile(adir, 'miss_scan.mat'), 'ALL');
names = {'axon', 'whisk', 'pad', 'pupil', 'loco'};
fprintf('\n4 time (s from the square) at which the miss-aligned mean reaches half of its minimum in 0-4 s (baseline -3..-0.5 s; bootstrap over trials, median [2.5 97.5])\n');
rs = RandStream('mt19937ar', 'Seed', 5);  nb_ = 1000;
for si = 1:numel(sessions)
    Sm = ALL.(sessions{si}).R.miss;  relg = Sm.relg(:);  edges = [relg - 0.1; relg(end) + 0.1];
    idx = discretize(Sm.rel(:), edges);  ok = ~isnan(idx);
    ax = nan(numel(relg), Sm.n);  for k = 1:Sm.n; ax(:, k) = accumarray(idx(ok), Sm.pop(ok, k), [numel(relg) 1], @(v) mean(v, 'omitnan'), NaN); end
    TR = struct('axon', ax);  for nm = names(2:end); TR.(nm{1}) = Sm.beh.(nm{1}); end
    fprintf('  %s (%d misses):', ALL.(sessions{si}).info.short, Sm.n);
    LAT = nan(nb_, numel(names));
    for b = 1:nb_
        j = randi(rs, Sm.n, Sm.n, 1);
        for q = 1:numel(names); LAT(b, q) = half_latency(relg, mean(TR.(names{q})(:, j), 2, 'omitnan')); end
    end
    for q = 1:numel(names); fprintf('  %s %.1f [%.1f %.1f]', names{q}, median(LAT(:, q), 'omitnan'), prctile(LAT(:, q), 2.5), prctile(LAT(:, q), 97.5)); end
    d = LAT(:, 1) - LAT(:, 2);
    fprintf(' | axon minus whisking %+.1f [%+.1f %+.1f]\n', median(d, 'omitnan'), prctile(d, 2.5), prctile(d, 97.5));
end
save(fullfile(adir, 'miss_alt_tests.mat'), 'AL', '-v7');

%% ------------------------------------------------------------------------------------------------------------------------------------------------------------------
function t = half_latency(rel, m)
bm = rel >= -3 & rel < -0.5;  m = m - mean(m(bm), 'omitnan');
w = rel >= 0 & rel <= 4;  [mn, k] = min(m(w));  rw = rel(w);  tmin = rw(k);
if ~(mn < 0); t = NaN; return; end
cand = find(rel >= -3 & rel <= tmin & m <= 0.5 * mn, 1);
if isempty(cand); t = NaN; else; t = rel(cand); end
end

function t = welch_t(a, b)
a = a(isfinite(a));  b = b(isfinite(b));
t = (mean(a) - mean(b)) / sqrt(var(a) / numel(a) + var(b) / numel(b));
end

function [bm, b] = fit_set(AL, ks, si, shuffle)
Y = [];  X = [];  m = [];
for i = 1:numel(ks)
    A = AL.(ks{i});  miss = A.miss;
    if shuffle; for u = unique(A.sub).'; j = find(A.sub == u); miss(j) = miss(j(randperm(numel(j)))); end; end
    cols = zeros(numel(A.amp), 0);
    if si == 2 || si == 4; cols = [cols, A.ev]; end
    if si == 3 || si == 4; cols = [cols, A.H]; end
    ok = isfinite(A.amp) & all(isfinite(cols), 2);
    y = A.amp(ok);  y = y - mean(y);  mm = double(miss(ok));  mm = mm - mean(mm);
    if isempty(cols); x = zeros(sum(ok), 0); else; x = cols(ok, :);  x = (x - mean(x, 1)) ./ (std(x, 0, 1) + 1e-9); end
    Y = [Y; y]; X = [X; x]; m = [m; mm]; %#ok<AGROW>
end
b = [m, X] \ Y;  bm = b(1);
end
