% miss_pupil: is the pupil smaller on strict misses than on hits, and does it account for the axon dip?  -> plots/miss_trials/miss_pupil.mat
%   From miss_scan.mat (0.2 s grid).  pupil = session z-score of the pupil area (bad frames left out).
%   level = not baseline-subtracted;  change = minus the trial's own -3..-0.5 s.
repo = 'C:\Users\rbondarenko\projects\2P_Scripts';
adir = fullfile(repo, 'axon analysis', 'plots', 'miss_trials');
load(fullfile(adir, 'miss_scan.mat'), 'ALL');
keys = {'AnimalRB24_261104_1540', 'AnimalRB24_261105_1423', 'AnimalRB24_261105_1520', 'AnimalRB24_261106_1317', 'AnimalRB24_261109_1506', ...
        'AnimalRB24_261111_1452', 'AnimalRB24_261111_1626', 'AnimalRB23_261112_1746'};
rng(0);  NP = 10000;
E = struct();  E.sessions = keys;
rel = ALL.(keys{1}).R.hit.relg(:);  E.t = rel;
pool = struct('amp', [], 'miss', [], 'rec', [], 'sub', [], 'pre', [], 'ev', [], 'late', [], 'whisk', []);
fprintf('pupil, session SD units.  p = hit / miss labels shuffled within sub-sessions\n');
for s = 1:numel(keys)
    A = ALL.(keys{s});  H = A.R.hit;  M = A.R.nolick03;
    lev = @(S) S.beh.pupil + S.pre.pupil;                              % time x trial, level
    lv = {lev(H), lev(M)};
    w = rel >= 0 & rel <= 3;  wl = rel >= 1 & rel <= 4;
    pre = [H.pre.pupil, M.pre.pupil].';  ev = [H.ev.pupil, M.ev.pupil].';
    during = pre + ev;
    late = [mean(H.beh.pupil(wl, :), 1, 'omitnan'), mean(M.beh.pupil(wl, :), 1, 'omitnan')].';
    miss = [false(H.n, 1); true(M.n, 1)];
    idx = [H.idx(:); M.idx(:)];  sub = A.info.sub(idx);  sub = sub(:);
    for g = 1:2
        E.(['trace_level_' num2str(g)])(:, s) = mean(lv{g}, 2, 'omitnan');
        E.(['sem_level_' num2str(g)])(:, s) = std(lv{g}, 0, 2, 'omitnan') ./ sqrt(sum(isfinite(lv{g}), 2));
    end
    vals = {pre, during, ev, late};  nm = {'pre', 'during', 'change', 'change_late'};
    out = '';
    for v = 1:4
        x = vals{v};  ok = isfinite(x);
        obs = mean(x(miss & ok)) - mean(x(~miss & ok));
        nul = zeros(NP, 1);
        for i = 1:NP
            p = miss;
            for b = unique(sub).'; j = find(sub == b); p(j) = miss(j(randperm(numel(j)))); end
            nul(i) = mean(x(p & ok)) - mean(x(~p & ok));
        end
        pv = (1 + sum(abs(nul) >= abs(obs))) / (1 + NP);
        E.([nm{v} '_hit'])(s) = mean(x(~miss & ok));  E.([nm{v} '_miss'])(s) = mean(x(miss & ok));  E.([nm{v} '_p'])(s) = pv;
        out = [out, sprintf(' | %s: hit %+.2f miss %+.2f (p %.3f)', nm{v}, E.([nm{v} '_hit'])(s), E.([nm{v} '_miss'])(s), pv)]; %#ok<AGROW>
    end
    E.n_hit(s) = H.n;  E.n_miss(s) = M.n;
    E.trial_pre{s} = pre;  E.trial_during{s} = during;  E.trial_miss{s} = miss;      % one value per trial, for the dot panels
    E.trial_ev{s} = ev;  E.trial_sub{s} = sub;  E.trial_amp{s} = [H.pop_amp(:); M.pop_amp(:)];
    fprintf('    trials with a pupil value: before %d, during %d of %d\n', sum(isfinite(pre)), sum(isfinite(during)), numel(pre));
    amp = [H.pop_amp(:); M.pop_amp(:)];
    fprintf('%-22s n %2d/%2d%s\n', erase(keys{s}, 'Animal'), H.n, M.n, out);
    ok = isfinite(amp) & isfinite(ev);
    E.r_change(s) = corr(amp(ok), ev(ok));  ok = isfinite(amp) & isfinite(pre);  E.r_pre(s) = corr(amp(ok), pre(ok));
    if s <= 3
        pool.amp = [pool.amp; amp];  pool.miss = [pool.miss; miss];  pool.rec = [pool.rec; s * ones(numel(amp), 1)];  pool.sub = [pool.sub; 100 * s + sub];
        pool.pre = [pool.pre; pre];  pool.ev = [pool.ev; ev];  pool.late = [pool.late; late];  pool.whisk = [pool.whisk; [H.ev.whisk, M.ev.whisk].'];
    end
end
fprintf('\ncorrelation across trials with the axon response (1540 1423 1520 | others): pupil change%s | pupil before%s\n', sprintf(' %+.2f', E.r_change), sprintf(' %+.2f', E.r_pre));

%% how much of the axon miss - hit difference is left once each trial's pupil is in the model (three recordings pooled, one offset and one set of slopes per recording)
models = {'nothing', {}; 'pupil before', {'pre'}; 'pupil change', {'ev'}; 'pupil before + change', {'pre', 'ev'}; 'whisking change', {'whisk'}; 'whisking + pupil', {'whisk', 'pre', 'ev'}};
ok = isfinite(pool.amp) & isfinite(pool.pre) & isfinite(pool.ev) & isfinite(pool.whisk);
fprintf('\naxon response, miss minus hit (dF/F), %d trials (%d misses), same trials in every model\n', sum(ok), sum(pool.miss(ok)));
for m = 1:size(models, 1)
    X = [];
    for r = 1:3
        in = double(pool.rec == r);  X = [X, in];
        for c = models{m, 2}; X = [X, in .* fill0(pool.(c{1}))]; end %#ok<AGROW>
    end
    y = pool.amp(ok);  Xo = X(ok, :);  mi = double(pool.miss(ok));  su = pool.sub(ok);
    coef = @(lab) [Xo, lab] \ y;
    b = coef(mi);  obs = b(end);
    nul = zeros(NP, 1);
    for i = 1:NP
        p = mi;  for bb = unique(su).'; j = find(su == bb); p(j) = mi(j(randperm(numel(j)))); end
        b = coef(p);  nul(i) = b(end);
    end
    pv = (1 + sum(abs(nul) >= abs(obs))) / (1 + NP);
    E.adj_val(m) = obs;  E.adj_p(m) = pv;  E.adj_lo(m) = prctile(nul, 2.5);  E.adj_hi(m) = prctile(nul, 97.5);
    fprintf('  adjusted for %-22s %+.3f (p %.3f)\n', models{m, 1}, obs, pv);
end
E.models = models(:, 1).';

%% per recording: axon miss - hit as it is, and at the same pupil change (one common slope); p by shuffling the labels within sub-sessions
fprintf('\nper recording, axon response miss minus hit (dF/F)\n');
for s = 1:numel(keys)
    x = E.trial_ev{s};  y = E.trial_amp{s};  ok = isfinite(x) & isfinite(y);
    x = x(ok);  y = y(ok);  mi = double(E.trial_miss{s}(ok));  su = E.trial_sub{s}(ok);
    designs = {ones(numel(y), 1), [ones(numel(y), 1), x]};  obs = [0 0];  pv = [0 0];
    for m = 1:2
        coef = @(lab) [designs{m}, lab] \ y;
        b = coef(mi);  obs(m) = b(end);  nul = zeros(NP, 1);
        for i = 1:NP
            p = mi;  for bb = unique(su).'; j = find(su == bb); p(j) = mi(j(randperm(numel(j)))); end
            b = coef(p);  nul(i) = b(end);
        end
        pv(m) = (1 + sum(abs(nul) >= abs(obs(m)))) / (1 + NP);
    end
    E.rec_raw(s) = obs(1);  E.rec_raw_p(s) = pv(1);  E.rec_adj(s) = obs(2);  E.rec_adj_p(s) = pv(2);
    fprintf('  %-22s r(pupil change, axons) %+.2f | as it is %+.3f (p %.3f) | at the same pupil change %+.3f (p %.3f) | pupil change range %+.1f .. %+.1f, axon %+.2f .. %+.2f\n', ...
        erase(keys{s}, 'Animal'), E.r_change(s), obs(1), pv(1), obs(2), pv(2), min(x), max(x), min(y), max(y));
end
save(fullfile(adir, 'miss_pupil.mat'), '-struct', 'E', '-v7');

function v = fill0(v)
v(~isfinite(v)) = 0;
end
