function E = v4_encoding(D, G, T, P)
% V4_ENCODING  regression model of the axon signal on behaviour and task events (ridge, scored on held-out minutes; engine v4_enc_engine, after paper/fig6_model.py).
%   Signals   the population mean (G.pop), every signal-like ROI on its own, the mean of the control blebs; slow drift removed (running median +-150 s), smoothed 0.5 s.
%   Groups    square onset (event kernel -1..10 s) | reward (pump kernel; only pumps that depend on the licking, the others are a function of the onset) |
%             licking (lick rate) | pupil (size and rate) | whisking | face motion (whisker pad) | locomotion (ball; only where the ball log is usable) |
%             grey vs task (one column: grey break between the sub-sessions).  Analog predictors at lags P.enc_lags (axon follows the behaviour < 0, axon leads > 0).
%   Epochs    all | between squares (task time more than 1 s before / 10 s after a square) | grey (grey breaks) | square (0..8 s after the onset); R2 is scored in each.
%   Subsets   full | alone_<group> | minus_<group> (everything but the group) | alone_/minus_ behaviour (pupil, whisk, face, loco, lick) and task (square, reward, grey)
%   Output    E.r2.(subset) epochs x signals (column 1 = population);  E.null.(subset) epochs x shifts of the population signal;  E.ci.(subset) epochs x [lo hi] (bootstrap
%             over the 60 s chunks, population);  E.uniq.(group) = full - minus_group (the part nobody else explains);  E.pred.full / minus_lick (held-out predictions),
%             E.res_nolick = signal - prediction without the licking columns (for v4_lick_predict)
n = v4_num();  dt = G.dt;  nb = G.nb;  tt = G.t(:);  trel = tt - G.e0;
E = struct('ok', false, 'why', '');
%% signals
if P.enc_roi_all; ids = (1:D.nROI).'; else; ids = G.sel(:); end
raw = [G.pop(:).'; G.dff(ids, :)];  lab = ["population"; "ROI " + string(ids)];  kind_s = [0; ones(numel(ids), 1)];  roi_id = [NaN; ids];
if isfield(G, 'bleb') && ~isempty(G.bleb); raw(end + 1, :) = G.bleb.pop(:).';  lab(end + 1) = "control blebs";  kind_s(end + 1) = 2;  roi_id(end + 1) = NaN; end
Kr = size(raw, 1);
Ys = nan(nb, Kr);
for k = 1:Kr; Ys(:, k) = v4_enc_cols('prepare', raw(k, :), 'median', dt, P); end
%% design
lagE = P.enc_lags(1):P.enc_lag_step:P.enc_lags(2) + 1e-9;
blk = struct('key', {}, 'label', {}, 'M', {}, 'analog', {}, 'note', {});
fillb = @(x) fillmissing(double(x(:)), 'linear', 'MaxGap', round(P.enc_fill_s / dt));
prep_b = @(x, kind) v4_enc_cols('prepare', fillb(x), kind, dt, P);
notes = {};
if isfield(G.beh, 'pupil')
    sz = prep_b(G.beh.pupil, 'median');  rate = gradient(sz) / dt;
    blk(end + 1) = struct('key', 'pupil', 'label', 'pupil', 'M', [v4_enc_cols('lag', sz, lagE, dt), v4_enc_cols('lag', rate, lagE, dt)], 'analog', true, 'note', '');
else; notes{end + 1} = 'pupil: no trace'; end
if isfield(G.beh, 'whisk')
    blk(end + 1) = struct('key', 'whisk', 'label', 'whisking', 'M', v4_enc_cols('lag', prep_b(G.beh.whisk, 'median'), lagE, dt), 'analog', true, 'note', '');
else; notes{end + 1} = 'whisking: no trace'; end
if isfield(G.beh, 'pad')
    blk(end + 1) = struct('key', 'face', 'label', 'face motion', 'M', v4_enc_cols('lag', prep_b(G.beh.pad, 'median'), lagE, dt), 'analog', true, 'note', '');
else; notes{end + 1} = 'face motion: no trace'; end
if isfield(G.beh, 'loco')
    blk(end + 1) = struct('key', 'loco', 'label', 'locomotion', 'M', v4_enc_cols('lag', prep_b(G.beh.loco, 'mean'), lagE, dt), 'analog', true, 'note', '');
else; notes{end + 1} = ['locomotion left out: ' G.loco_note]; end
if T.has_lick && numel(T.lick_t) >= 20 && isfield(G.beh, 'lick')
    blk(end + 1) = struct('key', 'lick', 'label', 'licking', 'M', v4_enc_cols('lag', v4_enc_cols('prepare', G.beh.lick(:), 'mean', dt, P), lagE, dt), 'analog', true, 'note', '');
else; notes{end + 1} = 'licking: no spout'; end
i0 = floor((T.on - G.e0) / dt);  i0 = i0(i0 >= 0 & i0 < nb);
if numel(i0) >= 3
    blk(end + 1) = struct('key', 'square', 'label', 'square onset', 'M', v4_enc_cols('event', i0, nb, P.enc_sq_kernel, dt), 'analog', false, 'note', '');
end
if T.has_lick
    dep = isfinite(T.rew_t) & ismember(T.rew_kind, [3 4]);              % pumps that depend on the licking (kinds 1 / 2 are a function of the square onset)
    r0 = floor((T.rew_t(dep) - G.e0) / dt);  r0 = r0(r0 >= 0 & r0 < nb);
    if numel(r0) >= 10
        blk(end + 1) = struct('key', 'reward', 'label', 'reward (pump)', 'M', v4_enc_cols('event', r0, nb, P.enc_pump_kernel, dt), 'analog', false, 'note', '');
    else
        notes{end + 1} = sprintf('reward: %d pumps that depend on the licking (needs 10), no column', numel(r0));
    end
end
mtask = false(nb, 1);  mgrey = false(nb, 1);
for b = 1:numel(T.sub_t0); mtask(tt >= T.sub_t0(b) & tt <= T.sub_t1(b)) = true; end
for b = 1:numel(T.brk); mgrey(tt >= T.brk(b).t0 & tt <= T.brk(b).t1) = true; end
if any(mgrey)
    blk(end + 1) = struct('key', 'grey', 'label', 'grey vs task', 'M', double(mgrey), 'analog', false, 'note', '');
else; notes{end + 1} = 'grey vs task: no grey break of >= 20 s'; end
if isempty(blk); E.why = 'no predictors';  return; end
cols = struct();  X = [];  an = false(1, 0);
for i = 1:numel(blk)
    a = size(X, 2);  X = [X, blk(i).M];  cols.(blk(i).key) = a + (1:size(blk(i).M, 2));  an = [an, repmat(blk(i).analog, 1, size(blk(i).M, 2))]; %#ok<AGROW>
end
keys = {blk.key};  labels = {blk.label};
%% usable rows, epochs
use = isfinite(Ys(:, 1)) & all(isfinite(X), 2) & trel >= P.enc_first_s;
if nnz(use) * dt < P.enc_min_usable_min * 60
    E.why = sprintf('%.1f min usable (needs %g)', nnz(use) * dt / 60, P.enc_min_usable_min);  E.notes = notes;  return;
end
mu = mean(X(use, an), 1);  sd = std(X(use, an), 1, 1);  sd(~(sd > 1e-12)) = 1;
X(:, an) = (X(:, an) - mu) ./ sd;  X(~use, :) = 0;
msq = false(nb, 1);  mnear = false(nb, 1);
s1 = floor((T.on - G.e0) / dt) + 1;
for i = 1:numel(s1)
    msq(max(1, s1(i)):min(nb, s1(i) + round(P.enc_sq_len_s / dt) - 1)) = true;
    mnear(max(1, s1(i) - round(1 / dt)):min(nb, s1(i) + round(10 / dt))) = true;
end
ep_all = struct('all', use, 'between', use & mtask & ~mnear & ~mgrey, 'grey', use & mgrey, 'square', use & msq & mtask, 'rest', use & ((mtask & ~mnear) | mgrey));
en = fieldnames(ep_all);  sec = structfun(@(m) nnz(m) * dt, ep_all);
shown = {};  for i = 1:numel(en); if ~strcmp(en{i}, 'rest') && (sec(i) >= P.enc_min_epoch_s || strcmp(en{i}, 'all')); shown{end + 1} = en{i}; end; end %#ok<AGROW>
%% signals on the usable rows
keepK = true(1, Kr);
for k = 2:Kr; if mean(~isfinite(Ys(use, k))) > 0.01; keepK(k) = false; end; end
Yr = Ys(:, keepK);  Kreal = size(Yr, 2);  lab = lab(keepK);  kind_s = kind_s(keepK);  roi_id = roi_id(keepK);
Yr(~isfinite(Yr)) = 0;  Yr(~use, :) = 0;
r_use = find(use);  lo = round(P.enc_min_shift_s / dt);
rs = RandStream('mt19937ar', 'Seed', 7 + sum(double(char(D.session))));
nsh = P.enc_n_null;  Yn = zeros(nb, 0);  Yq = zeros(nb, 0);
ir = find(kind_s == 1).';
if numel(r_use) > 2 * lo + 10
    sh = randi(rs, [lo, numel(r_use) - lo], nsh, 1);
    Yn = zeros(nb, nsh);
    for j = 1:nsh; Yn(r_use, j) = circshift(Yr(r_use, 1), sh(j)); end
    Yq = zeros(nb, numel(ir) * P.enc_n_null_roi);                  % chance of the single axons: every ROI shifted against the design P.enc_n_null_roi times
    for a = 1:P.enc_n_null_roi
        for q = 1:numel(ir); Yq(r_use, (a - 1) * numel(ir) + q) = circshift(Yr(r_use, ir(q)), randi(rs, [lo, numel(r_use) - lo])); end
    end
end
%% subsets
p = size(X, 2);  allc = 1:p;
sub = struct('full', allc);
for i = 1:numel(keys)
    sub.(['alone_' keys{i}]) = cols.(keys{i});
    if numel(keys) > 1; sub.(['minus_' keys{i}]) = setdiff(allc, cols.(keys{i})); end
end
cls = struct('behaviour', {intersect(keys, {'lick', 'pupil', 'whisk', 'face', 'loco'}, 'stable')}, 'task', {intersect(keys, {'square', 'reward', 'grey'}, 'stable')});
for c = fieldnames(cls).'
    kk = cls.(c{1});
    if numel(kk) >= 2 && numel(kk) < numel(keys)
        cc = cell2mat(cellfun(@(k) cols.(k), kk, 'UniformOutput', false));
        sub.(['alone_' c{1}]) = cc;  sub.(['minus_' c{1}]) = setdiff(allc, cc);
    end
end
%% fit
F = v4_enc_folds(use, dt, P);
keep = {'full'};  if isfield(sub, 'minus_lick'); keep{end + 1} = 'minus_lick'; end
t0 = tic;
R = v4_enc_engine(X, [Yr, Yn, Yq], ep_all, sub, F, P, keep, Kreal, 'rest');
E.ok = true;  E.why = '';  E.notes = notes;
E.keys = keys;  E.labels = labels;  E.cols = cols;  E.n_cols = structfun(@numel, cols);  E.p = p;
E.series = lab;  E.kind = kind_s;  E.k_real = Kreal;  E.roi = roi_id;
E.epochs = shown;  E.epoch_s = sec(ismember(en, shown)).';  E.epoch_all = en;
E.subsets = fieldnames(sub).';  E.n_null = size(Yn, 2);  E.n_outer = F.n_outer;  E.seconds = nnz(use) * dt;
E.t = tt;  E.use = use;  E.masks = ep_all;
ie = find(ismember(en, shown));
E.r2 = struct();  E.null = struct();  E.null_roi = struct();  E.ci = struct();  E.alpha = struct();
for i = 1:numel(E.subsets)
    nm = E.subsets{i};  Rn = R.(nm);
    E.r2.(nm) = Rn.r2(ie, 1:Kreal);
    E.null.(nm) = Rn.r2(ie, Kreal + (1:size(Yn, 2)));
    E.null_roi.(nm) = Rn.r2(ie, Kreal + size(Yn, 2) + 1:end);
    E.ci.(nm) = cell2mat(arrayfun(@(e) boot_r2(Rn.part, e, P.enc_n_boot, 3), ie(:), 'UniformOutput', false));
    E.alpha.(nm) = exp(mean(log(Rn.alpha(isfinite(Rn.alpha(:, 1)), 1))));
end
E.uniq = struct();  E.uniq_null = struct();
if numel(keys) > 1
    for i = 1:numel(keys)
        E.uniq.(keys{i}) = E.r2.full - E.r2.(['minus_' keys{i}]);
        E.uniq_null.(keys{i}) = E.null.full - E.null.(['minus_' keys{i}]);
    end
end
E.Y = Ys(:, keepK);  E.Y(~use, :) = NaN;
E.pred = struct('full', R.full.pred);
if isfield(R, 'minus_lick'); E.pred.minus_lick = R.minus_lick.pred;  E.res_nolick = E.Y - R.minus_lick.pred;  E.res_nolick(~use, :) = NaN; end
E.beh = struct();                                                          % prepared behaviour for the example panel (z-scored over the usable rows)
for k = {'pupil', 'whisk', 'pad', 'loco'}
    if isfield(G.beh, k{1}); v = prep_b(G.beh.(k{1}), 'median');  v(~use) = NaN;  E.beh.(k{1}) = (v - mean(v, 'omitnan')) / std(v, 'omitnan'); end
end
if isfield(G.beh, 'lick'); E.beh.lick = G.beh.lick(:); end
E.seconds_fit = toc(t0);
%% table of the whole recording (population signal; single axons = the signal-like ROIs)
nmk = [keys, intersect({'behaviour', 'task'}, cellfun(@(f) erase(f, 'alone_'), E.subsets(startsWith(E.subsets, 'alone_')), 'UniformOutput', false), 'stable')];
lbk = [labels, intersect({'all behaviour', 'all task events'}, {'all behaviour', 'all task events'})];
lbk = lbk(1:numel(nmk));  if numel(nmk) > numel(keys); lbk(numel(keys) + 1:end) = strrep(strrep(nmk(numel(keys) + 1:end), 'behaviour', 'all behaviour'), 'task', 'all task events'); end
T_ = table('Size', [numel(nmk) + 1, 8], 'VariableTypes', repmat({'double'}, 1, 8), 'VariableNames', {'alone', 'alone_chance', 'unique', 'unique_chance', 'ci_lo', 'ci_hi', 'axons_above_chance', 'axon_median_alone'}, 'RowNames', [lbk, {'all together'}]);
for i = 1:numel(nmk) + 1
    if i <= numel(nmk); fld = ['alone_' nmk{i}]; else; fld = 'full'; end
    T_.alone(i) = E.r2.(fld)(1, 1);  T_.alone_chance(i) = prctile(E.null.(fld)(1, :), 95);  T_.ci_lo(i) = E.ci.(fld)(1, 1);  T_.ci_hi(i) = E.ci.(fld)(1, 2);
    T_.axons_above_chance(i) = mean(E.r2.(fld)(1, E.kind == 1) > prctile(E.null_roi.(fld)(1, :), 95));  T_.axon_median_alone(i) = median(E.r2.(fld)(1, E.kind == 1));
    if i <= numel(keys) && isfield(E.uniq, nmk{i}); T_.unique(i) = E.uniq.(nmk{i})(1, 1);  T_.unique_chance(i) = prctile(E.uniq_null.(nmk{i})(1, :), 95); else; T_.unique(i) = NaN;  T_.unique_chance(i) = NaN; end
end
E.tbl = T_;
print_summary(D, E, P);
end

function ci = boot_r2(part, e, nboot, seed)
p = squeeze(part(:, e, :));  p = p(p(:, 3) > 0, :);
if size(p, 1) < 4; ci = [NaN NaN]; return; end
rs = RandStream('mt19937ar', 'Seed', seed);
k = randi(rs, size(p, 1), size(p, 1), nboot);
r = 1 - sum(reshape(p(k, 1), size(k)), 1) ./ sum(reshape(p(k, 2), size(k)), 1);
ci = prctile(r, [2.5 97.5]);
end

function print_summary(D, E, P)
fprintf('\n%s: regression of the axon signal (%d columns, %d outer folds, %.0f s usable, fitted in %.0f s)\n', D.short, E.p, E.n_outer, E.seconds, E.seconds_fit);
for i = 1:numel(E.notes); fprintf('  note: %s\n', E.notes{i}); end
fprintf('  population signal, held-out R2 (chance = 95th percentile of %d shifted signals); unique = lost when the group is removed\n', E.n_null);
fprintf('  %-14s', '');  fprintf('%-22s', E.epochs{:});  fprintf('\n');
nm_list = [{'full'}, cellfun(@(k) ['alone_' k], E.keys, 'UniformOutput', false)];
for c = {'behaviour', 'task'}; if isfield(E.r2, ['alone_' c{1}]); nm_list{end + 1} = ['alone_' c{1}]; end; end %#ok<AGROW>
for i = 1:numel(nm_list)
    nm = nm_list{i};  lbl = ['alone: ' strrep(nm, 'alone_', '')];
    [~, j] = ismember(strrep(nm, 'alone_', ''), E.keys);  if j > 0; lbl = ['alone: ' E.labels{j}]; end
    if strcmp(nm, 'full'); lbl = 'all together'; end
    fprintf('  %-22s', lbl(1:min(end, 22)));
    for e = 1:numel(E.epochs)
        ch = prctile(E.null.(nm)(e, :), 95);
        fprintf('%+6.3f (ch %+.3f)    ', E.r2.(nm)(e, 1), ch);
    end
    fprintf('\n');
end
if ~isempty(fieldnames(E.uniq))
    for i = 1:numel(E.keys)
        fprintf('  %-22s', ['unique: ' E.labels{i}]);
        for e = 1:numel(E.epochs)
            ch = prctile(E.uniq_null.(E.keys{i})(e, :), 95);
            fprintf('%+6.3f (ch %+.3f)    ', E.uniq.(E.keys{i})(e, 1), ch);
        end
        fprintf('\n');
    end
end
ib = find(E.kind == 2, 1);
if ~isempty(ib); fprintf('  control blebs, full model R2 (all epochs): %+.3f\n', E.r2.full(1, ib)); end
fprintf('  signal-like ROIs, full model R2 (all epochs): median %.3f, range %.3f..%.3f\n', median(E.r2.full(1, E.kind == 1)), min(E.r2.full(1, E.kind == 1)), max(E.r2.full(1, E.kind == 1)));
end
