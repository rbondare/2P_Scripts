function Q = v4_square(D, G, P, T)
% V4_SQUARE  response to the square against pseudo-onsets drawn in the wait periods (task_analysis V1 section 9), all trials and hit / miss.
%   Q.A [ROI x time x trial] on the imaging frames (baseline subtracted), Q.pop [time x trial], Q.null (pseudo-onset test of the population), Q.hit
n_perm = 200;  ps_min_s = 5;  ps_decay_s = 4;  n_ps = 6;
fs = D.fs;  tca = D.tca;
w = P.stim_win.square;  bw = P.stim_base.square;  rw = P.stim_resp.square;
Xs = v4_stim_traces(D, G, setfield(P, 'stim_dt', 'native')); %#ok<SFLD>
nc = round(diff(w) * fs) + 1;  rel = linspace(w(1), w(2), nc);
A = align_trials_to_onsets(T.on, Xs, tca, -w(1), w(2), nc);
A = A - mean(A(:, rel >= bw(1) & rel < bw(2), :), 2, 'omitnan');
pop = reshape(mean(A(G.sel, :, :), 1, 'omitnan'), nc, T.n);
amp = mean(pop(rel >= rw(1) & rel <= rw(2), :), 1, 'omitnan');
% pseudo-onsets in the waits
rs = RandStream('mt19937ar', 'Seed', 1);
ps = zeros(0, 1);
for t = 1:T.n
    lo = T.tr0(t) + ps_min_s - bw(1);  hi = T.on(t) - rw(2) - 0.5;
    if hi > lo; ps = [ps; lo + (hi - lo) * rand(rs, n_ps, 1)]; end %#ok<AGROW>
end
if numel(ps) < 100
    ps = zeros(0, 1);
    for t = 2:T.n
        lo = T.st_end(t - 1) + ps_decay_s - bw(1);  hi = T.on(t) - rw(2) - 0.5;
        if hi > lo; ps = [ps; lo + (hi - lo) * rand(rs, n_ps, 1)]; end %#ok<AGROW>
    end
end
npc = round((rw(2) - bw(1)) * fs) + 1;  tps = linspace(bw(1), rw(2), npc);
popn = mean(Xs(G.sel, :), 1, 'omitnan');
Cps = align_trials_to_onsets(ps, popn, tca, -bw(1), rw(2), npc);
Cps = reshape(Cps, npc, []);
Cps = Cps - mean(Cps(tps >= bw(1) & tps < bw(2), :), 1, 'omitnan');
aps = mean(Cps(tps >= rw(1) & tps <= rw(2), :), 1, 'omitnan');
aps = aps(isfinite(aps));  Cps = Cps(:, all(isfinite(Cps), 1));
nul = zeros(n_perm, 1);  nt = zeros(npc, n_perm);
for b = 1:n_perm
    nul(b) = mean(aps(randi(rs, numel(aps), T.n, 1)));
    nt(:, b) = mean(Cps(:, randi(rs, size(Cps, 2), T.n, 1)), 2);
end
obs = mean(amp, 'omitnan');
Q = struct('rel', rel, 'A', A, 'pop', pop, 'amp', amp, 'hit', T.hit(:).', 'tps', tps, 'band', prctile(nt, [2.5 97.5], 2).', ...
    'null', struct('obs', obs, 'centre', mean(nul), 'p', (1 + sum(abs(nul - mean(nul)) >= abs(obs - mean(nul)))) / (n_perm + 1)), 'n_pseudo', numel(aps));
fprintf('\nSquare response %g..%g s: %+.3f dF/F, pseudo-onsets in the waits %+.3f (p %.3f, %d pseudo-onsets)\n', rw, obs, Q.null.centre, Q.null.p, numel(aps));
if T.has_lick
    fprintf('  hit trials %+.3f (n %d), miss trials %+.3f (n %d)\n', mean(amp(Q.hit)), sum(Q.hit), mean(amp(~Q.hit)), sum(~Q.hit));
end
end
