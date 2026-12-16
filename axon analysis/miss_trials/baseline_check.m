% miss response 0..3 s against two baselines: the one of the V2 figure (-3..-0.5 s) and an earlier one (-5..-3 s, before the pre-onset bump)
repo = 'C:\Users\rbondarenko\projects\2P_Scripts';
load(fullfile(repo, 'axon analysis', 'plots', 'miss_trials', 'miss_scan.mat'), 'ALL');
ks = fieldnames(ALL);
fprintf('%-16s %-5s %3s | %9s | %-24s | %-24s\n', 'session', 'group', 'n', '-3..-0.5', 'baseline -5..-3 (mean, SEM, t)', 'pre bump (-2..-0.5 minus -5..-3)');
for i = 1:numel(ks)
    A = ALL.(ks{i});
    for g = {'miss', 'hit'}
        S = A.R.(g{1});  r = S.rel(:);
        a0 = mean(S.pop(r >= 0 & r <= 3, :), 1, 'omitnan');
        b0 = mean(S.pop(r >= -5 & r < -3, :), 1, 'omitnan');
        bump = mean(S.pop(r >= -2 & r < -0.5, :), 1, 'omitnan') - b0;
        d = a0 - b0;  n = sum(isfinite(d));
        fprintf('%-16s %-5s %3d | %+9.3f | %+7.3f  %.3f  t %+5.2f        | %+7.3f  (SEM %.3f)\n', A.info.short, g{1}, S.n, mean(a0, 'omitnan'), mean(d, 'omitnan'), std(d, 'omitnan') / sqrt(n), mean(d, 'omitnan') / (std(d, 'omitnan') / sqrt(n)), mean(bump, 'omitnan'), std(bump, 'omitnan') / sqrt(n));
    end
end
