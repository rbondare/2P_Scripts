% pooled (mean of the three recordings) estimates of the baseline-subtracted matched analysis (miss_matched.m, mode = 'change')
repo = 'C:\Users\rbondarenko\projects\2P_Scripts';
load(fullfile(repo, 'axon analysis', 'plots', 'miss_trials', 'miss_matched_change.mat'), 'OUT');
keys = {'AnimalRB24_261104_1540', 'AnimalRB24_261105_1423', 'AnimalRB24_261105_1520'};
sets = {'lick', 'whisk', 'whisk_lick', 'whisk_lick_pupil', 'all'};
fprintf('mean of the three recordings, outcome = axon change 0-3 s vs -3..-0.5 s (30 s high-passed dF/F)\n');
for si = 1:numel(sets)
    obs = zeros(1, 3); obn = obs; L = inf; nm = zeros(1, 3);
    for i = 1:3; R = OUT.(keys{i}).miss.(sets{si}); obs(i) = R.matched; obn(i) = R.naive; nm(i) = R.n_matched; L = min(L, numel(R.null_matched)); end
    if any(~isfinite(obs)); fprintf('  %-17s not estimable (matched events %s)\n', sets{si}, mat2str(nm)); continue; end
    nul = 0; nuln = 0;
    for i = 1:3; R = OUT.(keys{i}).miss.(sets{si}); nul = nul + R.null_matched(1:L) / 3; nuln = nuln + R.null_naive(1:L) / 3; end
    p = (1 + sum(abs(nul - mean(nul)) >= abs(mean(obs) - mean(nul)))) / (1 + L);
    fprintf('  %-17s unmatched %+.3f | matched %+.3f (per recording %s) | chance [%+.3f, %+.3f] | p %.3f | matched events %s of 15 / 11 / 32 (1423 1520 1540 order: %s)\n', sets{si}, mean(obn), mean(obs), ...
        sprintf('%+.3f ', obs), prctile(nul, 2.5), prctile(nul, 97.5), p, mat2str(nm), '');
end
