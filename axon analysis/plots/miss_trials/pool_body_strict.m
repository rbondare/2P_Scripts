load('C:\Users\rbondarenko\projects\2P_Scripts\axon analysis\plots\miss_trials\miss_matched_body_strict.mat', 'OUT');
keys = {'AnimalRB24_261104_1540', 'AnimalRB24_261105_1423', 'AnimalRB24_261105_1520'};
sets = {'whisk_lick', 'whisk_lick_body', 'whisk_lick_trunk', 'every_body'};
fprintf('mean of the three recordings (level outcome, miss minus controls)\n');
for si = 1:numel(sets)
    obs = zeros(1, 3); nm = obs; Lm = inf;
    for i = 1:3; R = OUT.(keys{i}).miss.(sets{si}); obs(i) = R.matched; nm(i) = R.n_matched; Lm = min(Lm, numel(R.null_matched)); end
    nul = 0; for i = 1:3; nul = nul + OUT.(keys{i}).miss.(sets{si}).null_matched(1:Lm) / 3; end
    fprintf('  %-18s %+.3f (per recording %s) chance [%+.3f, %+.3f] p %.3f | matched events %s of 12/14/9\n', sets{si}, mean(obs), sprintf('%+.3f ', obs), prctile(nul, 2.5), prctile(nul, 97.5), (1 + sum(abs(nul - mean(nul)) >= abs(mean(obs) - mean(nul)))) / (1 + Lm), mat2str(nm));
end
load('C:\Users\rbondarenko\projects\2P_Scripts\axon analysis\plots\miss_trials\miss_matched_strict.mat', 'OUT');
fprintf('per recording (1540, 1423, 1520), level outcome:\n');
for si = {'lick', 'whisk', 'whisk_lick', 'whisk_lick_pupil', 'all'}
    for i = 1:3; R = OUT.(keys{i}).miss.(si{1}); fprintf('  %-17s %d: matched %+.3f (p %.3f) %d of %d\n', si{1}, i, R.matched, R.p, R.n_matched, R.n_focal); end
end
