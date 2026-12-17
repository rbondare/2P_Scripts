% mean of the three recordings for miss_matched_pupil.m (strict misses)
keys = {'AnimalRB24_261104_1540', 'AnimalRB24_261105_1423', 'AnimalRB24_261105_1520'};
files = {'miss_matched_pupil_strict.mat', 'axon level 0-3 s'; 'miss_matched_pupil_change_strict.mat', 'change from baseline'};
for f = 1:2
    L = load(fullfile('C:\Users\rbondarenko\projects\2P_Scripts\axon analysis\plots\miss_trials', files{f, 1}), 'OUT');
    fprintf('%s\n', files{f, 2});
    for si = {'pupilNow', 'whisk_pupilNow', 'whisk_lick_pupilNow'}
        obs = zeros(1, 3); nm = obs; nf = obs; Lm = inf;
        for i = 1:3; R = L.OUT.(keys{i}).miss.(si{1}); obs(i) = R.matched; nm(i) = R.n_matched; nf(i) = R.n_focal; Lm = min(Lm, numel(R.null_matched)); end
        nul = 0; for i = 1:3; nul = nul + L.OUT.(keys{i}).miss.(si{1}).null_matched(1:Lm) / 3; end
        fprintf('  %-22s %+.3f chance [%+.3f, %+.3f] p %.3f | matched %d of %d\n', si{1}, mean(obs), prctile(nul, 2.5), prctile(nul, 97.5), (1 + sum(abs(nul - mean(nul)) >= abs(mean(obs) - mean(nul)))) / (1 + Lm), sum(nm), sum(nf));
    end
end
