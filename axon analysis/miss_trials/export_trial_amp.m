% per-trial axon response (0-3 s, baseline -3..-0.5 s) and behaviour change of every trial, all eight recordings (from miss_scan.mat) -> plots/miss_trials/trial_amp.mat
adir = 'C:\Users\rbondarenko\projects\2P_Scripts\axon analysis\plots\miss_trials';
load(fullfile(adir, 'miss_scan.mat'), 'ALL');
D = struct();
for k = fieldnames(ALL).'
    A = ALL.(k{1});  S = A.R.all;
    T_ = struct('amp', S.pop_amp(:), 'amp_mv', S.mv.res_amp(:), 'hit', double(A.info.hit(:)), 'lvl', double(A.info.lvl(:)), 'sub', double(A.info.sub(:)));
    for b = {'whisk', 'pad', 'pupil', 'loco', 'lick'}; if isfield(S.ev, b{1}); T_.(['ev_' b{1}]) = S.ev.(b{1})(:); else; T_.(['ev_' b{1}]) = nan(numel(T_.amp), 1); end; end
    D.(k{1}) = T_;
end
save(fullfile(adir, 'trial_amp.mat'), 'D', '-v7');
disp('saved');
