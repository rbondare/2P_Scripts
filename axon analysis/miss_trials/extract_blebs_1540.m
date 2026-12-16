% extract_blebs_1540: 11-04 15:40 has no picked control blebs.  Read the traces of the brightest AUTOMATIC candidates from suite2p data.bin
% (cache 2P_cache\v4_blebs; about 30 min from Z:).  No picks csv is written, so nothing here counts as a user pick.  To check them: v4_bleb_pick('AnimalRB24_261104_1540').
repo = 'C:\Users\rbondarenko\projects\2P_Scripts';
addpath(fullfile(repo, 'axon analysis', 'v4_functions'), repo, fullfile(repo, 'analysis_functions'), fullfile(repo, 'axon analysis'));
P = v4_defaults();
E = v4_bleb_extract('AnimalRB24_261104_1540', P);
fprintf('EXTRACTED %d spots, %d frames\n', size(E.F, 1), size(E.F, 2));
