function v4_bleb_extract_all(sessions)
% V4_BLEB_EXTRACT_ALL  read the bleb traces of several recordings in one go (for example overnight), before or after picking.
%   v4_bleb_extract_all()                              every pool = yes recording
%   v4_bleb_extract_all({'AnimalRB24_261105_1549'})
% Reads the brightest P.bleb_n_extract proposals and your picks; picking another selection of those needs no second read.
P = v4_defaults();
if nargin < 1 || isempty(sessions); [~, sessions] = v4_sessions_list(P); end
sessions = cellstr(sessions);
for i = 1:numel(sessions)
    fprintf('\n[%d/%d] %s\n', i, numel(sessions), sessions{i});
    try
        v4_bleb_extract(sessions{i}, P);
    catch ME
        fprintf(2, 'FAILED %s: %s\n', sessions{i}, ME.message);
    end
end
end
