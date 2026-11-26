function [T, yes_list, types] = v4_sessions_list(P)
% V4_SESSIONS_LIST  recordings marked pool = yes in Recordings_DB/notes.csv, with their task type from sessions.csv
N = readtable(fullfile(P.db_dir, 'notes.csv'), 'Delimiter', ',', 'TextType', 'string', 'VariableNamingRule', 'preserve');
yes = lower(strtrim(fillmissing(string(N.pool), 'constant', ""))) == "yes";
yes_list = cellstr(sort(string(N.session(yes))));
T = readtable(fullfile(P.db_dir, 'sessions.csv'), 'Delimiter', ',', 'TextType', 'string', 'VariableNamingRule', 'preserve');
types = strings(numel(yes_list), 1);
for i = 1:numel(yes_list)
    j = find(string(T.session) == yes_list{i}, 1);
    if ~isempty(j); types(i) = string(T.task_type(j)); end
end
end
