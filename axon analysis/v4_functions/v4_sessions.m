function [session, yes_list] = v4_sessions(session, P, kind)
% V4_SESSIONS  recordings marked pool = yes in Recordings_DB/notes.csv; pop-up list when session is ''.
%   kind (optional): 'visual' | 'task' restricts the pop-up to the recordings of that script (square sessions are 'task')
if nargin < 3; kind = ''; end
[~, yes_list, types] = v4_sessions_list(P);
is_task = contains(types, ["task", "passive square"]);
cand = yes_list;  cand_t = types;
if strcmp(kind, 'task'); cand = yes_list(is_task);  cand_t = types(is_task); end
if strcmp(kind, 'visual'); cand = yes_list(~is_task);  cand_t = types(~is_task); end
if isempty(session)
    items = arrayfun(@(i) sprintf('%s   (%s)', cand{i}, cand_t(i)), 1:numel(cand), 'UniformOutput', false);
    [k, ok] = listdlg('ListString', items, 'SelectionMode', 'single', 'ListSize', [420 260], 'Name', 'pool = yes', 'PromptString', 'Pick a recording');
    assert(ok, 'No recording picked');
    session = cand{k};
end
session = char(session);
if ~ismember(session, yes_list)
    fprintf('NOTE: %s is not marked pool = yes in notes.csv.\n', session);
elseif ~isempty(kind) && ~ismember(session, cand)
    fprintf('NOTE: %s is a %s recording; this script is meant for %s recordings.\n', session, types(strcmp(yes_list, session)), kind);
end
fprintf('Recording: %s\npool = yes (%d): %s\n', session, numel(yes_list), strjoin(erase(string(yes_list), 'Animal'), ', '));
end
