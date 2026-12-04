function [stimg, recg] = v4_groups(P, pool_visual_behaviour)
% V4_GROUPS  which pool = yes recordings may be pooled, from Recordings_DB (blocks.csv, sessions.csv).
%   stimg   one entry per identical stimulus: same type and parameters (a looming disc with or without grey around it counts as the same stimulus);
%           square: same shape, contrast, size, location, task level, reward mode and delay, lick window and spout
%   recg    one entry per recording type (for behaviour events and correlations): identical stimulus sets; open-loop visual recordings that differ are
%           kept apart unless pool_visual_behaviour
if nargin < 2; pool_visual_behaviour = false; end
[~, yes] = v4_sessions_list(P);
yes = reshape(yes, 1, []);
B = readtable(fullfile(P.db_dir, 'blocks.csv'), 'Delimiter', ',', 'TextType', 'string', 'VariableNamingRule', 'preserve');
S = readtable(fullfile(P.db_dir, 'sessions.csv'), 'Delimiter', ',', 'TextType', 'string', 'VariableNamingRule', 'preserve');
B = B(ismember(B.session, string(yes)), :);
if ismember('interrupted', B.Properties.VariableNames); B = B(~(tonum(B.interrupted) == 1), :); end
left = false(height(B), 1);                                    % blocks of pool_skip_blocks take no part in the grouping
for i = 1:numel(yes); left = left | (B.session == string(yes{i}) & ismember(tonum(B.block), v4_pool_skip(P, yes{i}))); end
B = B(~left, :);
id = strings(height(B), 1);  key = strings(height(B), 1);
for i = 1:height(B)
    k = str(B.key(i));  key(i) = k;
    if k == "square"
        id(i) = sprintf('square | %s %s%% | size %s | %s | level %s | reward mode %s, delay %s s | window %s s | spout %s', str(B.stim_shape(i)), str(B.stim_contrast_pct(i)), ...
            str(B.stim_size(i)), str(B.stim_location(i)), str(B.gui_level(i)), str(B.reward_mode(i)), str(B.reward_delay_s(i)), str(B.lick_window_s(i)), str(B.spout(i)));
    else
        p = split(str(B.params(i)), ";");
        p = p(~startsWith(p, "pre_grey_t") & ~startsWith(p, "post_grey_t"));
        id(i) = k + " | " + strjoin(sort(p), "; ");
    end
end
B.id = id;  B.k = key;
for i = 1:numel(yes)                                           % trials are pooled by type within a recording: warn about two versions of one stimulus
    m = B.session == string(yes{i}) & ~ismember(B.k, ["spont", "alleyCL"]) & ~startsWith(B.k, "other");
    for k = reshape(unique(B.k(m)), 1, [])
        if numel(unique(B.id(m & B.k == k))) > 1
            fprintf(2, 'NOTE: %s holds more than one version of %s; its trials are averaged together. List the block to leave out in v4_defaults pool_skip_blocks.\n', yes{i}, k);
        end
    end
end
ids = unique(id, 'stable');
stimg = struct('id', {}, 'key', {}, 'label', {}, 'sessions', {});
for i = 1:numel(ids)
    m = B.id == ids(i);  k = B.k(find(m, 1));
    if any(k == ["spont", "alleyCL"]) || startsWith(k, "other"); continue; end        % no trial analysis
    ss = unique(B.session(m), 'stable');
    lab = k;
    if k == "square"
        j = find(m, 1);
        lab = sprintf('square %s%%, level %s, delay %s s, window %s s, spout %s', str(B.stim_contrast_pct(j)), str(B.gui_level(j)), str(B.reward_delay_s(j)), str(B.lick_window_s(j)), str(B.spout(j)));
    end
    stimg(end + 1) = struct('id', char(ids(i)), 'key', char(k), 'label', char(lab), 'sessions', {reshape(cellstr(sort(ss)), 1, [])}); %#ok<AGROW>
end
%% recording types
sig = strings(numel(yes), 1);  is_vis = false(numel(yes), 1);
for s = 1:numel(yes)
    m = B.session == yes{s};
    sig(s) = strjoin(unique(B.id(m)), " || ");
    is_vis(s) = ~any(B.k(m) == "square");
end
if pool_visual_behaviour; sig(is_vis) = "open-loop visual (all stimulus sets)"; end
u = unique(sig, 'stable');
recg = struct('label', {}, 'sessions', {});
for i = 1:numel(u)
    ss = yes(sig == u(i));
    j = find(S.session == ss{1}, 1);
    if startsWith(u(i), "square"); lab = char(extractBefore(u(i) + " || ", " || ")); lab = regexprep(lab, '^square \| ', 'square: ');
    elseif u(i) == "open-loop visual (all stimulus sets)"; lab = char(u(i));
    else; lab = ['visual: ' char(str(S.stimuli(j)))]; end
    recg(end + 1) = struct('label', lab, 'sessions', {ss(:).'}); %#ok<AGROW>
end
fprintf('\nStimulus groups (pooled only within identical stimuli):\n');
for i = 1:numel(stimg); fprintf('  %-70s %d recording(s): %s\n', stimg(i).label, numel(stimg(i).sessions), strjoin(erase(string(stimg(i).sessions), 'Animal'), ', ')); end
fprintf('Recording types (behaviour events and correlations):\n');
for i = 1:numel(recg); fprintf('  %-70.70s %d recording(s): %s\n', recg(i).label, numel(recg(i).sessions), strjoin(erase(string(recg(i).sessions), 'Animal'), ', ')); end
end

function v = str(x)
if ismissing(x); v = ""; else; v = strtrim(string(x)); end
end

function v = tonum(x)
if isnumeric(x); v = x; else; v = str2double(string(x)); end
end
