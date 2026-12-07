function export_roi_selection(sessions)
% EXPORT_ROI_SELECTION  traces, ROI classes and event times of every pool = yes recording for roi_selection_test.py, computed with the V4 functions and
%   settings (read only on Z:).  Output: 2P_cache\roi_selection\<session>.mat
%   export_roi_selection          every pool = yes recording
%   export_roi_selection({...})   only these
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'v4_functions'));
P = v4_defaults();
P.run_matched = false;  P.n_rel = 0;  P.save_figs = false;  P.bleb_pick_if_missing = false;
if nargin < 1; [~, sessions] = v4_sessions_list(P); end
out = 'C:\Users\rbondarenko\2P_cache\roi_selection';
if ~isfolder(out); mkdir(out); end
for i = 1:numel(sessions)
    ses = sessions{i};
    try
        E = one(ses, P);
        save(fullfile(out, [ses '.mat']), '-struct', 'E', '-v7.3');
        fprintf('DONE %s: %d ROIs, %d events\n', ses, size(E.dff, 1), numel(E.ev_t));
    catch err
        fprintf(2, 'FAILED %s: %s\n', ses, getReport(err));
    end
end
end

function E = one(ses, P)
D = v4_load(ses, P);
is_task = isfield(D.S, 'Training') && numel(D.S) == 1 && ~isempty(D.S(1).Training) && D.S(1).Training == 1;
T = [];  if is_task; T = v4_task(D, P); end
G = v4_signals(D, P);
if is_task
    G = v4_lick_signals(D, G, T, P);
    D.X.on_t = T.on;
    on_t = T.on(:);  on_key = repmat("square", T.n, 1);  on_blk = T.sub(:);  spans = [T.sub_t0(:), T.sub_t1(:)];
else
    v4_blocks(D, P);
    use = isfinite(D.X.on_t) & (P.use_interrupted | ~D.X.blk_interrupted(D.X.on_blk));
    on_t = D.X.on_t(use);  on_key = string(D.X.on_key(use));  on_blk = D.X.on_blk(use);  spans = reshape(D.X.blk_span, [], 2);
    on_t = on_t(:);  on_key = on_key(:);  on_blk = on_blk(:);
end
G = v4_blebs(D, G, P);

%% events, as v4_pool_session
ev_t = [];  ev_kind = strings(0, 1);  ev_blk = [];
skip = v4_pool_skip(P, ses);
for k = ["flash", "loom_expand", "bar", "square"]
    m = on_key == k & ~ismember(on_blk, skip) & isfinite(on_t);
    add(on_t(m), k, on_blk(m));
end
pup = v4_pupil(D, G, P, T);
if is_task; m = pup.cls == "task pause" | pup.cls == "spontaneous"; else; m = pup.cls == "spontaneous"; end
add(pup.t(m), "pupil", zeros(sum(m), 1));
if is_task && T.has_lick
    s = T.sp_on(:);
else
    Mv = v4_movement(D, P);  s = Mv.t(:);
end
add(s, "start", zeros(numel(s), 1));

%% ROI classes from each half of the recording (alternating minutes), for the cross-fitted 'signal-like' set
tca = D.tca(:).';  part = mod(floor((tca - tca(1)) / 60), 2);
Fc = D.F - P.neuropil_factor * D.Fneu;
sig_part = false(D.nROI, 2);
for p = 0:1
    w = part == p;
    sig_part(:, p + 1) = v4_signal_like(D.dFF_pipe(:, w), Fc(:, w), D.fs, P);
end

E = struct('short', char(D.short), 'animal', char(D.animal), 'is_task', is_task, 'fs', D.fs, 'tca', tca, 'fc', single(Fc), 'dff', G.dff, ...
    'e0', G.e0, 'dt', G.dt, 'sig', G.sig(:), 'sig_part', sig_part, 'ev_t', ev_t(:).', 'ev_kind', char(strjoin(ev_kind, ',')), 'ev_blk', ev_blk(:).', 'spans', spans, 'hp_s', P.hp_s);
E.shift = [];  if ~isempty(G.shift); E.shift = G.shift; end
E.bleb_pop = [];  if ~isempty(G.bleb); E.bleb_pop = G.bleb.pop(:).'; end

    function add(t, kind, blk)
        t = t(:);  blk = blk(:);  f = isfinite(t);
        ev_t = [ev_t; t(f)];  ev_blk = [ev_blk; blk(f)];  ev_kind = [ev_kind; repmat(kind, sum(f), 1)]; %#ok<AGROW>
    end
end
