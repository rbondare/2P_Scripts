function D = v4_load(session, P)
% V4_LOAD  everything the V4 / task V2 / pooled scripts need from one recording, plus short PASS / WARN / FAIL checks (D.checks).
%   aggregated file (traces, stimuli, camera behaviour), cross_session/export_xs.m (onsets, ball, camera clock), suite2p Fall.mat (outlines, motion),
%   whisker csv (movement starts) and the extras of export_v4_extras.py (jaw rhythm, body motion)
addpath(P.repo, fullfile(P.repo, 'analysis_functions'), fullfile(P.repo, 'axon analysis'), fullfile(P.repo, 'axon analysis', 'cross_session'));
D = struct();  D.session = session;  D.animal = extractBefore(string(session), '_');  D.animal = char(erase(D.animal, 'Animal'));
tk = strsplit(erase(session, 'Animal'), '_');  D.short = sprintf('%s %s-%s %s', tk{1}, tk{2}(3:4), tk{2}(5:6), tk{3});

%% aggregated file
file = fullfile(P.agg_dir, [session '_preprocessed.mat']);
assert(isfile(file), 'Aggregated file not found: %s', file);
m = whos('-file', file);
want = {'CaData', 'Stimuli', 'Triggers', 'Behav', 'LocomotionCal', 'LocomotionNonCal', 'Img_max', 'VideoParams', 'SI_Info'};
A = load(file, want{ismember(want, {m.name})});

%% standardised export (onsets, camera behaviour, ball); cached until the aggregated file changes
if ~isfolder(P.cache_dir); mkdir(P.cache_dir); end
xs_file = fullfile(P.cache_dir, [session '_xs.mat']);
src = dir(file);  c = dir(xs_file);
if ~isempty(c) && c.datenum > src.datenum
    X = load(xs_file);
else
    X = export_xs(session, P.cache_dir);
end
rng(1);                                                  % the flash / bar reconstructions reseed the generator
X.on_t = X.on_t(:);  X.on_blk = X.on_blk(:);  X.on_key = X.on_key(:);  X.blk_key = X.blk_key(:);  X.blk_interrupted = X.blk_interrupted(:);
D.X = X;
D.tca = double(X.tca(:)).';  D.fs = 1 / median(diff(D.tca));  D.nT = numel(D.tca);
D.S = [];  if isfield(A, 'Stimuli'); D.S = A.Stimuli; end
D.Triggers = A.Triggers;
D.Loc = [];  if isfield(A, 'LocomotionCal'); D.Loc = A.LocomotionCal; D.LocNon = A.LocomotionNonCal; end
D.Behav = [];  if isfield(A, 'Behav'); D.Behav = A.Behav; end
D.frameIdx = [];  if isfield(A, 'VideoParams') && isfield(A.VideoParams, 'selected_frameIdx'); D.frameIdx = double(A.VideoParams.selected_frameIdx(:)); end
D.VideoParams = [];  if isfield(A, 'VideoParams'); D.VideoParams = A.VideoParams; end
ca = A.CaData(find(~cellfun(@isempty, {A.CaData.Ca_dFF}), 1));
D.cent = double(ca.Ca_centroid_voxel);  D.cellstats = ca.Ca_cellstats;  D.nROI = size(ca.Ca_F, 1);
D.F = double(X.F);  D.Fneu = double(X.Fneu);  D.dFF_pipe = double(X.dFF_pipe);
D.Img_max = [];  if isfield(A, 'Img_max') && ~isempty(A.Img_max); D.Img_max = double(A.Img_max{1, 1}); end
D.um_per_px = NaN;
if isfield(A, 'SI_Info'); D.um_per_px = abs(diff(A.SI_Info.hRoiManager.imagingFovUm([1 2]))) / A.SI_Info.hRoiManager.pixelsPerLine; end

%% suite2p Fall.mat: footprints, images, registration shifts
D.fall = [];
ff = fullfile(P.data_dir, session, 'suite2p', 'plane0', 'Fall.mat');
if isfile(ff)
    Fl = load(ff, 'ops', 'stat', 'iscell');
    D.fall = struct('ops', Fl.ops, 'iscell', Fl.iscell(:, 1) > 0, 'file', ff);
    D.fall.stat = Fl.stat;
    med = cell2mat(cellfun(@(s) double(s.med(:)).', Fl.stat(:), 'UniformOutput', false));      % [y x], 0-based
    acc = find(D.fall.iscell);  idx = nan(D.nROI, 1);
    for r = 1:D.nROI
        [dmin, j] = min(hypot(med(acc, 1) - D.cent(r, 1), med(acc, 2) - D.cent(r, 2)));
        if ~isempty(dmin) && dmin <= 1.6; idx(r) = acc(j); end
    end
    D.fall.roi_stat = idx;
end

%% whisker csv (one row per video frame) and extras
D.whisker = [];
w1 = fullfile(P.video_dirs{1}, strtok(session, '_'), session, 'whisker_results', [session '_whisker.csv']);
w2 = fullfile(P.video_dirs{2}, session, 'whisker_results', [session '_whisker.csv']);
if isfile(w1); D.whisker = readtable(w1); elseif isfile(w2); D.whisker = readtable(w2); end
D.extras = [];
ef = fullfile(P.extras_dir, [session '_extras.mat']);
if isfile(ef); D.extras = load(ef); end

%% checks
chk = cell(0, 3);
    function add(ok, name, msg, lvl)
        if nargin < 4; lvl = 'WARN'; end
        st = 'PASS';  if ~ok; st = lvl; end
        chk(end + 1, :) = {st, name, msg};
    end
add(numel(D.tca) == size(D.F, 2), 'traces: time base', sprintf('%d ROIs x %d frames, %.1f min at %.2f Hz', D.nROI, D.nT, (D.tca(end) - D.tca(1)) / 60, D.fs), 'FAIL');
add(all(isfinite(D.dFF_pipe(:))), 'traces: finite', sprintf('%.3f %% NaN in dF/F', 100 * mean(~isfinite(D.dFF_pipe(:)))));
add(max(diff(D.tca)) < 1.5 * median(diff(D.tca)), 'imaging: gaps', sprintf('%d gap(s) > 1.5 frames', sum(diff(D.tca) > 1.5 * median(diff(D.tca)))));
add(~D.Triggers.TimingProblems, 'triggers: timing problems', sprintf('TimingProblems = %d', D.Triggers.TimingProblems));
add(~isempty(D.Behav) && ~isempty(X.tcam), 'camera behaviour', sprintf('%d camera frames', numel(X.tcam)));
if ~isempty(X.tcam)
    add(mean(X.PupilBad > 0) < 0.10, 'pupil: bad frames', sprintf('%.1f %%', 100 * mean(X.PupilBad > 0)));
    add(any(isfinite(X.JawME)), 'jaw motion trace', 'Behav.JawME present');
end
add(~any(strcmp(X.blk_key, 'other_alleyCL')), 'stimulus: corridor blocks', 'corridor blocks have no trial analysis', 'INFO');
add(~any(X.blk_interrupted), 'stimulus: interrupted blocks', sprintf('%d interrupted (excluded from the trial analysis unless use_interrupted)', sum(X.blk_interrupted)));
add(~isempty(D.fall) && all(isfinite(D.fall.roi_stat)), 'suite2p footprints', sprintf('%d of %d ROIs matched to Fall.mat', sum(isfinite(getf(D.fall, 'roi_stat'))), D.nROI));
add(~isempty(D.whisker), 'whisker csv', 'needed for the movement starts');
add(~isempty(D.extras), 'extras (jaw rhythm, body motion)', 'run v4_functions/export_v4_extras.py');
D.checks = chk;
fprintf('\n%s  (%s)\n', D.short, session);
for i = 1:size(chk, 1); fprintf('  [%s] %-32s %s\n', chk{i, 1}, chk{i, 2}, chk{i, 3}); end
end

function v = getf(s, f)
if isempty(s); v = []; else; v = s.(f); end
end
