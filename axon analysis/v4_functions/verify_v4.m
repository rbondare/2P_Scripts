function T = verify_v4(sessions)
% VERIFY_V4  checks the MATLAB functions against the Python implementations (and V3 / the V1 task export) they were ported from.
%   verify_v4({'AnimalRB24_261105_1549', 'AnimalRB24_261105_1423'})
% Python references are written by verify_v4_reference.py (called here).  Uses the default settings of v4_defaults.
here = fileparts(mfilename('fullpath'));  addpath(here);
P = v4_defaults();
python = 'C:\Users\rbondarenko\miniforge3\envs\suite2p_venv\python.exe';
if ischar(sessions); sessions = {sessions}; end
rows = cell(0, 4);
for s = 1:numel(sessions)
    ses = sessions{s};
    D = v4_load(ses, P);
    is_task = isfield(D.S, 'Training') && numel(D.S) == 1 && ~isempty(D.S(1).Training) && D.S(1).Training == 1;
    T_ = [];
    if is_task; T_ = v4_task(D, P); end
    G = v4_signals(D, P);
    if is_task; G = v4_lick_signals(D, G, T_, P); D.X.on_t = T_.on; end
    [st, msg] = system(sprintf('"%s" "%s" %s', python, fullfile(here, 'verify_v4_reference.py'), ses));
    assert(st == 0, 'reference script failed: %s', msg);
    R = load(fullfile(P.cache_dir, 'verify', ['ref_' ses '.mat']));
    add = @(name, ok, txt) [{ses(7:end), name, tern(ok, 'PASS', 'FAIL'), txt}];

    %% traces and ROI classes
    d = max(abs(R.pop(:) - G.pop(:)), [], 'omitnan');
    rows(end + 1, :) = add('population trace vs xs_common', d < 0.005 && isequal(R.sig(:) > 0, G.sig(:)), sprintf('max |diff| %.2g dF/F, ROI classes equal %d', d, isequal(R.sig(:) > 0, G.sig(:))));
    %% pupil
    [ev, ~] = v4_pupil(D, G, P);
    pt = R.pupil_t(:);  same = numel(pt) == height(ev);
    if same; same = max(abs(pt - ev.t)) < 1e-6; end
    ncls = 0;  if numel(pt) == height(ev); ncls = sum(strtrim(string(R.pupil_cls(:))) == ev.cls); end
    rows(end + 1, :) = add('pupil dilations vs pupil_events.py', same && ncls == height(ev), sprintf('%d events (Python %d), same class %d', height(ev), numel(pt), ncls));
    %% saccades
    S = v4_saccade_detect(D, P);  st_ = R.sacc_t(:);
    same = numel(st_) == numel(S.t);  if same && ~isempty(st_); same = max(abs(st_ - S.t)) < 1e-6; end
    rows(end + 1, :) = add('saccade onsets vs event_triggered.py', same, sprintf('%d (Python %d)', numel(S.t), numel(st_)));
    if isfield(R, 'sv')
        on_t = D.X.on_t(isfinite(D.X.on_t));
        if ~is_task; on_t = D.X.on_t(isfinite(D.X.on_t) & ~D.X.blk_interrupted(D.X.on_blk)); end
        A = v4_saccade_analysis(D, G, setfield(P, 'sacc_n_shift', 100), on_t); %#ok<SFLD>
        dm = max(abs(A.match.diff(:) - R.sv.diff(:)));
        rows(end + 1, :) = add('saccade matching vs saccade_valid', A.n == R.sv.n && A.match.n == R.sv.matched && dm < 0.01, ...
            sprintf('n %d/%d, matched %d/%d (Python %d/%d), max |diff| %.2g SD', A.n, R.sv.n, A.match.n, A.match.n_focal, R.sv.matched, R.sv.focal, dm));
    end
    %% stimulus responses on the grid (the Python figure recipe)
    if isfield(R, 'stim') && ~is_task
        Q = P;  Q.stim_dt = 'grid';  Q.n_rel = 0;  Q.n_stim_shift = 10;
        use = isfinite(D.X.on_t) & ~D.X.blk_interrupted(D.X.on_blk);
        Rs = v4_stim(D, G, Q, D.X.on_t(use), string(D.X.on_key(use)), D.X.on_blk(use), reshape(D.X.blk_span, [], 2));
        for k = fieldnames(R.stim).'
            r = R.stim.(k{1});
            if ~isfield(Rs, k{1}); rows(end + 1, :) = add(['stimulus ' k{1}], false, 'missing in MATLAB'); continue; end
            m = mean(Rs.(k{1}).pop, 2, 'omitnan');  mp = interp1(Rs.(k{1}).rel, m, r.rel(:));
            d = max(abs(mp - r.mean(:)), [], 'omitnan');
            rows(end + 1, :) = add(['stimulus ' k{1} ' vs recording_figures'], Rs.(k{1}).n == r.n && d < 0.002, sprintf('trials %d (Python %d), max |diff| of the mean %.3g dF/F', Rs.(k{1}).n, r.n, d)); %#ok<AGROW>
        end
    end
    %% task structure and lick classes
    if isfield(R, 'task') && is_task
        K = R.task;
        d1 = max(abs(K.on_t(:) - T_.on(:)));
        nl = numel(K.lick_t) == numel(T_.lick_t);  d2 = NaN;  if nl; d2 = max(abs(K.lick_t(:) - T_.lick_t(:))); end
        rows(end + 1, :) = add('onsets and licks vs the V1 task export', d1 < 1e-6 && nl && d2 < 1e-6, sprintf('onset max diff %.2g s, licks %d (V1 %d), max diff %.2g s', d1, numel(T_.lick_t), numel(K.lick_t), d2));
        same_r = isequaln(round(K.rew_t(:), 6), round(T_.rew_t(:), 6));
        same_s = numel(K.sp_on) == numel(T_.sp_on) && all(abs(sort(K.sp_on(:)) - sort(T_.sp_on(:))) < 1e-6);
        rows(end + 1, :) = add('pump times, bouts, licking starts vs V1', same_r && same_s && numel(K.bout_on) == numel(T_.bout_on), ...
            sprintf('pump times equal %d, bouts %d (V1 %d), licking starts %d (V1 spontaneous bouts %d)', same_r, numel(T_.bout_on), numel(K.bout_on), numel(T_.sp_on), numel(K.sp_on)));
    end
    if isfield(R, 'lick') && is_task
        Q = P;  Q.licks_n_null = 25;
        L = v4_lick_classes(D, G, T_, Q);
        c = {'spont', 'grey', 'hit_on', 'hit_lick', 'miss_on'};
        cnt = cellfun(@(k) numel(T_.ev.(k)), c);  ref = cellfun(@(k) R.lick.counts.(k), c);
        rows(end + 1, :) = add('lick-class counts vs lick_classes.py', isequal(cnt, ref), sprintf('MATLAB %s, Python %s', mat2str(cnt), mat2str(ref)));
        for k = c
            if isfield(R.lick.raw, k{1})
                d = max(abs(mean(L.(k{1}).W, 1, 'omitnan').' - R.lick.raw.(k{1})(:)), [], 'omitnan');
                rows(end + 1, :) = add(['lick class ' k{1} ' average'], d < 0.01, sprintf('max |diff| %.2g dF/F', d)); %#ok<AGROW>
            end
            if isfield(R.lick.matched, k{1}) && ~isempty(L.(k{1}).matched)
                m = L.(k{1}).matched;  r = R.lick.matched.(k{1});
                ok = abs(m.matched - r.matched) < 0.01 && abs(m.n_matched - r.n_matched) <= max(2, 0.03 * r.n_matched);
                if ~isfinite(r.matched); ok = ~isfinite(m.matched); end
                rows(end + 1, :) = add(['lick class ' k{1} ' matched'], ok, sprintf('%+.4f (%d matched), Python %+.4f (%d)', m.matched, m.n_matched, r.matched, r.n_matched)); %#ok<AGROW>
            end
        end
    end
    %% correlations vs the V3 table of this recording (pipeline dF/F), if V3 saved one
    v3 = fullfile(P.repo, 'axon analysis', 'plots', 'V3', ses, 'behaviour_correlation.csv');
    if isfile(v3) && ~is_task
        Q = P;  Q.dff_source = 'pipeline';  Q.n_shift = 200;
        G2 = v4_signals(D, Q);  B = v4_blocks(D, Q);
        k = B.blk.key;  isl = startsWith(k, "loom");
        names = {'grey', 'looming', 'sparse_local_global_flashes', 'spontaneous', 'full_field_flash', 'moving_bar'};
        wins = {B.grey_seg, [B.blk.t0(isl), B.blk.t1(isl)], [B.blk.t0(k == "flash"), B.blk.t1(k == "flash")], [B.blk.t0(k == "spont"), B.blk.t1(k == "spont")], ...
            [B.blk.t0(k == "fff"), B.blk.t1(k == "fff")], [B.blk.t0(k == "bar"), B.blk.t1(k == "bar")]};
        have = ~cellfun(@isempty, wins);
        C = v4_corr(D, G2, Q, struct('name', names(have), 'win', wins(have)));
        V = readtable(v3, 'TextType', 'string');
        dr = [];
        for i = 1:height(V)
            e = find(strcmp(C.roi.epochs, V.epoch(i)));  b = find(strcmp(C.roi.beh, V.behaviour(i)));
            if isempty(e) || isempty(b); continue; end
            dr(end + 1) = abs(C.roi.r(V.roi(i), b, e) - V.r_best(i)); %#ok<AGROW>
        end
        rows(end + 1, :) = add('ROI correlations vs V3 behaviour_correlation.csv', ~isempty(dr) && median(dr) < 0.001, sprintf('%d of %d rows compared, median |diff| %.2g, max %.2g (a V3 file from an older whisking / run differs)', numel(dr), height(V), median(dr), max(dr)));
    end
end
T = cell2table(rows, 'VariableNames', {'recording', 'check', 'result', 'detail'});
disp(T);
end

function v = tern(c, a, b)
if c; v = a; else; v = b; end
end
