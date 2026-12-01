function save_dff_traces(job_json)
% SAVE_DFF_TRACES  the pipeline dF/F of many recordings, one small file per recording (called by save_outputs.py, not by hand).
%   job_json: list of jobs {session, aggregated, input, output}
%     aggregated : the *_preprocessed.mat -> dFF is CaData.Ca_dFF itself, t is TimeCa(1, :)
%                  '' (not aggregated) -> dFF = estimate_continuous_dff (newAggregation, settings of save_preprocessed) on the suite2p
%                  F / Fneu of the accepted ROIs in `input`, t = frame / frame rate
%     input      : .mat written by Python (roi, plane, roi_class, block_key, block_t0, block_t1, stale; F, Fneu, TimeCa when not aggregated)
%   output: dFF (ROI x frame, single), t (s), roi (suite2p index, 0-based, as rois.csv; NaN = unknown), plane, roi_class, block_key, block_t0,
%           block_t1, session, source, note
here = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(fileparts(here)), 'newAggregation'));
jobs = jsondecode(fileread(job_json));
for j = 1:numel(jobs)
    if iscell(jobs); J = jobs{j}; else; J = jobs(j); end
    started = tic;
    try
        M = load(J.input);
        if ~isempty(J.aggregated)
            D = load(J.aggregated, 'CaData', 'TimeCa');
            ca = D.CaData(find(~cellfun(@isempty, {D.CaData.Ca_dFF}), 1));
            dFF = single(ca.Ca_dFF);  t = double(D.TimeCa(1, :));
            source = 'CaData.Ca_dFF of the aggregated file';
        else
            t = double(M.TimeCa(1, :));
            dFF = single(estimate_continuous_dff(t, single(M.F), single(M.Fneu), 0.5, 15, 'windowed', 'prctile', 8));
            source = 'estimate_continuous_dff on suite2p traces (no aggregated file; time = frame / frame rate)';
        end
        n = size(dFF, 1);  note = '';
        roi = double(M.roi(:));  plane = double(M.plane(:));  roi_class = M.roi_class(:);
        if M.stale || numel(roi) ~= n
            roi = nan(n, 1);  plane = nan(n, 1);  roi_class = repmat({''}, n, 1);
            note = 'aggregated file made from another ROI selection than the current iscell.npy: suite2p indices unknown';
        end
        gap = all(~isfinite(dFF), 1);
        if any(gap)
            if ~isempty(note); note = [note '; ']; end
            note = sprintf('%sno values for %.0f %% of the frames (minutes %.1f to %.1f): suite2p processed only part of the recording', ...
                note, 100 * mean(gap), t(find(gap, 1)) / 60, t(find(gap, 1, 'last')) / 60);
        end
        block_key = M.block_key(:);  block_t0 = double(M.block_t0(:));  block_t1 = double(M.block_t1(:));  session = J.session;
        save(J.output, 'dFF', 't', 'roi', 'plane', 'roi_class', 'block_key', 'block_t0', 'block_t1', 'session', 'source', 'note', '-v7');
        fprintf('[%d/%d] %s  %d ROIs x %d frames  %.0f s\n', j, numel(jobs), J.session, n, size(dFF, 2), toc(started));
    catch err
        fprintf('[%d/%d] %s  FAILED  %s\n', j, numel(jobs), J.session, err.message);
    end
end
end
