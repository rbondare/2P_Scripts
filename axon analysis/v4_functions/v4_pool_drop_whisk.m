function A = v4_pool_drop_whisk(A, P)
% V4_POOL_DROP_WHISK  removes the whisking-index results of the mice in P.pool_no_whisk from pooled results before they are drawn, so that they enter no
%   mean and no panel.  A = cell array of v4_pool_session results.  The cached files keep everything.  Face-pad motion, jaw and movement starts stay.
if ~isfield(P, 'pool_no_whisk') || isempty(P.pool_no_whisk); return; end
for i = 1:numel(A)
    r = A{i};
    if ~ismember(r.animal, P.pool_no_whisk); continue; end
    for k = fieldnames(r.stim).'                                        % behaviour at the stimulus onsets
        if isfield(r.stim.(k{1}).beh, 'whisk'); r.stim.(k{1}).beh = rmfield(r.stim.(k{1}).beh, 'whisk'); end
    end
    for f = {'xc', 'perroi', 'bleb_perroi'}                            % correlation with the axon mean and per ROI
        if isfield(r, f{1}) && isfield(r.(f{1}), 'whisk'); r.(f{1}) = rmfield(r.(f{1}), 'whisk'); end
    end
    A{i} = r;
end
end
