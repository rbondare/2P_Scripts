function [G, t_end] = miss_fix_padded(D, G, P)
% MISS_FIX_PADDED  a partial (padded) recording has NaN dF/F at its end; v4_signal_like then calls every ROI noise-like and the population falls back
% to ALL ROIs.  Classify the ROIs on the valid frames only and rebuild G.sig / G.sel / G.pop / G.popn.  Nothing changes for complete recordings.
%   t_end = time (s, imaging clock) of the last valid frame (Inf for a complete recording)
t_end = inf;
bad = any(~isfinite(D.dFF_pipe), 1);
if ~any(bad); return; end
n1 = find(bad, 1) - 1;
assert(all(bad(n1 + 1:end)), 'NaN dF/F is not one trailing block');
t_end = D.tca(n1);
Fc = D.F - P.neuropil_factor * D.Fneu;
[G.sig, G.neuropil, G.slow_ratio] = v4_signal_like(D.dFF_pipe(:, 1:n1), Fc(:, 1:n1), D.fs, P);
G.noise = ~G.sig & ~G.neuropil;
G.sel = find(G.sig);  G.sel = G.sel(:);
assert(numel(G.sel) >= P.min_sig, 'fewer than %d signal-like ROIs also on the valid frames', P.min_sig);
G.pop = mean(G.dff(G.sel, :), 1, 'omitnan');
G.popn = mean(G.dffn(G.sel, :), 1, 'omitnan');
fprintf('Partial recording: ROIs classified on the valid %.1f min -> %d signal-like of %d\n', n1 / D.fs / 60, numel(G.sel), D.nROI);
end
