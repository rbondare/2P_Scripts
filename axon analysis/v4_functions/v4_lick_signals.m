function G = v4_lick_signals(D, G, T, P)
% V4_LICK_SIGNALS  adds the lick rate to the behaviour of a task recording: G.beh.lick (licks / s on the grid), G.bn.LickRate (imaging frames, V1)
if ~T.has_lick; return; end
c = histcounts(T.lick_t, G.edges);
G.beh.lick = c / G.dt;
dtc = median(diff(D.tca));
r = histcounts(T.lick_t, [D.tca - dtc / 2, D.tca(end) + dtc / 2]) / dtc;
G.bn.LickRate = movmean(r, max(1, round(P.sig_smooth_s * D.fs)));
G.lick_t = T.lick_t;
end
