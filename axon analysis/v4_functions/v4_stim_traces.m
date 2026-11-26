function X = v4_stim_traces(D, G, P)
% V4_STIM_TRACES  the ROI traces used by the stimulus analyses: native frames ('native') or the 0.2 s grid ('grid'), 30 s high-passed for 'best' dF/F
%   (as the Python figures), raw for 'pipeline' dF/F (as V3)
n = v4_num();  dt = G.dt;  tca = D.tca;
use_hp = strcmp(P.dff_source, 'best');
if strcmp(P.stim_dt, 'native')
    X = double(G.dffn);
    if use_hp
        base = n.nsmooth(G.dff, P.hp_s / dt);                                    % ROI x grid
        b = interp1(G.t(:), base.', min(max(tca(:), G.t(1)), G.t(end)));
        if D.nROI > 1; b = b.'; else; b = b(:).'; end
        X = X - b;
    end
else
    X = double(G.dff);
    if use_hp; X = X - n.nsmooth(X, P.hp_s / dt); end
end
end
