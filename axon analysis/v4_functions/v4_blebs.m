function G = v4_blebs(D, G, P)
% V4_BLEBS  traces of the control blebs of a recording, processed exactly like the ROIs (neuropil factor, running-percentile dF/F, grid and frames).
%   G.bleb = [] when there are none; else  n, dff (blebs x grid), dffn (blebs x frames), pop / popn (mean over blebs), row, col, px,
%   n_picked, n_active (left out because their trace passes the calcium-transient criterion), bright (raw F of a bleb relative to the ROIs)
% P.blebs: 'picked' = your picks (v4_bleb_pick) | 'proposed' = the automatic proposals, unchecked | 'off'
% The dF/F of the blebs is always the 'best' recipe, also with P.dff_source = 'pipeline'.
G.bleb = [];
switch P.blebs
    case 'off'
        return;
    case 'picked'
        T = v4_bleb_picks(D.session, P);
        if isempty(T) || ~any(T.selected > 0)
            fprintf('Blebs: none picked for %s yet. Run v4_bleb_pick(''%s'') to pick them (figures are drawn without blebs).\n', D.session, D.session);
            return;
        end
        spots = [T.row(T.selected > 0), T.col(T.selected > 0)];
    case 'proposed'
        C = v4_bleb_candidates(v4_bleb_images(D.session, P), P);
        spots = [C.row, C.col];  spots = spots(1:min(end, P.bleb_n_propose), :);
        fprintf('Blebs: using %d AUTOMATIC PROPOSALS that you have not checked (P.blebs = ''proposed'')\n', size(spots, 1));
    otherwise
        error('P.blebs must be ''picked'', ''proposed'' or ''off''');
end
if isempty(spots); fprintf('Blebs: no spots\n'); return; end
E = v4_bleb_extract(D.session, P, spots);
assert(size(E.F, 2) == D.nT, 'Bleb traces have %d frames, the recording %d', size(E.F, 2), D.nT);
nfac = P.bleb_neuropil;  if isempty(nfac); nfac = P.neuropil_factor; end
[dff, dffn] = v4_dff(D.tca, E.F, E.Fneu, G.edges, G.t, nfac, P);
active = v4_signal_like(dffn, E.F - nfac * E.Fneu, D.fs, P);
use = true(size(active));
if P.bleb_drop_active; use = ~active; end
bright = median(mean(E.F(use, :), 2)) / median(mean(D.F, 2));
fprintf('Blebs: %d spots, %d with calcium-like transients %s -> %d used | raw brightness %.1f x the ROIs\n', numel(active), sum(active), ...
    ternary(P.bleb_drop_active, '(left out)', '(kept: bleb_drop_active = false)'), sum(use), bright);
if ~any(use); return; end
G.bleb = struct('n', sum(use), 'dff', dff(use, :), 'dffn', dffn(use, :), 'pop', mean(dff(use, :), 1, 'omitnan'), 'popn', mean(dffn(use, :), 1, 'omitnan'), ...
    'row', E.row(use), 'col', E.col(use), 'px', {E.px(use)}, 'n_picked', numel(active), 'n_active', sum(active), 'bright', bright, 'neuropil_factor', nfac);
end

function v = ternary(c, a, b)
if c; v = a; else; v = b; end
end
