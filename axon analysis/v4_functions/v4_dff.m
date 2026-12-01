function [dff, dffn] = v4_dff(tca, F, Fneu, edges, gridt, nfac, P)
% V4_DFF  the 'best' dF/F recipe, used for the ROIs (v4_signals) and for the control blebs (v4_blebs), so that both are processed alike.
%   Fc = F - nfac * Fneu, F0 = running P.base_prct percentile over +-P.base_win_s (smoothed P.base_smooth_s), dF/F = (Fc - F0) / max(F0, P.dff_floor)
%   dff  on the grid (bin edges `edges`, bin centres `gridt`);  dffn  on the imaging frames `tca`, with the same F0
n = v4_num();  dt = P.dt;  nR = size(F, 1);
Fg = n.bin(tca, F, edges);  Fng = n.bin(tca, Fneu, edges);
w = floor(2 * P.base_win_s / dt) + 1;  step = max(1, round(P.base_step_s / dt));
Fcg = Fg - nfac * Fng;  F0g = nan(size(Fcg));
for r = 1:nR
    x = Fcg(r, :);  bad = ~isfinite(x);
    if all(bad); continue; end
    if any(bad); k = find(~bad);  x(bad) = interp1(k, x(k), find(bad), 'linear', 'extrap'); x(1:k(1)) = Fcg(r, k(1));  x(k(end):end) = Fcg(r, k(end)); end
    F0g(r, :) = n.gauss(n.runprct(x, w, P.base_prct, step), P.base_smooth_s / dt);
end
dff = (Fcg - F0g) ./ max(F0g, P.dff_floor);
F0n = interp1(gridt(:), F0g.', min(max(tca(:), gridt(1)), gridt(end)), 'linear').';
if nR == 1; F0n = F0n(:).'; end
dffn = (F - nfac * Fneu - F0n) ./ max(F0n, P.dff_floor);
end
