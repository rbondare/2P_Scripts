function C = v4_bleb_candidates(I, P)
% V4_BLEB_CANDIDATES  automatic proposals for control blebs, brightest first.  Criteria (v4_defaults):
%   bright      peak above the local background by P.bleb_contrast x the local spread, and at least as bright as the accepted ROIs
%   round       area P.bleb_area_px, elongation <= P.bleb_max_elong, solidity >= P.bleb_min_solidity
%   not an axon at least P.bleb_gap_px from every accepted ROI, mean of the correlation (activity) image below its P.bleb_activity_prct percentile,
%               not inside a large bright patch.  Overlap with REJECTED suite2p ROIs is allowed: suite2p draws ROIs over many static bright dots
%   None of the criteria looks at the behaviour.
%   C: table row, col (1-based in the mean image), area, bright (x brightness of the accepted ROIs), act_pct (activity percentile)
d = I.sm - I.bg;
spread = 1.4826 * medfilt2(abs(d), [31 31], 'symmetric');
patch = I.bg > prctile(I.bg(I.valid), 98);               % the local background itself is bright: inside an aggregate
pk = imregionalmax(I.sm) & d > P.bleb_contrast * spread & I.sm >= I.level & I.valid & ~patch;
[rows, cols] = find(pk);
near = imdilate(I.acc, strel('disk', P.bleb_gap_px, 0));
vin = sort(I.vc(I.valid));
E = zeros(0, 5);
for i = 1:numel(rows)
    [ix, q] = v4_bleb_mask(I, rows(i), cols(i), P);
    if q.area < P.bleb_area_px(1) || q.area > P.bleb_area_px(2) || ~(q.elong <= P.bleb_max_elong) || ~(q.solidity >= P.bleb_min_solidity); continue; end
    if any(near(ix)); continue; end
    act = 100 * mean(vin <= mean(I.vc(ix)));
    if act > P.bleb_activity_prct; continue; end
    E(end + 1, :) = [rows(i), cols(i), q.area, mean(I.mi(ix)) / I.level, act]; %#ok<AGROW>
end
E = sortrows(E, -4);
keep = true(size(E, 1), 1);
for i = 1:size(E, 1)                                  % one proposal per cluster
    if ~keep(i); continue; end
    j = hypot(E(:, 1) - E(i, 1), E(:, 2) - E(i, 2)) < 8;  j(1:i) = false;
    keep(j) = false;
end
C = array2table(E(keep, :), 'VariableNames', {'row', 'col', 'area', 'bright', 'act_pct'});
end
