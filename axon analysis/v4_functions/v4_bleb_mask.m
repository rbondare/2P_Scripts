function [ix, q] = v4_bleb_mask(I, row, col, P)
% V4_BLEB_MASK  pixels of the spot at (row, col): the connected area above half way between the local background and the peak.
%   ix linear indices into the mean image; q = struct(area, elong, solidity).  A spot that cannot be outlined (too large or flat) becomes a disc of radius 3
R = 12;
rows = max(row - R, 1):min(row + R, I.Ly);  cols = max(col - R, 1):min(col + R, I.Lx);
b = I.bg(row, col);  pk = I.sm(row, col);
L = bwlabel(I.sm(rows, cols) > b + 0.5 * (pk - b), 8);
l = L(row - rows(1) + 1, col - cols(1) + 1);
ok = pk > b && l > 0 && nnz(L == l) <= P.bleb_area_px(2);
if ok
    m = L == l;
    r = regionprops(m, 'MajorAxisLength', 'MinorAxisLength', 'Solidity', 'Area');
    [yy, xx] = find(m);
    ix = sub2ind([I.Ly I.Lx], yy + rows(1) - 1, xx + cols(1) - 1);
    q = struct('area', r(1).Area, 'elong', r(1).MajorAxisLength / max(r(1).MinorAxisLength, 1), 'solidity', r(1).Solidity);
else
    [xx, yy] = meshgrid(cols, rows);
    ix = sub2ind([I.Ly I.Lx], yy((xx - col) .^ 2 + (yy - row) .^ 2 <= 9), xx((xx - col) .^ 2 + (yy - row) .^ 2 <= 9));
    q = struct('area', numel(ix), 'elong', NaN, 'solidity', NaN);
end
ix = ix(:);
end
