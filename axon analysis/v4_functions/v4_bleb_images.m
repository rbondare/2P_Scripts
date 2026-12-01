function I = v4_bleb_images(session, P)
% V4_BLEB_IMAGES  the suite2p images and ROI masks of one recording, used to propose and pick control blebs.
%   I.mi mean image, I.sm lightly smoothed, I.bg local median background, I.vc correlation (activity) image in full-frame coordinates,
%   I.acc / I.rej pixels of accepted / rejected suite2p ROIs, I.level median mean-image value of the accepted-ROI pixels (the brightness of the axons),
%   I.valid pixels inside the registered area, I.stat / I.iscell, I.dir the suite2p plane folder
I = struct();  I.session = char(session);
I.dir = fullfile(P.data_dir, I.session, 'suite2p', 'plane0');
S = load(fullfile(I.dir, 'Fall.mat'), 'ops', 'stat', 'iscell');
ops = S.ops;  I.stat = S.stat;  I.iscell = S.iscell(:, 1) > 0;
I.mi = double(ops.meanImg);  [Ly, Lx] = size(I.mi);  I.Ly = Ly;  I.Lx = Lx;
I.acc = false(Ly, Lx);  I.rej = false(Ly, Lx);
for j = 1:numel(S.stat)
    st = S.stat{j};
    ix = sub2ind([Ly Lx], double(st.ypix(:)) + 1, double(st.xpix(:)) + 1);
    if I.iscell(j); I.acc(ix) = true; else; I.rej(ix) = true; end
end
% the correlation image is cropped by suite2p: meanImg_crop is an exact crop of meanImg and gives the offset
V = double(ops.Vcorr);  [h, w] = size(V);
off = floor([Ly - h, Lx - w] / 2);
if isfield(ops, 'meanImg_crop') && isequal(size(ops.meanImg_crop), [h w]); off = crop_offset(I.mi, double(ops.meanImg_crop)); end
I.vc = zeros(Ly, Lx);  I.vc(off(1) + (1:h), off(2) + (1:w)) = V;
I.valid = false(Ly, Lx);  I.valid(off(1) + (9:h - 8), off(2) + (9:w - 8)) = true;
I.sm = imgaussfilt(I.mi, 1);
I.bg = medfilt2(I.sm, [31 31], 'symmetric');
I.level = median(I.mi(I.acc));
end

function off = crop_offset(full, crop)
% row / column offset of an exact crop
[Ly, Lx] = size(full);  [h, w] = size(crop);  off = floor([Ly - h, Lx - w] / 2);  best = inf;
for dy = 0:Ly - h
    for dx = 0:Lx - w
        d = sum(abs(full(dy + 1, dx + (1:w)) - crop(1, :)));
        if d < best; best = d; off = [dy dx]; end
        if best == 0; return; end
    end
end
end
