function E = v4_bleb_extract(session, P, spots)
% V4_BLEB_EXTRACT  raw traces of spots from the registered movie (suite2p data.bin), with a suite2p-like neuropil ring; cached per recording.
%   spots  table or matrix [row col] (1-based in the mean image); leave out to read the P.bleb_n_extract brightest proposals and your picks
%   E.F, E.Fneu [spots x frames] (order of spots), E.px / E.neu (pixel indices), E.row, E.col
% One read of the whole movie takes minutes (about 50 MB/s from Z:). Spots already in the cache are not read again.
% A first accepted ROI is read in the same pass and compared with suite2p's trace: the function stops if they disagree (wrong pixel order or file).
I = [];
if nargin < 3 || isempty(spots)
    I = v4_bleb_images(session, P);
    C = v4_bleb_candidates(I, P);
    spots = [C.row, C.col];  spots = spots(1:min(end, P.bleb_n_extract), :);
    old = v4_bleb_picks(session, P);
    if ~isempty(old); spots = unique([spots; old.row(old.selected > 0), old.col(old.selected > 0)], 'rows', 'stable'); end
elseif istable(spots)
    spots = [spots.row, spots.col];
end
assert(~isempty(spots), 'No bleb spots for %s', session);
if ~isfolder(P.bleb_cache); mkdir(P.bleb_cache); end
file = fullfile(P.bleb_cache, [char(session) '.mat']);
K = struct('row', zeros(0, 1), 'col', zeros(0, 1), 'F', [], 'Fneu', [], 'px', {cell(0, 1)}, 'neu', {cell(0, 1)}, 'bin_date', NaN, 'check_r', NaN);
bin = fullfile(P.data_dir, char(session), 'suite2p', 'plane0', 'data.bin');
src = dir(bin);
if isfile(file)
    q = load(file, 'K');
    if isempty(src) || q.K.bin_date == src.datenum; K = q.K; end
end
have = ismember(spots, [K.row, K.col], 'rows');
todo = unique(spots(~have, :), 'rows', 'stable');
if ~isempty(todo)
    assert(~isempty(src), 'The registered movie is not there: %s', bin);
    if isempty(I); I = v4_bleb_images(session, P); end
    Ly = I.Ly;  Lx = I.Lx;
    nT = src.bytes / (Ly * Lx * 2);
    assert(nT == round(nT), 'data.bin does not hold whole frames of %d x %d', Ly, Lx);
    %% pixels of every spot and of its neuropil ring
    allroi = imdilate(I.acc | I.rej, strel('disk', 1, 0));
    inner = false(Ly, Lx);  inner(2:end - 1, 2:end - 1) = true;
    [xx, yy] = meshgrid(1:Lx, 1:Ly);
    nS = size(todo, 1);  px = cell(nS, 1);  neu = cell(nS, 1);
    for i = 1:nS
        px{i} = v4_bleb_mask(I, todo(i, 1), todo(i, 2), P);
        m = false(Ly, Lx);  m(px{i}) = true;
        ex = imdilate(m, strel('disk', 3, 0)) | allroi | ~inner;
        dist = max(abs(xx - todo(i, 2)), abs(yy - todo(i, 1)));
        for rad = 8:4:80
            ring = find(dist <= rad & ~ex);
            if numel(ring) >= P.bleb_min_neu_px; break; end
        end
        neu{i} = ring;
    end
    %% the check ROI
    j = find(I.iscell, 1);  st = I.stat{j};
    ov = false(numel(st.ypix), 1);  if isfield(st, 'overlap'); ov = logical(st.overlap(:)); end
    cpx = sub2ind([Ly Lx], double(st.ypix(~ov)) + 1, double(st.xpix(~ov)) + 1);  cpx = cpx(:);
    lam = double(st.lam(~ov));  lam = lam(:) / sum(lam);
    %% weights on file order (data.bin stores the rows of every frame one after the other)
    to_file = @(ix) file_index(ix, Ly, Lx);
    sets = [px; neu; {cpx}];
    wts = [cellfun(@(v) ones(numel(v), 1) / numel(v), [px; neu], 'UniformOutput', false); {lam}];
    fi = cellfun(to_file, sets, 'UniformOutput', false);
    used = unique(vertcat(fi{:}));
    ri = zeros(Lx * Ly, 1);  ri(used) = 1:numel(used);
    W = sparse(cell2mat(arrayfun(@(k) k * ones(numel(fi{k}), 1), (1:numel(fi)).', 'UniformOutput', false)), ri(vertcat(fi{:})), vertcat(wts{:}), numel(fi), numel(used));
    %% one pass through the movie
    Y = zeros(numel(fi), nT, 'single');
    chunk = 500;  t0 = tic;  last = 0;
    fprintf('Blebs: reading %.0f GB of %s for %d spots ...\n', src.bytes / 1e9, session, nS);
    fid = fopen(bin, 'r');  assert(fid > 0, 'Cannot open %s', bin);
    closer = onCleanup(@() fclose(fid));
    for a = 1:chunk:nT
        n_ = min(chunk, nT - a + 1);
        X = fread(fid, [Lx * Ly, n_], '*int16');
        assert(size(X, 2) == n_, 'data.bin ended early');
        Y(:, a:a + n_ - 1) = single(W * double(X(used, :)));
        if toc(t0) - last > 60
            last = toc(t0);
            fprintf('  %3.0f %% (%.0f min left)\n', 100 * (a + n_ - 1) / nT, last / (a + n_ - 1) * (nT - a - n_ + 1) / 60);
        end
    end
    clear closer
    Fs = load(fullfile(I.dir, 'Fall.mat'), 'F');
    assert(size(Fs.F, 2) == nT, 'data.bin has %d frames, suite2p F has %d', nT, size(Fs.F, 2));
    r = corrcoef(double(Y(end, :)), double(Fs.F(j, :)));  r = r(1, 2);
    assert(r > 0.99, 'Check ROI read from data.bin does not match suite2p (r = %.3f): bleb traces would be wrong', r);
    if ~isempty(K.row); assert(size(K.F, 2) == nT, 'Cached traces have another length: delete %s', file); end
    K.row = [K.row; todo(:, 1)];  K.col = [K.col; todo(:, 2)];
    K.F = [K.F; Y(1:nS, :)];  K.Fneu = [K.Fneu; Y(nS + 1:2 * nS, :)];
    K.px = [K.px; px];  K.neu = [K.neu; neu];  K.bin_date = src.datenum;  K.check_r = r;
    save(file, 'K', '-v7.3');
    fprintf('Blebs: %d spots read in %.1f min (check ROI against suite2p: r = %.4f)\n', nS, toc(t0) / 60, r);
end
[~, at] = ismember(spots, [K.row, K.col], 'rows');
E = struct('F', double(K.F(at, :)), 'Fneu', double(K.Fneu(at, :)), 'px', {K.px(at)}, 'neu', {K.neu(at)}, 'row', K.row(at), 'col', K.col(at), 'check_r', K.check_r);
end

function f = file_index(ix, Ly, Lx)
[r, c] = ind2sub([Ly Lx], ix(:));
f = (r - 1) * Lx + c;
end
