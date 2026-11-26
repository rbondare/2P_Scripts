function B = v4_blocks(D, P)
% V4_BLOCKS  stimulus blocks of a visual recording, the recorded grey screens around looming blocks (tests of axon_analysis_V3 section 2) and the
%   correlation epochs.  B.blk (table), B.grey_seg (pre and post windows), B.lk (looming blocks with grey), B.epochs (spontaneous / grey, each stimulus)
S = D.S;  tca = D.tca;  X = D.X;  nB = numel(S);
key = string(X.blk_key(:));  span = reshape(double(X.blk_span), [], 2);  inter = logical(X.blk_interrupted(:));
t0 = span(:, 1);  t1 = span(:, 2);
pre = zeros(nB, 1);  post = zeros(nB, 1);  isl = false(nB, 1);
for k = 1:nB
    sp = struct();  if isfield(S, 'specParams') && isstruct(S(k).specParams); sp = S(k).specParams; end
    if isfield(sp, 'pre_grey_t') && isscalar(sp.pre_grey_t) && isfinite(sp.pre_grey_t); pre(k) = sp.pre_grey_t; end
    if isfield(sp, 'post_grey_t') && isscalar(sp.post_grey_t) && isfinite(sp.post_grey_t); post(k) = sp.post_grey_t; end
    isl(k) = strcmp(S(k).type, 'looming');
end
% a declared grey counts only if the imaging covers it, it does not lie on another block, and the log agrees
dt = median(diff(tca));
seg_i = [1, find(diff(tca) > 1.5 * dt) + 1];
seg_a = tca(seg_i);  seg_b = tca([seg_i(2:end) - 1, numel(tca)]) + dt;
decl = isl & (pre > 0 | post > 0);  rec = false(nB, 1);  why = strings(nB, 1);
for k = find(decl).'
    w = strings(0, 1);
    j = find(seg_a <= t0(k) & seg_b >= t1(k), 1);
    if isempty(j)
        w(end + 1) = "block not inside continuous imaging";
    else
        slack = [(t0(k) - pre(k)) - seg_a(j), seg_b(j) - (t1(k) + post(k))];
        if any(slack < -P.grey_cov_tol_s); w(end + 1) = "imaging does not cover it"; end
    end
    for q = setdiff(1:nB, k)
        for ww = {[t0(k) - pre(k), t0(k)], [t1(k), t1(k) + post(k)]}
            if min(t1(q), ww{1}(2)) - max(t0(q), ww{1}(1)) > P.grey_cov_tol_s; w(end + 1) = "overlaps block " + q; end %#ok<AGROW>
        end
    end
    try
        ft = S(k).Frameinfo.frametime(~isnan(S(k).Frameinfo.frame_count));
        glog = seconds(S(k).timeend - ft(end));
        if post(k) > 0 && abs(glog - post(k)) > P.grey_cov_tol_s; w(end + 1) = "log ends the block " + round(glog, 1) + " s after its last frame"; end
    catch
    end
    why(k) = strjoin(unique(w), '; ');  rec(k) = isempty(w);
end
lost = decl & ~rec;  pre(lost) = 0;  post(lost) = 0;
lk = find(isl & pre > 0 & post > 0 & ~inter).';
pre_w  = [t0(lk) - P.grey_gap_pre_s - P.grey_win_s, t0(lk) - P.grey_gap_pre_s];
post_w = [t1(lk) + P.grey_gap_post_s, t1(lk) + P.grey_gap_post_s + P.grey_win_s];
B = struct();
B.blk = table((1:nB).', key, t0, t1, pre, post, inter, why, 'VariableNames', {'blk', 'key', 't0', 't1', 'grey_pre', 'grey_post', 'interrupted', 'grey_problem'});
B.lk = lk;  B.pre_w = pre_w;  B.post_w = post_w;  B.grey_seg = [pre_w; post_w];
B.bracketed = any(isl & (pre > 0 | post > 0 | key == "loom_recede"));
B.a0 = t0 - pre;  B.a1 = t1 + post;
disp(B.blk);
%% epochs: grey (or the spontaneous block) first, then every stimulus type
E = struct('name', {}, 'win', {});
sp = find(key == "spont" & ~inter);
if ~isempty(B.grey_seg)
    E(end + 1) = struct('name', 'grey', 'win', B.grey_seg);
end
if ~isempty(sp); E(end + 1) = struct('name', 'spontaneous', 'win', [t0(sp), t1(sp)]); end
% the 'spontaneous' epoch of the spontaneous panels: the grey windows of the bracketed design (as V3), else the spontaneous block
B.sp_epoch = [];  if ~isempty(E); B.sp_epoch = 1; end
names = unique(key(key ~= "spont" & ~inter), 'stable');
for i = 1:numel(names)
    m = key == names(i) & ~inter;
    E(end + 1) = struct('name', char(names(i)), 'win', [t0(m), t1(m)]); %#ok<AGROW>
end
B.epochs = E;
end
