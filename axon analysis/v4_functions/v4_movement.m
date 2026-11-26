function M = v4_movement(D, P, variant)
% V4_MOVEMENT  starts of snout / whisker movement (whisking and nose movement merged), from face_whisk_check/movement_classes.py + start_check.py.
%   moving   whisker-pad motion energy (me_pad, 60 ms Gaussian) above P.move_frac of its 1st-99th percentile range (artifact frames left out of the range)
%   chewing  rhythmic jaw movement (4-9 Hz power of the tracked jaw above the calibrated level) or paw at face (artifact flag); gaps < P.other_gap_s closed;
%            only stretches of >= P.chew_min_s are kept as chewing (paw frames always)
%   start    a run of moving longer than P.bout_min_s, after P.still_before_s without movement or chewing, with no chewing in its first P.clean_after_s
%   variant  'start_check' (default, the current proposal) | 'classes' (movement_classes.py rules: every jaw-rhythm / paw frame counts)
%   M.t start times (s, 2P clock), M.frame start frame (video), M.valid = your clip check passed this recording (NaN = not checked yet)
if nargin < 3; variant = 'start_check'; end
M = struct('t', zeros(0, 1), 'frame', zeros(0, 1), 'dur', zeros(0, 1), 'valid', NaN, 'check_msg', 'your clip check is not scored yet: NOT VALIDATED', ...
    'has_jaw', false, 'note', '', 'n_chew', 0, 'moving_frac', NaN, 'chew_frac', NaN);
if isfile(P.starts_csv)
    C = readtable(P.starts_csv, 'TextType', 'string');
    C = C(C.session == string(D.session) & C.kind == "start", :);
    told = C(fillmissing(C.answer, 'constant', "") ~= "unsure" & fillmissing(C.answer, 'constant', "") ~= "", :);
    if height(told) > 0
        right = ismember(told.answer, ["whiskers", "nose"]) & told.already_moving == 0;
        M.valid = double(mean(right) >= P.start_pass);
        M.check_msg = sprintf('your clip check: %d of %d starts right -> %s', sum(right), height(told), ternary(M.valid == 1, 'PASS', 'FAIL'));
    end
end
if isempty(D.whisker); M.note = 'no whisker csv'; return; end
FPS = 50;
me = double(D.whisker.me_pad(:));  nF = numel(me);  art = double(D.whisker.artifact(:)) > 0;
% Gaussian of 3 frames, reflected edges (scipy default)
sg = 3;  r = floor(4 * sg + 0.5);  k = exp(-0.5 * ((-r:r) / sg) .^ 2);  k = k / sum(k);
pad = conv([flipud(me(1:r)); me; flipud(me(end - r + 1:end))], k(:), 'valid');
n = v4_num();
lo = n.pct(pad(~art), 1);  hi = n.pct(pad(~art), 99);
moving = (pad - lo) / (hi - lo) > P.move_frac;
rhythm = false(nF, 1);
if ~isempty(D.extras) && ~isempty(D.extras.jaw_power)
    jp = double(D.extras.jaw_power(:));  m = min(nF, numel(jp));
    rhythm(1:m) = jp(1:m) > D.extras.jaw_level;
    M.has_jaw = true;
else
    M.note = 'no jaw track: chewing is NOT excluded';
end
other = art | rhythm;
R = n.runs(~other);
for j = 1:size(R, 1)
    if R(j, 1) > 1 && R(j, 2) < nF && R(j, 2) - R(j, 1) + 1 < P.other_gap_s * FPS; other(R(j, 1):R(j, 2)) = true; end
end
if strcmp(variant, 'start_check')
    long_run = false(nF, 1);
    R = n.runs(other);
    for j = 1:size(R, 1)
        if R(j, 2) - R(j, 1) + 1 >= P.chew_min_s * FPS; long_run(R(j, 1):R(j, 2)) = true; end
    end
    M.n_chew = sum(R(:, 2) - R(:, 1) + 1 >= P.chew_min_s * FPS);
    other = long_run | art;
end
still = ~moving & ~other;
before = floor(P.still_before_s * FPS);  clean = floor(P.clean_after_s * FPS);
R = n.runs(moving);
fr = zeros(0, 1);  du = zeros(0, 1);
for j = 1:size(R, 1)
    a = R(j, 1);  b = R(j, 2);  dur = (b - a + 1) / FPS;
    if dur > P.bout_min_s && a > before && all(still(a - before:a - 1)) && ~any(other(a:min(b, a + clean - 1)))
        fr(end + 1, 1) = a;  du(end + 1, 1) = dur; %#ok<AGROW>
    end
end
M.moving_frac = mean(moving);  M.chew_frac = mean(other);
% video frame -> time on the 2P clock (camera samples of the aggregated file are the video frames selected_frameIdx)
tc = double(D.X.tcam(:));  sel = D.frameIdx;
if isempty(sel); sel = (1:numel(tc)).'; end
[tf, loc] = ismember(fr, sel);
M.frame = fr(tf);  M.dur = du(tf);  M.t = tc(loc(tf));
M.all_frames = fr;
end

function v = ternary(c, a, b)
if c; v = a; else; v = b; end
end
