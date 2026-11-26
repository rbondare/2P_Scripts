function S = v4_saccade_detect(D, P)
% V4_SACCADE_DETECT  saccade onsets from the 50 Hz eye position (port of paper_figures/event_triggered.detect_saccades, validated on RB24_261105_1423).
%   displacement over P.sacc_move_s of the median-filtered position above max(P.sacc_deg, median + P.sacc_mad x MAD), blink / bad-pupil frames excluded,
%   refractory P.sacc_refrac_s; onset = first frame in which the eye has moved.  S.t onset times, S.amp displacement (deg), S.dir sign of the azimuth change
tc = double(D.X.tcam(:));
ae = double(D.X.PupilAzElRaw);  if size(ae, 1) ~= 2; ae = ae.'; end
az = ae(1, :).';  el = ae(2, :).';  bad = double(D.X.PupilBad(:)) > 0;
S = struct('t', zeros(0, 1), 'amp', zeros(0, 1), 'dir', zeros(0, 1), 'thr', NaN, 'rate', 0);
if numel(tc) < 100 || mean(isfinite(az)) < 0.5; return; end
fs = 1 / median(diff(tc));
a = med5(az);  e = med5(el);
k = max(1, round(0.1 * fs));  if P.sacc_move_s ~= 0.1; k = max(1, round(P.sacc_move_s * fs)); end
dd = hypot(a(k + 1:end) - a(1:end - k), e(k + 1:end) - e(1:end - k));
dd = [dd; zeros(k, 1)];
md = 1.4826 * median(abs(dd - median(dd)));
thr = max(P.sacc_deg, median(dd) + P.sacc_mad * md);
w = bitor(floor(0.5 * fs), 1);
badm = conv(double(bad), ones(w, 1), 'same') > 0;
cand = find(dd(2:end) >= thr & dd(1:end - 1) < thr & ~badm(2:end)) + 1;
keep = zeros(0, 1);  lastt = -1e9;
for c = cand.'
    if tc(c) - lastt >= P.sacc_refrac_s; keep(end + 1, 1) = c;  lastt = tc(c); end %#ok<AGROW>
end
v = [0; hypot(diff(a), diff(e))];                                   % v(j) = movement from frame j-1 to j
onset = zeros(numel(keep), 1);  nn = numel(v);
for m = 1:numel(keep)
    c = keep(m);
    rng_ = c + 1:min(c + k, nn);
    [pk, j] = max(v(rng_));  j = rng_(j);
    while j - 1 > c && v(j - 1) >= P.sacc_onset_frac * pk; j = j - 1; end
    onset(m) = j;
end
S.t = tc(onset);
i = min(keep, numel(tc) - k);
da = a(i + k) - a(i);  de = e(i + k) - e(i);
S.amp = hypot(da, de);  S.dir = sign(da);  S.thr = thr;
S.rate = numel(keep) / ((tc(end) - tc(1)) / 60);
end

function y = med5(x)
% median filter of 5 samples with reflected edges (scipy default of median_filter)
x(~isfinite(x)) = median(x(isfinite(x)));
xp = [x(2); x(1); x; x(end); x(end - 1)];
y = movmedian(xp, 5);
y = y(3:end - 2);
end
