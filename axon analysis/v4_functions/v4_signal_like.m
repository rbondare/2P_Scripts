function [sig, neuropil, slow_ratio] = v4_signal_like(dFF, Fc, fs, P)
% V4_SIGNAL_LIKE  calcium-like traces (xs_common.signal_like_v3, V3 section 5): slow variance well above the white-noise expectation, mostly upward
%   events, Fc > 0.  dFF and Fc are traces x imaging frames.
dFF = double(dFF);  w = max(1, round(P.sig_smooth_s * fs));  nR = size(dFF, 1);
h1 = floor(w / 2);  h2 = w - 1 - h1;
xp = [repmat(dFF(:, 1), 1, h1), dFF, repmat(dFF(:, end), 1, h2)];
dsm = movmean(xp, [h1 h2], 2);  dsm = dsm(:, h1 + 1:end - h2);
dev = dsm - median(dsm, 2);  neg = dev < 0;
sn = max(sqrt(sum(dev .^ 2 .* neg, 2) ./ max(sum(neg, 2), 1)), 1e-7);
dd = diff(dFF, 1, 2);
hf = 1.4826 * median(abs(dd - median(dd, 2)), 2) / sqrt(2);
up = dev > 3 * sn;  dn = dev < -3 * sn;
evp = sum(diff([false(nR, 1), up], 1, 2) == 1, 2);
evn = sum(diff([false(nR, 1), dn], 1, 2) == 1, 2);
slow_ratio = var(dsm, 1, 2) ./ (hf .^ 2 / w + 1e-12);
neuropil = mean(Fc <= 0, 2) > 0.01;
sig = ~neuropil & slow_ratio >= P.slow_ratio_thr & evp >= 2 * max(evn, 1);
end
