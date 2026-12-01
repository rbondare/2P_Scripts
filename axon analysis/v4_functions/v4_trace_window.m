function W = v4_trace_window(D, G, P)
% V4_TRACE_WINDOW  the stretch of the recording shown as an example (figure 2, and the odd-ones-out panel of figure 4), [t0 t1] in s from its start:
%   P.trace_win when set, else the window of P.trace_win_s with the most variable axon trace among those with both quiet and moving time and pupil data.
%   It is an example, chosen for being informative: no statistics are read from it.
if ~isempty(P.trace_win); W = P.trace_win; return; end
n = v4_num();  t0 = D.tca(1);  tg = G.t - t0;
tc = double(D.X.tcam(:)).' - t0;
d = 2 * sqrt(double(D.X.PupilArea(:)).' / pi);  d(double(D.X.PupilBad(:)).' > 0 | d <= 0) = NaN;
pup = 100 * d / n.pct(d, 99.5);
moving = G.whisk_on;
L = min(P.trace_win_s, tg(end) - tg(1));
st = tg(1):10:max(tg(1), tg(end) - L);
sc = -inf(size(st));
for i = 1:numel(st)
    m = tg >= st(i) & tg <= st(i) + L;
    f = mean(moving(m) > 0.5);
    p = pup(tc >= st(i) & tc <= st(i) + L);
    cov_ = mean(isfinite(p));  if isempty(p); cov_ = 0; end
    sc(i) = std(G.pop(m), 'omitnan') * (0.1 + min(f, 1 - f)) * max(0, cov_ - 0.5);
end
[~, k] = max(sc);
W = [st(k), st(k) + L];
end
