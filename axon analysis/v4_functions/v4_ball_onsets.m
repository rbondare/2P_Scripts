function t = v4_ball_onsets(G, P, stim_t)
% V4_BALL_ONSETS  running starts on the ball (event_triggered.hyst_onsets): the 1 s smoothed speed crosses P.ball_mid after >= P.ball_quiet_s below it
%   (median < P.ball_lo) and rises above P.ball_hi within P.ball_rise_s; not within P.ball_forbid of a stimulus.  Empty when the ball is not usable
t = zeros(0, 1);
if ~G.loco_ok; return; end
n = v4_num();  dt = G.dt;
x = n.nsmooth(G.speed, 1 / dt);
q = round(P.ball_quiet_s / dt);  r = round(P.ball_rise_s / dt);
forbid = false(1, G.nb);
for o = stim_t(:).'
    a = floor((o + P.ball_forbid(1) - G.e0) / dt) + 1;  b = floor((o + P.ball_forbid(2) - G.e0) / dt) + 1;
    forbid(max(a, 1):min(b, G.nb)) = true;
end
i = q + 1;  nb = G.nb;
while i < nb - r - 1
    if isfinite(x(i)) && x(i - 1) <= P.ball_mid && x(i) > P.ball_mid
        pre = x(i - q:i - 1);  post = x(i + 1:i + r);
        if all(isfinite(pre)) && all(isfinite(post)) && max(pre) < P.ball_mid && median(pre) < P.ball_lo && max(post) > P.ball_hi && ~forbid(i)
            t(end + 1, 1) = G.t(i); %#ok<AGROW>
            i = i + q;  continue;
        end
    end
    i = i + 1;
end
end
