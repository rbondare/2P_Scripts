function out = v4_enc_cols(mode, varargin)
% V4_ENC_COLS  design columns of the regression model (encoding.py lag_cols / event_cols, fig2_behaviour.prepare)
%   C = v4_enc_cols('lag', x, edges_s, dt)           boxcar means of x over [t + edges(j), t + edges(j+1)) -> N x (numel(edges)-1); NaN where any sample of the window is
%                                                    missing or outside the recording.  Positive lag = the behaviour LATER than the axon sample.
%   C = v4_enc_cols('event', idx0, n, edges_s, dt)   response kernel: column j = 1 on the bins [event + edges(j), event + edges(j+1)) after every event (0-based bins)
%   y = v4_enc_cols('prepare', x, kind, dt, P)       slow drift removed (running median or mean +- P.enc_detrend_s, reflected at the ends), smoothed P.enc_smooth_s; gaps stay gaps
switch mode
    case 'lag';     out = lag_cols(varargin{:});
    case 'event';   out = event_cols(varargin{:});
    case 'prepare'; out = prepare(varargin{:});
    otherwise; error('mode must be lag, event or prepare');
end
end

function C = lag_cols(x, edges_s, dt)
x = double(x(:));  n = numel(x);  ok = isfinite(x);
x(~ok) = 0;                                              % (x .* ok would keep the NaN: NaN * 0 = NaN)
cs = [0; cumsum(x)];  cn = [0; cumsum(double(ok))];
e = round(edges_s(:).' / dt);  i = (0:n - 1).';
C = nan(n, numel(e) - 1);
for j = 1:numel(e) - 1
    lo = i + e(j);  hi = i + e(j + 1);
    v = lo >= 0 & hi <= n;
    loc = min(max(lo, 0), n);  hic = min(max(hi, 0), n);
    full_ = v & (cn(hic + 1) - cn(loc + 1) == hi - lo);
    c = nan(n, 1);
    c(full_) = (cs(hic(full_) + 1) - cs(loc(full_) + 1)) ./ (hi(full_) - lo(full_));
    C(:, j) = c;
end
end

function C = event_cols(idx0, n, edges_s, dt)
e = round(edges_s(:).' / dt);
C = zeros(n, numel(e) - 1);
for o = idx0(:).'
    for j = 1:numel(e) - 1
        a = max(o + e(j), 0);  b = min(o + e(j + 1), n);
        if b > a; C(a + 1:b, j) = C(a + 1:b, j) + 1; end
    end
end
end

function y = prepare(x, kind, dt, P)
nm = v4_num();
x = double(x(:));  ok = isfinite(x);
if sum(ok) < 100; y = nan(size(x)); return; end
i = (1:numel(x)).';
y = interp1(i(ok), x(ok), i);
a = find(ok, 1);  b = find(ok, 1, 'last');  y(1:a) = x(a);  y(b:end) = x(b);
w = 2 * round(P.enc_detrend_s / dt) + 1;  h = (w - 1) / 2;
yp = [flipud(y(1:h)); y; flipud(y(end - h + 1:end))];
if strcmp(kind, 'median'); m = movmedian(yp, w); else; m = movmean(yp, w); end
y = y - m(h + 1:end - h);
y = nm.gauss(y, P.enc_smooth_s / dt);
y(~ok) = NaN;
end
