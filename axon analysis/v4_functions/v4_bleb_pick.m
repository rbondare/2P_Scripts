function v4_bleb_pick(session, P)
% V4_BLEB_PICK  pick the control blebs of one recording by eye.  Opens the mean image and the correlation (activity) image:
%   green circle   selected bleb (the brightest automatic proposals start selected)
%   yellow circle  other proposal, not selected
%   blue outlines  accepted ROIs (axons);  grey outlines  rejected suite2p ROIs
% Click a circle to select / deselect it; click an empty place to add a spot of your own.  The two small images enlarge the last clicked spot.
% A good bleb is bright, round, isolated (no process running through it) and dark in the correlation image.
% "Save and close" writes P.bleb_dir/<session>_blebs.csv.  Run again to change the picks.
%   v4_bleb_pick('AnimalRB24_261105_1549')
if nargin < 2; P = v4_defaults(); end
assert(usejava('desktop'), 'v4_bleb_pick needs the MATLAB desktop (it is a clicking window)');
fprintf('Blebs: loading the images of %s ...\n', session);
I = v4_bleb_images(session, P);
C = v4_bleb_candidates(I, P);
C = C(1:min(height(C), P.bleb_n_extract), :);
C.selected = (1:height(C)).' <= P.bleb_n_propose;
C.source = repmat("auto", height(C), 1);
S = C(:, {'row', 'col', 'selected', 'source', 'area', 'bright', 'act_pct'});
[old, file] = v4_bleb_picks(session, P);
if ~isempty(old)
    far = arrayfun(@(i) all(hypot(old.row - S.row(i), old.col - S.col(i)) >= 8), (1:height(S)).');
    S = S(far, :);  S.selected(:) = false;
    old.selected = logical(old.selected);  old.source = string(old.source);
    S = [old(:, S.Properties.VariableNames); S];
    fprintf('Blebs: %d picks loaded from %s\n', sum(old.selected), file);
end

fh = figure('Name', ['Pick blebs: ' char(session)], 'Color', 'w', 'Units', 'normalized', 'Position', [0.03 0.05 0.94 0.86], 'NumberTitle', 'off');
a1 = axes(fh, 'Position', [0.02 0.50 0.70 0.45]);  a2 = axes(fh, 'Position', [0.02 0.02 0.70 0.45]);
z1 = axes(fh, 'Position', [0.75 0.55 0.23 0.34]);  z2 = axes(fh, 'Position', [0.75 0.18 0.23 0.34]);
lim1 = prctile(I.mi(I.valid), [1 99.5]);  lim2 = prctile(I.vc(I.valid), [1 99.5]);
big = [a1 a2];  img = {I.mi, I.vc};  lims = {lim1, lim2};
ttl = {'mean image (click here)', 'correlation image = where activity is (click here too)'};
h = gobjects(2, 1);  mk = gobjects(2, 2);
for k = 1:2
    a = big(k);
    h(k) = imagesc(a, img{k});  clim(a, lims{k});  colormap(a, gray);  axis(a, 'image', 'off');  hold(a, 'on');
    contour(a, I.rej, [0.5 0.5], 'Color', [0.55 0.55 0.55], 'LineWidth', 0.3, 'HitTest', 'off', 'PickableParts', 'none');
    contour(a, I.acc, [0.5 0.5], 'Color', [0.20 0.65 1.00], 'LineWidth', 0.7, 'HitTest', 'off', 'PickableParts', 'none');
    mk(k, 1) = plot(a, nan, nan, 'o', 'Color', [1 0.85 0], 'MarkerSize', 9, 'HitTest', 'off', 'PickableParts', 'none');
    mk(k, 2) = plot(a, nan, nan, 'o', 'Color', [0.1 1 0.2], 'MarkerSize', 11, 'LineWidth', 1.5, 'HitTest', 'off', 'PickableParts', 'none');
    title(a, ttl{k}, 'FontWeight', 'normal');
    h(k).ButtonDownFcn = @clicked;
end
linkaxes(big);
info = annotation(fh, 'textbox', [0.75 0.90 0.23 0.08], 'String', '', 'EdgeColor', 'none', 'FontSize', 9, 'Interpreter', 'none');
uicontrol(fh, 'Style', 'pushbutton', 'String', 'Save and close', 'Units', 'normalized', 'Position', [0.75 0.09 0.23 0.05], 'FontWeight', 'bold', 'Callback', @save_);
uicontrol(fh, 'Style', 'pushbutton', 'String', 'Deselect all', 'Units', 'normalized', 'Position', [0.75 0.035 0.11 0.045], 'Callback', @none_);
uicontrol(fh, 'Style', 'pushbutton', 'String', 'Close without saving', 'Units', 'normalized', 'Position', [0.87 0.035 0.11 0.045], 'Callback', @(~, ~) delete(fh));
redraw(0);
fprintf('Blebs: click the circles in the window, then "Save and close".\n');
waitfor(fh);

    function clicked(src, ~)
        pt = src.Parent.CurrentPoint(1, 1:2);  c = round(pt(1));  r = round(pt(2));
        if c < 1 || r < 1 || c > I.Lx || r > I.Ly; return; end
        [dmin, j] = min(hypot(S.row - r, S.col - c));
        if ~isempty(dmin) && dmin <= 8
            S.selected(j) = ~S.selected(j);
        else
            rr = max(r - 4, 1):min(r + 4, I.Ly);  cc = max(c - 4, 1):min(c + 4, I.Lx);      % snap to the local maximum
            W = I.sm(rr, cc);  [~, m] = max(W(:));  [i1, i2] = ind2sub(size(W), m);
            r = rr(i1);  c = cc(i2);
            [ix, q] = v4_bleb_mask(I, r, c, P);
            vin = I.vc(I.valid);
            S(end + 1, :) = {r, c, true, "manual", q.area, mean(I.mi(ix)) / I.level, 100 * mean(vin <= mean(I.vc(ix)))};
            j = height(S);
        end
        redraw(j);
    end

    function redraw(j)
        sel = logical(S.selected);
        for q_ = 1:2
            set(mk(q_, 1), 'XData', S.col(~sel), 'YData', S.row(~sel));
            set(mk(q_, 2), 'XData', S.col(sel), 'YData', S.row(sel));
        end
        t = sprintf('%d blebs selected', sum(sel));
        if j > 0
            ix = v4_bleb_mask(I, S.row(j), S.col(j), P);
            m = false(I.Ly, I.Lx);  m(ix) = true;
            ax_ = [z1 z2];
            for q_ = 1:2
                a_ = ax_(q_);  cla(a_);
                imagesc(a_, img{q_});  clim(a_, lims{q_});  colormap(a_, gray);  axis(a_, 'image', 'off');  hold(a_, 'on');
                contour(a_, m, [0.5 0.5], 'Color', [0.1 1 0.2], 'LineWidth', 1);
                contour(a_, I.acc, [0.5 0.5], 'Color', [0.20 0.65 1.00]);
                xlim(a_, S.col(j) + [-25 25]);  ylim(a_, S.row(j) + [-25 25]);
            end
            if any(I.acc(ix)); warn = ' | OVERLAPS AN ACCEPTED ROI'; elseif any(I.rej(ix)); warn = ' | on a rejected ROI'; else; warn = ''; end
            t = sprintf('%s\nlast: %s, %d px, brightness %.1f x axons,\nactivity percentile %.0f%s', t, S.source(j), S.area(j), S.bright(j), S.act_pct(j), warn);
        end
        info.String = t;
    end

    function none_(~, ~)
        S.selected(:) = false;  redraw(0);
    end

    function save_(~, ~)
        if ~isfolder(P.bleb_dir); mkdir(P.bleb_dir); end
        keep = logical(S.selected) | S.source == "manual";
        keep = keep | S.source == "auto";                       % unselected proposals are stored too, so the window reopens as you left it
        out = S(keep, :);  out.selected = double(out.selected);
        writetable(out, file);
        fprintf('Blebs: %d selected, saved to %s\n', sum(out.selected), file);
        delete(fh);
    end
end
