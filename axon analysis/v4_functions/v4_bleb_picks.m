function [T, file] = v4_bleb_picks(session, P)
% V4_BLEB_PICKS  your saved bleb picks of a recording (P.bleb_dir), [] when there are none yet.  T: row, col, selected, source, area, bright, act_pct
file = fullfile(P.bleb_dir, [char(session) '_blebs.csv']);
T = [];
if isfile(file); T = readtable(file, 'TextType', 'string', 'Delimiter', ','); end
end
