E = load('C:\Users\rbondarenko\2P_cache\v4_extras\AnimalRB24_261105_1423_extras.mat');
f = fieldnames(E); disp(f.');
for i = 1:numel(f); v = E.(f{i}); fprintf('%s: %s %s\n', f{i}, class(v), mat2str(size(v))); if isstruct(v); disp(fieldnames(v).'); end; end
