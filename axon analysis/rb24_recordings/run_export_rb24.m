% Export a FRESH xs file (current aggregated files: refreshed whisking + JawME) for every aggregated RB24 session into a separate folder,
% so the older xs caches (pre-fix-2 whisking, used by other analyses) stay untouched.
% usage: part = 1; nparts = 2; run('run_export_rb24.m')
out_dir = 'C:\Users\rbondarenko\2P_cache\xs_rb24';
sessions = {'AnimalRB24_261021_1630', 'AnimalRB24_261023_1527', 'AnimalRB24_261023_1538', 'AnimalRB24_261027_1456', 'AnimalRB24_261027_1534', 'AnimalRB24_261029_1752', ...
            'AnimalRB24_261030_1744', 'AnimalRB24_261104_1540', 'AnimalRB24_261104_1640', 'AnimalRB24_261104_1651', 'AnimalRB24_261105_1423', 'AnimalRB24_261105_1520', ...
            'AnimalRB24_261105_1549', 'AnimalRB24_261106_1317', 'AnimalRB24_261106_1529', 'AnimalRB24_261106_1555', 'AnimalRB24_261106_1604', 'AnimalRB24_261109_1506', ...
            'AnimalRB24_261111_1452', 'AnimalRB24_261111_1626', 'AnimalRB24_261112_1408'};
addpath('C:\Users\rbondarenko\projects\2P_Scripts\axon analysis\cross_session');
for k = part:nparts:numel(sessions)
    t0 = tic;
    try
        export_xs(sessions{k}, out_dir);
    catch ME
        fprintf(2, 'FAILED %s: %s\n', sessions{k}, getReport(ME));
    end
    fprintf('  (%d/%d, %.1f min)\n', k, numel(sessions), toc(t0) / 60);
end
fprintf('EXPORT_DONE part %d\n', part);
