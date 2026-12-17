1;
% chay_dk.m: chay bo dieu khien bo sac de xuat vong kin tren DFN (Octave).
% JOBFILE: moi dong  soc0, soc1, Tamb_C, soc_err ; tom tat noi them vao OUTFILE, chuoi theo chu ky ghi log_<ca>.csv
d = getenv('CODEDIR');
addpath(fullfile(d,'dfn')); addpath(fullfile(d,'nmpc')); addpath(fullfile(d,'sac_co_dinh'));
addpath(fullfile(d,'sac_co_dinh','octave_compat')); addpath(pwd);
setenv('NMPC_PLANT_AGING','1');
parp = dfn_params(struct('aging', true));
J = dlmread(getenv('JOBFILE'), ',');
fid = fopen(getenv('OUTFILE'), 'a');
for k = 1:size(J,1)
  j = J(k,:); tic;
  tag = sprintf('%d_%d_%d_e%+d', round(100*j(1)), round(100*j(2)), j(3), round(100*j(4)));
  try
    R = bo_dieu_khien(parp, j(1), j(2), [1 0.8 0.5 0.5 0.5], 273.15 + j(3), struct('Ts', 5, 'Kp', 13.4, 'Ki', 8.0, 'soc_err', j(4), 'rinst', true));
    dlmwrite(['log_' tag '.csv'], R.log, 'precision', '%.7g');
    dlmwrite(['rlog_' tag '.csv'], R.rlog, 'precision', '%.9g');
    fprintf(fid, '%g,%g,%g,%g,%.3f,%.9e,%.9e,%.9e,%.9e,%.4f,%.4f,%.4f,%.6f,%.6f,%d,%s,%.1f\n', j, ...
      R.t_end, R.perm, R.dis.nsei, R.dis.ndl, R.dis.nlam, 1e3*R.eta_min, R.Tmax - 273.15, 1e3*R.Vmax, R.xs_max, R.soc_end, R.complete, R.reason, toc);
  catch err
    fprintf(fid, '%g,%g,%g,%g,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,0,ERR %s,%.1f\n', j, strrep(err.message, ',', ';'), toc);
  end
  fflush(fid);
  printf('%s job %d/%d %.0fs\n', getenv('OUTFILE'), k, size(J,1), toc); fflush(stdout);
end
fclose(fid);
