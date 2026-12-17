1;
% chay.m: chay danh sach viec (bo sac co dinh tren DFN co lao hoa) bang Octave.
% JOBFILE: moi dong  pid, r1..r5, soc0, soc1, Tamb_C ; ket qua noi them vao OUTFILE.
d = getenv('CODEDIR');
addpath(fullfile(d,'dfn')); addpath(fullfile(d,'nmpc')); addpath(fullfile(d,'sac_co_dinh'));
addpath(fullfile(d,'sac_co_dinh','octave_compat'));
setenv('NMPC_PLANT_AGING','1');
parp = dfn_params(struct('aging', true));
J = dlmread(getenv('JOBFILE'), ',');
fid = fopen(getenv('OUTFILE'), 'a');
for k = 1:size(J,1)
  j = J(k,:); tic;
  try
    R = fixed_window(parp, j(7), j(8), j(2:6), 273.15 + j(9), struct('Cdis', 0.5));
    fprintf(fid, '%d,%g,%g,%g,%g,%g,%g,%g,%g,%.6f,%.9e,%.9e,%.9e,%.9e,%.4f,%.4f,%.4f,%.4f,%d,%s,%.1f\n', j, ...
      R.T_CCCV, R.perm, R.dis.nsei, R.dis.ndl, R.dis.nlam, 1e3*R.eta_min, R.Tmax - 273.15, 1e3*R.Vmax, R.Imax_C, R.complete, R.reason, toc);
  catch err
    fprintf(fid, '%d,%g,%g,%g,%g,%g,%g,%g,%g,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,0,ERR %s,%.1f\n', j, strrep(err.message, ',', ';'), toc);
  end
  fflush(fid);
  printf('%s job %d/%d %.0fs\n', getenv('OUTFILE'), k, size(J,1), toc); fflush(stdout);
end
fclose(fid);
