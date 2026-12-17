1;
% chay_zn.m: thi nghiem Ziegler-Nichols cho vong ap tren DFN (Octave). JOBFILE: moi dong Tamb_C.
d = getenv('CODEDIR');
addpath(fullfile(d,'dfn')); addpath(fullfile(d,'nmpc')); addpath(fullfile(d,'sac_co_dinh'));
addpath(fullfile(d,'sac_co_dinh','octave_compat')); addpath(pwd);
setenv('NMPC_PLANT_AGING','1');
parp = dfn_params(struct('aging', true));
J = dlmread(getenv('JOBFILE'), ',');
Kps = [5 8 12 18 27 40 60 90];
for k = 1:size(J,1)
  Tc = J(k,1); tic;
  try
    Z = zn_thu(parp, 273.15 + Tc, Kps);
    dlmwrite(sprintf('zn_%d.csv', Tc), [Z.Kp, Z.g, Z.Pu], 'precision', '%.6g');
    dlmwrite(sprintf('zn_e_%d.csv', Tc), Z.e.', 'precision', '%.6g');
    dlmwrite(sprintf('zn_I_%d.csv', Tc), Z.I.', 'precision', '%.6g');
    printf('T %d soc_cv %.4f t_cv %.0f  %.0fs\n', Tc, Z.soc_cv, Z.t_cv, toc);
    disp([Z.Kp, Z.g, Z.Pu]);
  catch err
    printf('T %d ERR %s\n', Tc, err.message);
  end
  fflush(stdout);
end
