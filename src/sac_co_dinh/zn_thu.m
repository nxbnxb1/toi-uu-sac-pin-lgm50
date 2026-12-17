function Z = zn_thu(par, Tamb, Kps, opt)
%ZN_THU  Thi nghiem Ziegler-Nichols (phuong phap vong kin, he so toi han) cho vong ap
% cua bo sac, lam truc tiep tren DFN day du.
%   Z = zn_thu(par, Tamb, Kps, opt)
% 1. Dua pin toi diem lam viec cua vong ap: sac 0.5C tu SOC opt.soc0 toi khi V = V_cv.
% 2. Voi moi Kp trong Kps: chi dung khau ti le, lay mau Ts, giu dong trong chu ky:
%       I(k+1) = I0 + Kp (V_cv - V(k)),  kep trong [0, 2C];
%    kich mot lan bang I0 + opt.kick o chu ky dau. Ghi sai lech ap e(k) trong opt.N chu ky.
% 3. Bo xu huong cham (OCV tang khi sac) bang hieu bac hai; he so tang bien do moi chu ky
%    g = (rms cuoi / rms dau)^(1/so chu ky). Dao dong duy tri (g = 1) <=> Kp = Ku.
% Z.Kp, Z.g, Z.Pu (chu ky dao dong tu so lan doi dau), Z.e (chuoi sai lech, mV).
if nargin < 4, opt = struct(); end
if ~isfield(opt, 'Ts'), opt.Ts = 5; end
if ~isfield(opt, 'N'), opt.N = 30; end
if ~isfield(opt, 'soc0'), opt.soc0 = 0.6; end
if ~isfield(opt, 'kick'), opt.kick = 0.05*par.Qnom; end
Qn = par.Qnom; Vcv = v_limit(par); Ts = opt.Ts;
y = dfn_state_soc(par, opt.soc0, Tamb);
trk = aging_track('init', par);
st = struct('mode', 'I', 'value', -0.5*Qn, 'tmax', 6*3600, 'Tamb', Tamb, ...
    'stop', struct('Vmax', Vcv), 'tout', []);
[s, trk0] = plant_run(par, y, st, trk, struct('dt', 30));
y0 = s.y_end; I0 = 0.5*Qn;
Z.soc_cv = s.soc(end); Z.t_cv = s.t(end); Z.Kp = Kps(:); Z.g = NaN(numel(Kps), 1); Z.Pu = Z.g;
Z.e = NaN(opt.N, numel(Kps)); Z.I = Z.e;
for i = 1:numel(Kps)
    y = y0; trk = trk0; I = I0 + opt.kick;
    for k = 1:opt.N
        st = struct('mode', 'I', 'value', -I, 'tmax', Ts, 'Tamb', Tamb, ...
            'stop', struct('Vmax', Vcv + 0.3), 'tout', []);
        [s, trk] = plant_run(par, y, st, trk, struct('dt', Ts));
        y = s.y_end;
        Z.I(k, i) = I/Qn; Z.e(k, i) = 1e3*(Vcv - s.V(end));
        if ~strcmp(s.reason{end}, 'time'), break; end
        I = min(max(I0 + Kps(i)*(Vcv - s.V(end)), 0), 2*Qn);
    end
    e = Z.e(:, i); e = e(~isnan(e));
    d = e(2:end-1) - (e(1:end-2) + e(3:end))/2;          % bo xu huong cham
    n = numel(d); m = max(3, floor(n/3));
    if n >= 2*m
        Z.g(i) = (rms_(d(end-m+1:end))/rms_(d(1:m)))^(1/(n - m));
        sc = sum(diff(sign(d)) ~= 0);                    % so lan doi dau
        if sc > 0, Z.Pu(i) = 2*(n - 1)*Ts/sc; end
    end
end
end

function r = rms_(x)
r = sqrt(mean(x.^2));
end
