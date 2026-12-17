function R = bo_dieu_khien(par, soc0, soc1, prof, Tamb, opt)
%BO_DIEU_KHIEN  Bo dieu khien don gian cua bo sac de xuat, chay vong kin tren DFN day du.
%   R = bo_dieu_khien(par, soc0, soc1, prof, Tamb, opt)
% prof: dong [C] cua 5 dai SOC 20 % (bo sac de xuat: [1 0.8 0.5 0.5 0.5]).
% Pin "that" = DFN (plant_run.m). Bo dieu khien chi dung dong va dien ap do duoc,
% lay mau moi Ts giay, giu dong khong doi trong mot chu ky (zero-order hold):
%   1. SOC uoc luong = SOC luc cam + dien tich da nap / dung luong (dem dien tich);
%   2. dong dat I_ref = bang tra theo SOC uoc luong (dong_thiet_ke: bac thang, doi dong ngay tai bien dai);
%   3. vong ap (CV, bo dieu khien PI dang van toc): e = V_cv - V,
%      I_cv <- I_cv + Kp (e - e_truoc) + Ki e, kep trong [0, I_ref]
%      (dang van toc + kep = chong bao hoa tich phan);
%   4. dong cap cho pin I = min(I_ref, I_cv);
%   5. dung khi SOC uoc luong = soc1 hoac I <= C/50; cat bao ve khi V > V_cv + 50 mV
%      hoac T > 45 C.
% SOC luc cam: BMS uoc luong (doc OCV luc nghi) co sai so opt.soc_err (vd +-0.05): SOC uoc luong dau
% = soc0 + soc_err; dung luong = dung luong danh dinh. Dung khi SOC UOC LUONG = soc1.
if nargin < 6, opt = struct(); end
if ~isfield(opt, 'Ts'), opt.Ts = 5; end            % chu ky lay mau [s]
if ~isfield(opt, 'Kp'), opt.Kp = 13.4; end         % Ziegler-Nichols: 0.45 Ku, Ku = 29.8 A/V (10 C, nho nhat)
if ~isfield(opt, 'Ki'), opt.Ki = 8.0; end          % Kp Ts / Ti, Ti = Pu/1.2 = 8.33 s (Pu = 10 s); zn_thu.m
if ~isfield(opt, 'tmax'), opt.tmax = 12*3600; end
if ~isfield(opt, 'Cdis'), opt.Cdis = 0.5; end
if ~isfield(opt, 'soc_err'), opt.soc_err = 0; end
if ~isfield(opt, 'rinst'), opt.rinst = false; end  % ghi dien tro tuc thoi cua pin (cho mo phong mach cong suat)
Csoc = par.neg.Qcap*(par.neg.x100 - par.neg.x0);
sh0 = soc0 + opt.soc_err;                         % SOC uoc luong luc cam
Vcv = v_limit(par); Icut = par.Qnom/50; Qn = par.Qnom; Ts = opt.Ts;
y = dfn_state_soc(par, soc0, Tamb);
trk = aging_track('init', par);
tw = tic;
o = []; L = zeros(0, 12); RL = zeros(0, 7); Iprev = 0; t0 = 0; V = NaN; e0 = NaN; Icv = Inf; Q = 0; nstep = 0; reason = 'time';
while t0 < opt.tmax
    soc_hat = sh0 - Q/Csoc;                        % Q < 0 khi sac (quy uoc DFN)
    Iref = dong_thiet_ke(prof, 100*soc_hat)*Qn;
    if ~isnan(V)
        e = Vcv - V;
        if isnan(e0), e0 = e; end
        Icv = Icv + opt.Kp*(e - e0) + opt.Ki*e; e0 = e;
    end
    Icv = min(max(Icv, 0), Iref);
    I = min(Iref, Icv);
    if I <= Icut, reason = 'Icut'; break; end
    if opt.rinst && (abs(I - Iprev) > 0.01*Qn || mod(nstep, 12) == 0)
        % pin nhin tu mach cong suat (thang micro giay): DFN khong co tu lop kep nen dien ap
        % dau cuc la ham dai so cua dong khi trang thai khuech tan dong bang -> V = E + R_inst i.
        % Do bang cac buoc 0,1 ms tu cung trang thai y: dong Iprev va Iprev + 0,02C (-> R_inst).
        % them diem thu ba tai dong dat moi I (mo ta phi tuyen khi buoc dong lon, vd khoi dong tu 0).
        dI = 0.02*Qn; Ig = [Iprev, Iprev + dI, I]; Vq = [0 0 0];
        for q = 1:3
            sq = struct('mode', 'I', 'value', -Ig(q), 'tmax', 1e-4, 'Tamb', Tamb, 'stop', struct(), 'tout', []);
            oq = plant_run(par, y, sq, aging_track('init', par), struct('dt', 1e-4));
            Vq(q) = oq.V(end);
        end
        Rq = (Vq(2) - Vq(1))/dI;
        % t, I truoc [A], I dat moi [A], V tuc thoi tai I truoc / I truoc + 0,02C / I moi, R_inst [ohm]
        RL(end+1, :) = [t0, Iprev, I, Vq, Rq]; %#ok<AGROW>
    end
    st = struct('mode', 'I', 'value', -I, 'tmax', Ts, 'Tamb', Tamb, ...
        'stop', struct('Vmax', Vcv + 0.05, 'Qstop', -(soc1 - sh0)*Csoc), 'tout', []);
    [s, trk] = plant_run(par, y, st, trk, struct('dt', 1));
    nstep = nstep + 1;
    s.t = s.t + t0; s.step = s.step*0 + nstep;
    o = cat_ser(o, s);
    Iprev = I;
    y = s.y_end; t0 = s.t(end); Q = s.Q(end); V = s.V(end);
    % log moi chu ky: t, SOC uoc luong (dau chu ky), SOC that (dau, cuoi), I_ref, I dat,
    % dong thiet ke theo SOC that dau chu ky, V cuoi, T cuoi, eta min, x_s max, V max trong chu ky
    L(end+1, :) = [t0 - Ts, soc_hat, s.soc(1), s.soc(end), Iref/Qn, I/Qn, ...
        dong_thiet_ke(prof, 100*s.soc(1)), V, s.T(end) - 273.15, 1e3*min(s.eta_sep), max(s.xs_sep), max(s.V)]; %#ok<AGROW>
    r = s.reason{end};
    if strcmp(r, 'Qstop'), reason = 'Qstop'; break; end
    if ~strcmp(r, 'time'), reason = r; break; end
    if s.T(end) > 273.15 + 45, reason = 'Tcut'; break; end
end
R.wall = toc(tw);
R.ser = o; R.log = L; R.rlog = RL; R.reason = reason;
R.t_end = o.t(end); R.soc_end = o.soc(end);
R.complete = any(strcmp(reason, {'Qstop', 'Icut'}));
[R.dis, trk] = eval_discharge(par, y, trk, Tamb, opt.Cdis);
R.perm = R.dis.perm;
R.Vmax = max(o.V); R.Tmax = max(o.T); R.eta_min = min(o.eta_sep); R.xs_max = max(o.xs_sep);
R.trk = trk;
end

function c = dong_thiet_ke(prof, soc)
% dong thiet ke [C] tai SOC [%]: 5 dai 20 %, bac thang (giong cur() trong bo_sac_de_xuat.py, RAMP = False)
b = min(max(floor(soc/20), 0), 4);
c = prof(b + 1);
end

function o = cat_ser(o, s)
f = {'t', 'V', 'I', 'T', 'Q', 'soc', 'xs_sep', 'eta_sep', 'nsei', 'npl', 'ndl', 'step'};
if isempty(o)
    for i = 1:numel(f), o.(f{i}) = s.(f{i}); end
else
    for i = 1:numel(f), o.(f{i}) = [o.(f{i}); s.(f{i})]; end
end
end
