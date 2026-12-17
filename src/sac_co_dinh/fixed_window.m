function R = fixed_window(par, soc0, soc1, rates, Tamb, opt)
%FIXED_WINDOW  Sac bang bo sac co dinh nhieu bac tren DFN day du, cho mot vung SOC.
%   R = fixed_window(par, soc0, soc1, rates, Tamb, opt)
% rates(b): dong [C] tren dai SOC b = [edges(b), edges(b+1)), mac dinh 5 dai 20 %.
% Dong chi phu thuoc SOC hien tai (BMS dem dien tich), khong doc nhiet do, nen
% dung duoc cho moi SOC dau / SOC cuoi.
% Luat sac (giong cccv_window.m, chi khac dong CC doi theo dai):
%   - dai b: dong rates(b).Qnom toi dinh dai (hoac soc1) HOAC V = V_cv;
%   - khi cham V_cv: giu V_cv (CV). Sang dai moi, neu dong CV con lon hon
%     rates(b) thi quay lai CC voi rates(b) (dong khong vuot gioi han cua dai);
%   - dung khi SOC = soc1 hoac |I| <= C/50 (Icut, nhu CCCV).
% Cham diem: Li mat vinh vien sau sac + xa ve soc0 voi opt.Cdis (eval_discharge.m).
if nargin < 6, opt = struct(); end
if ~isfield(opt, 'dt'), opt.dt = 10; end
if ~isfield(opt, 'tmax'), opt.tmax = 12*3600; end
if ~isfield(opt, 'Cdis'), opt.Cdis = 0.5; end
if ~isfield(opt, 'edges'), opt.edges = linspace(0, 1, numel(rates) + 1); end
e = opt.edges;
Csoc = par.neg.Qcap*(par.neg.x100 - par.neg.x0);
Vcv = v_limit(par); Icut = par.Qnom/50;
y = dfn_state_soc(par, soc0, Tamb);
trk = aging_track('init', par);
tw = tic;
o = []; reasons = {}; t0 = 0; cv = false; nstep = 0; done = false;
b0 = find(soc0 >= e(1:end-1) - 1e-9, 1, 'last');
for b = b0:numel(rates)
    top = min(e(b+1), soc1);
    if top <= soc0 + 1e-9, continue; end
    Qb = -(top - soc0)*Csoc;
    Ib = rates(b)*par.Qnom;
    if cv && ~isempty(o) && abs(o.I(end)) > Ib*(1 + 1e-6)
        cv = false;           % dong CV dang lon hon gioi han dai moi -> CC voi gioi han do
    end
    while true
        if cv
            st = struct('mode', 'V', 'value', Vcv, 'tmax', opt.tmax, 'Tamb', Tamb, ...
                'stop', struct('Icut', Icut, 'Qstop', Qb), 'tout', []);
        else
            st = struct('mode', 'I', 'value', -Ib, 'tmax', opt.tmax, 'Tamb', Tamb, ...
                'stop', struct('Vmax', Vcv, 'Qstop', Qb), 'tout', []);
        end
        [s, trk] = plant_run(par, y, st, trk, struct('dt', opt.dt));
        nstep = nstep + 1;
        s.t = s.t + t0; s.step = s.step*0 + nstep;
        o = cat_ser(o, s);
        t0 = s.t(end); y = s.y_end; r = s.reason{end}; reasons{end+1} = r; %#ok<AGROW>
        if strcmp(r, 'Vmax') && ~cv
            cv = true;        % CC cham V_cv -> CV trong cung dai
            continue;
        end
        break;
    end
    if ~strcmp(r, 'Qstop'), done = true; break; end   % Icut (xong), hoac dung bat thuong
    if top >= soc1 - 1e-9, done = true; break; end
end
R.wall = toc(tw);
R.ser = o; R.reasons = reasons; R.reason = strjoin(reasons, '+');
R.T_CCCV = o.t(end);
R.soc_end = o.soc(end);
R.complete = done && any(strcmp(reasons{end}, {'Qstop', 'Icut'}));
R.nsei = trk.nsei; R.npl = trk.npl; R.ndl = trk.ndl;
[R.dis, trk] = eval_discharge(par, y, trk, Tamb, opt.Cdis);
R.perm = R.dis.perm;
R.Vmax = max(o.V); R.Tmax = max(o.T); R.eta_min = min(o.eta_sep); R.xs_max = max(o.xs_sep);
R.Imax_C = max(abs(o.I))/par.Qnom;
R.trk = trk; R.y_end = y;
end

function o = cat_ser(o, s)
f = {'t', 'V', 'I', 'T', 'Q', 'soc', 'xs_sep', 'xs_max', 'xsp_min', 'dphi_sep', 'eta_sep', 'eta_min', 'nsei', 'npl', 'ndl', 'step'};
if isempty(o)
    for i = 1:numel(f), o.(f{i}) = s.(f{i}); end
else
    for i = 1:numel(f), o.(f{i}) = [o.(f{i}); s.(f{i})]; end
end
end
