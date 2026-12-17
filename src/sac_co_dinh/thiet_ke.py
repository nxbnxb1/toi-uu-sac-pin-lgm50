"""Thiet ke MOT cach sac co dinh (nhieu bac theo SOC + CV) tu du lieu luoi DFN da chay.

Khong chay lai mo phong. Chi dung tai_lieu/ket_qua_luoi/grid_all.csv (CCCV 0.3/0.5/1C x 15 vung x 10/25/40 C,
NMPC k=1, k=Inf). Python thuan, khong can thu vien ngoai.

Phuong phap (chi tiet: tai_lieu/sac_co_dinh.md):
 1. Mo hinh thay the theo dai SOC 20 %:  y(w,p,T) = y_CCCV(w,0.3C,T) + sum_{b in w} d_y(b, C_b, T),
    y = Li mat vinh vien hoac thoi gian sac; d_y(b,0.3C,T)=0; d_y(b,C,T) khop binh phuong toi thieu tren cac
    vung CCCV da chay xong; noi suy tuyen tinh theo C giua 0.3, 0.5, 1C.
 2. An toan: eta_band(b,C,T) = min eta_Li cua moi vung CCCV ket thuc o dinh dai b voi dong C; yeu cau >= 45 mV
    va Tmax <= 45 C o CA BA nhiet do (bo sac khong doc nhiet do).
 3. Ho cach sac: dong C_b khong tang theo SOC, buoc 0.05C trong [0.3, 1]C, cuoi cung giu ap V_cv.
 4. Muc tieu: tong Li mat va tong thoi gian tren 15 vung x 3 nhiet do (moi dieu kien nhu nhau), so voi CCCV 0.5C;
    lay bien Pareto, chon diem J = L/L_ref + t/t_ref nho nhat.
"""
import csv, itertools, os, sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
GRID = os.path.join(ROOT, 'tai_lieu', 'ket_qua_luoi', 'grid_all.csv')
OUT = os.path.join(ROOT, 'tai_lieu', 'sac_co_dinh')
RATES = (0.3, 0.5, 1.0)
TEMPS = (10, 25, 40)
ETA_MIN = 45.0      # mV, giong NMPC
T_MAX = 45.0        # C
NB = 5              # dai 0-20, ..., 80-100

def bands(w):
    a, b = map(int, w.split('-')); return list(range(a // 20, b // 20))

def lstsq(A, y):
    n = len(A[0])
    M = [[sum(A[k][i] * A[k][j] for k in range(len(A))) for j in range(n)] +
         [sum(A[k][i] * y[k] for k in range(len(A)))] for i in range(n)]
    for i in range(n):                      # cot khong duoc xac dinh -> 0
        if abs(M[i][i]) < 1e-12:
            M[i] = [0.0] * n + [0.0]; M[i][i] = 1.0
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(M[r][i])); M[i], M[p] = M[p], M[i]
        for r in range(n):
            if r != i:
                f = M[r][i] / M[i][i]; M[r] = [x - f * z for x, z in zip(M[r], M[i])]
    return [M[i][n] / M[i][i] for i in range(n)]

TOL = 0.1

def _f(x):
    try: return float(x)
    except ValueError: return 0.0

def load():
    R = list(csv.DictReader(open(GRID)))
    cccv, nmpc = {}, {}
    for r in R:
        key = (r['window'], float(r['Cbase']), int(r['Tamb_C']))
        if key not in cccv:
            # vi pham CCCV: bo qua vuot nguong do nhieu so (< 0,1 mV / 0,1 K), vd vuot ap 1e-9 mV
            if r['cccv_status'] == 'cccv_vi_pham' and all(_f(r[c]) <= TOL for c in ('cccv_viol_V_mV', 'cccv_viol_eta_mV', 'cccv_viol_T_K')):
                r = dict(r); r['cccv_status'] = 'ok'
            cccv[key] = r
        if r['method'] == 'nmpc':
            nmpc[(r['window'], float(r['Cbase']), int(r['Tamb_C']), r['k'])] = r
    W = sorted({k[0] for k in cccv}, key=lambda w: tuple(map(int, w.split('-'))))
    return cccv, nmpc, W

def X(w):
    bs = bands(w); return [1.0 if i in bs else 0.0 for i in range(NB)]

def _fit(cccv, ws, C, T, col, scale, fixed):
    """LS cho cac dai chua co trong fixed (dict b->gia tri), tren cac vung ws."""
    free = [b for b in range(NB) if b not in fixed]
    A, y = [], []
    for w in ws:
        x = X(w)
        val = (float(cccv[(w, C, T)][col]) - float(cccv[(w, 0.3, T)][col])) * scale
        val -= sum(fixed[b] * x[b] for b in fixed)
        if any(x[b] for b in free): A.append([x[b] for b in free]); y.append(val)
    h = dict(fixed)
    if free and A:
        sol = lstsq(A, y)
        ident = [b for i, b in enumerate(free) if any(a[i] for a in A)]
        for i, b in enumerate(free):
            if b in ident: h[b] = sol[i]
    return h

def fit_band(cccv, ws_all, C, T, col, scale):
    """Hai buoc: (1) chi vung CCCV an toan (status ok); (2) dai con lai: them vung vi pham nhung da chay xong."""
    ok = [w for w in ws_all if cccv[(w, C, T)]['cccv_status'] == 'ok' and cccv[(w, 0.3, T)]['cccv_status'] == 'ok']
    done = [w for w in ws_all if cccv[(w, C, T)]['cccv_status'] != 'cccv_vi_pham_chua_xong']
    h = _fit(cccv, ok, C, T, col, scale, {})
    h = _fit(cccv, done, C, T, col, scale, h)
    return [h.get(b, 0.0) for b in range(NB)]

def fit_deltas(cccv, W, col, scale, exclude=None):
    """d[(C,T)] = NB phan chenh theo dai so voi 0.3C; kem sai so bo-1-vung (LOO)."""
    d, loo = {}, {}
    for T in TEMPS:
        d[(0.3, T)] = [0.0] * NB
        for C in RATES[1:]:
            d[(C, T)] = fit_band(cccv, W, C, T, col, scale)
            errs = []
            for w in W:
                if cccv[(w, C, T)]['cccv_status'] != 'ok': continue
                h = fit_band(cccv, [x for x in W if x != w], C, T, col, scale)
                y = (float(cccv[(w, C, T)][col]) - float(cccv[(w, 0.3, T)][col])) * scale
                p = sum(a * b for a, b in zip(X(w), h))
                errs.append((w, abs(p - y) / (float(cccv[(w, C, T)][col]) * scale)))
            loo[(C, T)] = errs
    return d, loo

def interp(vals, C, inv=False):
    """vals: dict rate->value; noi suy tuyen tinh theo C (inv=False) hoac theo 1/C (inv=True, cho thoi gian)."""
    xs = RATES
    f = (lambda c: 1.0 / c) if inv else (lambda c: c)
    if C <= xs[0]: return vals[xs[0]]
    for a, b in zip(xs, xs[1:]):
        if C <= b + 1e-12:
            t = (f(C) - f(a)) / (f(b) - f(a)); return vals[a] + t * (vals[b] - vals[a])
    return vals[xs[-1]]

def on_grid(C):
    return any(abs(C - r) < 1e-9 for r in RATES)

def eta_band(cccv, W):
    """eta[(b,C,T)] = min eta_min over windows ending at top of band b, rate C; Tmax likewise (max)."""
    eta, tmax = {}, {}
    for b in range(NB):
        top = 20 * (b + 1)
        ws = [w for w in W if int(w.split('-')[1]) == top]
        for C in RATES:
            for T in TEMPS:
                rows = [cccv[(w, C, T)] for w in ws]
                eta[(b, C, T)] = min(float(r['cccv_eta_min_mV']) for r in rows)
                tmax[(b, C, T)] = max(float(r['cccv_Tmax_C']) for r in rows)
    return eta, tmax

class Surrogate:
    def __init__(self, cccv, W, exclude=None):
        self.cccv, self.W = cccv, W
        self.dL, self.looL = fit_deltas(cccv, W, 'cccv_perm_mAh', 1e3, exclude)   # uAh
        self.dt, self.loot = fit_deltas(cccv, W, 'T_CCCV_s', 1.0, exclude)        # s
        self.eta, self.tmax = eta_band(cccv, W)
        # bien cho noi suy eta: bo muc 0.5C, noi suy 0.3<->1C, lay muc lac quan lon nhat (mV)
        t5 = (0.5 - 0.3) / 0.7
        self.eta_margin = max(0.0, max(self.eta[(b, 0.3, T)] + t5 * (self.eta[(b, 1.0, T)] - self.eta[(b, 0.3, T)])
                                       - self.eta[(b, 0.5, T)] for b in range(NB) for T in TEMPS))

    def band_val(self, d, b, C, T, inv=False):
        return interp({c: d[(c, T)][b] for c in RATES}, C, inv)

    def predict(self, prof, w, T):
        L = float(self.cccv[(w, 0.3, T)]['cccv_perm_mAh']) * 1e3
        t = float(self.cccv[(w, 0.3, T)]['T_CCCV_s'])
        for b in bands(w):
            L += self.band_val(self.dL, b, prof[b], T)
            t += self.band_val(self.dt, b, prof[b], T, inv=True)
        return L, t

    def safe(self, prof):
        for b in range(NB):
            for T in TEMPS:
                e = interp({c: self.eta[(b, c, T)] for c in RATES}, prof[b])
                tm = interp({c: self.tmax[(b, c, T)] for c in RATES}, prof[b])
                need = ETA_MIN if on_grid(prof[b]) else ETA_MIN + self.eta_margin
                if e < need or tm > T_MAX: return False
        return True

def totals(S, prof, W):
    L = t = 0.0
    for w in W:
        for T in TEMPS:
            l, tt = S.predict(prof, w, T); L += l; t += tt
    return L, t

def cccv_totals(cccv, W, C):
    L = sum(float(cccv[(w, C, T)]['cccv_perm_mAh']) * 1e3 for w in W for T in TEMPS)
    t = sum(float(cccv[(w, C, T)]['T_CCCV_s']) for w in W for T in TEMPS)
    bad = sum(1 for w in W for T in TEMPS if cccv[(w, C, T)]['cccv_status'] != 'ok')
    return L, t, bad

def main():
    os.makedirs(OUT, exist_ok=True)
    cccv, nmpc, W = load()
    S = Surrogate(cccv, W)
    grid = [round(0.3 + 0.05 * i, 2) for i in range(15)]          # 0.30 .. 1.00
    cands = []
    for prof in itertools.product(grid, repeat=NB):
        if any(prof[i + 1] > prof[i] + 1e-9 for i in range(NB - 1)): continue   # khong tang theo SOC
        if not S.safe(prof): continue
        L, t = totals(S, prof, W)
        cands.append((prof, L, t))
    # moc so sanh: CCCV 0.5C du bao boi CHINH mo hinh thay the (de so sanh nhat quan); so that cung in ra
    Lr, tr = totals(S, (0.5,) * NB, W)
    # Pareto
    cands.sort(key=lambda c: (c[2], c[1]))
    pareto, best = [], float('inf')
    for c in cands:
        if c[1] < best - 1e-9: pareto.append(c); best = c[1]
    J = lambda c: c[1] / Lr + c[2] / tr
    rec = min(pareto, key=J)
    pick = lambda xs, key: min(xs, key=key) if xs else None
    same_t = pick([c for c in cands if c[2] <= tr * (1 + 1e-9)], lambda c: c[1])
    same_L = pick([c for c in cands if c[1] <= Lr * (1 + 1e-9)], lambda c: c[2])

    with open(os.path.join(OUT, 'thiet_ke_pareto.csv'), 'w', newline='') as f:
        wr = csv.writer(f); wr.writerow(['C_0_20', 'C_20_40', 'C_40_60', 'C_60_80', 'C_80_100', 'tong_Li_mat_uAh', 'tong_thoi_gian_s', 'L_rel', 't_rel'])
        for p, L, t in pareto: wr.writerow(list(p) + [round(L, 3), round(t, 1), round(L / Lr, 4), round(t / tr, 4)])

    # so sanh tung dieu kien cho cach sac de xuat
    rows = []
    for w in W:
        for T in TEMPS:
            L, t = S.predict(rec[0], w, T)
            r = {'window': w, 'Tamb_C': T, 'pred_L_uAh': round(L, 3), 'pred_t_s': round(t, 1)}
            for C in RATES:
                q = cccv[(w, C, T)]
                r['cccv%s_L_uAh' % C] = round(float(q['cccv_perm_mAh']) * 1e3, 3)
                r['cccv%s_t_s' % C] = round(float(q['T_CCCV_s']), 1)
                r['cccv%s_status' % C] = q['cccv_status']
            for k in ('1', 'Inf'):
                q = nmpc.get((w, 0.5, T, k))
                r['nmpc_k%s_L_uAh' % k] = round(float(q['nmpc_perm_mAh']) * 1e3, 3) if q else ''
                r['nmpc_k%s_t_s' % k] = round(float(q['t_charge_s']), 1) if q else ''
                r['nmpc_k%s_status' % k] = q['status'] if q else ''
            rows.append(r)
    with open(os.path.join(OUT, 'thiet_ke_so_sanh.csv'), 'w', newline='') as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0])); wr.writeheader(); wr.writerows(rows)

    # LOO cua mo hinh thay the
    with open(os.path.join(OUT, 'kiem_chung_loo.csv'), 'w', newline='') as f:
        wr = csv.writer(f); wr.writerow(['dai_luong', 'C', 'T', 'window', 'sai_so_tuong_doi'])
        for name, loo in (('Li_mat', S.looL), ('thoi_gian', S.loot)):
            for (C, T), errs in loo.items():
                for w, e in errs: wr.writerow([name, C, T, w, round(e, 4)])

    out = {'n_cands': len(cands), 'n_pareto': len(pareto), 'ref': (Lr, tr),
           'rec': rec, 'same_t': same_t, 'same_L': same_L,
           'cccv': {C: cccv_totals(cccv, W, C) for C in RATES},
           'allowed': {b: max(c for c in grid if S.safe(tuple([c if i == b else 0.3 for i in range(NB)]))) for b in range(NB)},
           'eta_margin': S.eta_margin}
    for k in ('1', 'Inf'):
        L = t = 0.0; n = 0; bad = 0
        for w in W:
            for T in TEMPS:
                q = nmpc[(w, 0.5, T, k)]
                L += float(q['nmpc_perm_mAh']) * 1e3; t += float(q['t_charge_s']); n += 1
                bad += q['status'] not in ('ok', 'ok_tol')
        out['nmpc_k' + k] = (L, t, bad)
    print(out)
    return out

if __name__ == '__main__':
    main()
