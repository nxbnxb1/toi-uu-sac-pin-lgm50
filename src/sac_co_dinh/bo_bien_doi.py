"""Mach cong suat cua bo sac: bo bien doi ha ap (buck) dong bo + vong dong PI so.
Python thuan (khong numpy). Dung chung voi DFN theo hai thang thoi gian:
  - DFN (bo_dieu_khien.m) chay vong ngoai 5 s: bang tra + PI ap -> dong dat I_set;
  - o thang micro giay pin la nguon ap V = E + R_inst i (DFN khong co tu lop kep nen dien ap
    dau cuc la ham dai so cua dong khi trang thai khuech tan dong bang); E, R_inst do tren DFN
    tai tung lan doi dong dat (rlog_*.csv, bo_dieu_khien.m opt.rinst).
Mach: Vin -> cong tac cao/thap (ty so dong d) -> cuon cam L (dien tro R_L gom DCR + R_on)
      -> tu ra C song song voi pin. Do dong pin trung binh moi chu ky dong cat, cap nhat d o
      chu ky sau (tre 1 chu ky tinh toan). PI dang van toc, kep d trong [0, D_MAX] (chong bao hoa).
"""
import math

VIN, FSW, L, C, R_L, D_MAX = 9.0, 500e3, 4.7e-6, 22e-6, 0.015, 0.95
QN = 5.0                  # dong 1C [A] (dung luong danh dinh 5 Ah, nhu par.Qnom)
I_MAX = 1.5 * QN          # gia dinh dong sac toi da cua pin 1,5C: setpoint bi kep, mach dinh muc theo muc nay
SLEW = 0.1 * QN / 1e-3    # gia dinh gioi han toc do doi setpoint dong 0,1C/ms (khong co trong dac ta LG, khong co nguon)
TSW = 1 / FSW
TAU = 1e-3                # hang so thoi gian vong dong kin mong muon [s] (xac lap ~4 TAU; Cuoghi 2020 do 0 -> 10 A: 5 ms)


def pi_khu_cuc(R_pin, tau=TAU):
    """PI vong dong theo khu cuc-khong (mo hinh trung binh, bo qua tu ra: C dV/di ~ 1 us << tau):
    doi tuong  L di/dt = u - E - (R_L + R_pin) i  -> cuc tai (R_L + R_pin)/L.
    PI  u = Kp e + Ki int(e):  diem khong Ki/Kp dat trung cuc  ->  vong kin bac nhat, hang so thoi gian tau:
        Kp = L / tau [V/A],  Ki = (R_L + R_pin) / tau [V/(A s)].  Tra ve (Kp, Ki moi mau = Ki TSW)."""
    return L / tau, (R_L + R_pin) / tau * TSW


# ---------------------------------------------------------------- dai so 2x2 / 4x4 nho
def _mm(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def _expm(M):
    n = len(M); s = 0; nr = max(sum(abs(x) for x in r) for r in M)
    while nr > 0.5: nr /= 2; s += 1
    Ms = [[x / 2 ** s for x in r] for r in M]
    E = [[float(i == j) for j in range(n)] for i in range(n)]; T = [r[:] for r in E]
    for k in range(1, 20):
        T = [[x / k for x in r] for r in _mm(T, Ms)]
        E = [[E[i][j] + T[i][j] for j in range(n)] for i in range(n)]
    for _ in range(s): E = _mm(E, E)
    return E


def roi_rac(Rb, h=TSW):
    """Mo hinh trung binh x = [i_L, v_C], dau vao [d Vin, E], roi rac chinh xac (giu bac) buoc h."""
    M = [[-R_L / L * h, -1 / L * h, 1 / L * h, 0], [1 / C * h, -1 / (C * Rb) * h, 0, 1 / (C * Rb) * h], [0] * 4, [0] * 4]
    E = _expm(M)
    return [r[:2] for r in E[:2]], [r[2:] for r in E[:2]]


def _buoc(Ad, Bd, x, v, E):
    return [Ad[i][0] * x[0] + Ad[i][1] * x[1] + Bd[i][0] * v + Bd[i][1] * E for i in range(2)]


# ---------------------------------------------------------------- mo phong
def mo_phong(Kp, Ki, Rb, E, i0, iset, N=200, dong_cat=False, sub=100, chi_P=False, kick=0.0):
    """Vong dong kin tu trang thai xac lap tai i0, dong dat doi buoc sang iset tai chu ky 0.
    Tra ve (t [s], i_pin trung binh moi chu ky [A], i_pin tuc thoi (neu dong_cat) [(t, i)])."""
    x = [i0, E + Rb * i0]
    u = x[1] + R_L * i0                     # ap trung binh can dat (d Vin) o xac lap
    d_ap = u / VIN; e0 = 0.0; tb = []; song = []
    if dong_cat:
        h = TSW / sub; Ads, Bds = roi_rac(Rb, h)
    else:
        Ad, Bd = roi_rac(Rb)
    for k in range(N):
        # chu ky k: ap d_ap (tinh tu chu ky truoc)
        if dong_cat:
            s_ib = 0.0
            for j in range(sub):
                v = VIN if j < d_ap * sub else 0.0
                x = _buoc(Ads, Bds, x, v, E)
                ib = (x[1] - E) / Rb; s_ib += ib; song.append(((k + (j + 1) / sub) * TSW, ib))
            ib_tb = s_ib / sub
        else:
            x = _buoc(Ad, Bd, x, d_ap * VIN, E)
            ib_tb = (x[1] - E) / Rb                       # mo hinh trung binh
        tb.append(ib_tb)
        e = iset - ib_tb + (kick if k == 0 else 0.0)
        if chi_P:
            d_moi = (u + Kp * e) / VIN                    # thi nghiem Ziegler-Nichols: chi P quanh xac lap
        else:
            u = u + Kp * (e - e0) + Ki * e; e0 = e
            d_moi = u / VIN
        d_moi = min(max(d_moi, 0.0), D_MAX)
        if not chi_P: u = d_moi * VIN                      # kep + dang van toc = chong bao hoa tich phan
        d_ap = d_moi
    t = [(k + 1) * TSW for k in range(N)]
    return t, tb, song


def pin_bac2(Ip, Vp):
    """Dien ap tuc thoi cua pin theo dong: noi suy tuyen tinh tung doan qua cac diem (I, V) do tren DFN
    (rlog: I truoc, I truoc + 0,02C, I dat moi), ngoai suy bang do doc doan dau/cuoi. Don dieu tang
    (dung dang duong cong Butler-Volmer: doc lon quanh dong 0, giam dan khi dong tang). Tra ve (V(i), dV/di)."""
    P = sorted({round(x, 9): y for x, y in zip(Ip, Vp)}.items())
    if len(P) == 1: raise ValueError('can it nhat 2 diem')
    def seg(i):
        for k in range(len(P) - 1):
            if i <= P[k + 1][0] or k == len(P) - 2: return k
    def V(i):
        k = seg(i); (x0, y0), (x1, y1) = P[k], P[k + 1]
        return y0 + (y1 - y0) / (x1 - x0) * (i - x0)
    def dV(i):
        k = seg(i); (x0, y0), (x1, y1) = P[k], P[k + 1]
        return (y1 - y0) / (x1 - x0)
    return V, dV


def setpoint(i0, iset, k, slew):
    """Setpoint dong o cuoi chu ky k sau lenh doi i0 -> iset, gioi han toc do slew [A/s] (None: buoc), kep [0, I_MAX]."""
    iset = min(max(iset, 0.0), I_MAX)
    if slew is None: return iset
    d = slew * (k + 1) * TSW
    return min(iset, i0 + d) if iset >= i0 else max(iset, i0 - d)


def mo_phong_pt(Kp, Ki, Ip, Vp, i0, iset, N=200, dong_cat=False, sub=40, chi_P=False, kick=0.0, slew=None):
    """Nhu mo_phong nhung pin phi tuyen V(i) (pin_bac2) va tich phan RK4 buoc TSW/sub
    (dong_cat: ap vao Vin hoac 0 theo PWM; nguoc lai: ap trung binh d Vin)."""
    V, dV = pin_bac2(Ip, Vp)
    def ib_of(v, g):                                   # giai V(i) = v bang Newton tu g
        for _ in range(4): g -= (V(g) - v) / dV(g)
        return g
    h = TSW / sub; iL = i0; vC = V(i0); ib = i0
    u = vC + R_L * i0; d_ap = u / VIN; e0 = 0.0; tb = []; song = []
    if dong_cat: iL = i0 - (VIN - vC) * d_ap * TSW / L / 2   # bat dau chu ky dong cat o day gon song (xac lap tuan hoan)
    def f(iL, vC, vin, g):
        i = ib_of(vC, g); return (vin - vC - R_L * iL) / L, (iL - i) / C, i
    for k in range(N):
        s_ib = 0.0
        for j in range(sub):
            vin = (VIN if j < d_ap * sub else 0.0) if dong_cat else d_ap * VIN
            k1 = f(iL, vC, vin, ib); k2 = f(iL + h / 2 * k1[0], vC + h / 2 * k1[1], vin, k1[2])
            k3 = f(iL + h / 2 * k2[0], vC + h / 2 * k2[1], vin, k2[2]); k4 = f(iL + h * k3[0], vC + h * k3[1], vin, k3[2])
            iL += h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); vC += h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            ib = ib_of(vC, ib); s_ib += ib
            if dong_cat: song.append(((k + (j + 1) / sub) * TSW, ib))
        ib_tb = s_ib / sub; tb.append(ib_tb)
        e = setpoint(i0, iset, k, slew) - ib_tb + (kick if k == 0 else 0.0)
        if chi_P:
            d_ap = (u + Kp * e) / VIN   # Ziegler-Nichols: chi P quanh xac lap, khong kep (thi nghiem tuyen tinh, kich nho)
        else:
            u = u + Kp * (e - e0) + Ki * e; e0 = e
            d_ap = min(max(u / VIN, 0.0), D_MAX); u = d_ap * VIN
    return [(k + 1) * TSW for k in range(N)], tb, song


def _nghiem(c):
    """Nghiem da thuc he so c (bac cao -> thap, c[0] = 1), Durand-Kerner."""
    n = len(c) - 1; z = [(0.4 + 0.9j) ** k for k in range(n)]
    f = lambda x: sum(ck * x ** (n - i) for i, ck in enumerate(c))
    for _ in range(500):
        z = [zi - f(zi) / math.prod(zi - zj for j, zj in enumerate(z) if j != i) for i, zi in enumerate(z)]
    return z


def cuc_vong_P(Kp, Rb):
    """Cuc vong kin chi P (mo hinh trung binh roi rac + tre 1 chu ky). Trang thai lech [i_L, v_C, v_ap]:
    x+ = Ad x + b v ; v+ = -Kp c x+ ,  c x = v_C / Rb (dong pin)."""
    Ad, Bd = roi_rac(Rb); b = [Bd[0][0], Bd[1][0]]; c = [0.0, 1 / Rb]
    cA = [sum(c[i] * Ad[i][j] for i in range(2)) for j in range(2)]; cb = sum(c[i] * b[i] for i in range(2))
    A = [[Ad[0][0], Ad[0][1], b[0]], [Ad[1][0], Ad[1][1], b[1]], [-Kp * cA[0], -Kp * cA[1], -Kp * cb]]
    # da thuc dac trung 3x3
    tr = A[0][0] + A[1][1] + A[2][2]
    m2 = sum(A[i][i] * A[j][j] - A[i][j] * A[j][i] for i in range(3) for j in range(i + 1, 3))
    det = (A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1]) - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
           + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]))
    return _nghiem([1.0, -tr, m2, -det])


def zn(Rb):
    """Ziegler-Nichols vong kin: Ku = Kp chi P lam cuc troi cham vong tron don vi; Pu tu goc cuc do."""
    lo, hi = 1e-3, 50.0
    for _ in range(60):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if max(abs(z) for z in cuc_vong_P(m, Rb)) < 1 else (lo, m)
    z = max(cuc_vong_P(lo, Rb), key=abs)
    return lo, 2 * math.pi / abs(math.atan2(z.imag, z.real)) * TSW


def zn_pt(Ip, Vp, i0, sub=20):
    """Thi nghiem Ziegler-Nichols bang mo phong (pin V(i) do tren DFN, do dong pin trung binh chu ky):
    tang Kp vong chi P den khi dao dong giu bien do (Ku); Pu = chu ky dao dong do."""
    def g(Kp):
        _, o, _ = mo_phong_pt(Kp, 0, Ip, Vp, i0, i0, N=160, sub=sub, chi_P=True, kick=1e-3)
        o = [q - i0 for q in o]
        a = max(abs(q) for q in o[20:60]); b = max(abs(q) for q in o[120:160])
        return (b / a) ** (1 / 100) if a > 1e-15 and b > 1e-15 else 0.0, o
    lo, hi = 0.05, 30.0
    for _ in range(30):
        m = (lo + hi) / 2; r, _ = g(m)
        lo, hi = (m, hi) if r < 1 else (lo, m)
    _, o = g(lo)
    w = o[60:160]; mu = sum(w) / len(w); o = [q - mu for q in o]
    zc = [k for k in range(60, 159) if (o[k] > 0) != (o[k + 1] > 0)]
    return lo, 2 * (zc[-1] - zc[0]) / (len(zc) - 1) * TSW


def zn_mo_phong(Kp, Rb, E=3.7, i0=2.5, N=600):
    """Kiem tra bang mo phong: vong chi P voi Kp, kich 0,05 A; tra ve chuoi lech dong."""
    _, o, _ = mo_phong(Kp, 0, Rb, E, i0, i0, N=N, chi_P=True, kick=0.05)
    return [q - i0 for q in o]


def chi_so(t, i, i0, iset, dai=0.02, slew=None):
    """Chi so bam: thoi gian len 10-90 %, vot lo % (so voi buoc), thoi gian xac lap (dai +-2 % buoc, tinh tu
    luc ra lenh, gom ca doan doc), sai so bam lon nhat so voi setpoint doc, sai so cuoi, dien tich thieu."""
    D = iset - i0
    if abs(D) < 1e-12: return None
    y = [(q - i0) / D for q in i]                      # dap ung chuan hoa 0 -> 1
    t10 = next(tt for tt, q in zip(t, y) if q >= 0.1); t90 = next(tt for tt, q in zip(t, y) if q >= 0.9)
    vl = max(0.0, max(y) - 1)
    k = max((j for j, q in enumerate(y) if abs(q - 1) > dai), default=-1)
    ts = t[k + 1] if k + 1 < len(t) else float('nan')
    r = [setpoint(i0, iset, j, slew) for j in range(len(i))]
    dQ = sum((iset - q) * TSW for q in i)              # dien tich thieu so voi dong dat [C]
    return {'t_len_us': 1e6 * (t90 - t10), 'vot_lo_pct': 100 * vl, 't_xl_us': 1e6 * ts,
            'sai_bam_max_A': max(abs(a - b) for a, b in zip(r, i)),
            'sai_so_cuoi_A': iset - i[-1], 'dQ_C': dQ}


def gon_song(song, i_tb):
    """Bien do gon song dinh-dinh cua dong pin o chu ky cuoi."""
    n = len(song) // len(i_tb); w = [q for _, q in song[-n:]]
    return max(w) - min(w)


def chon_pi(thu, vl_max=10.0, Ku=None, Pu=None):
    """Chon Kp, Ki vong dong: moi phep thu (Ip, Vp, i0, iset) la mot buoc setpoint KHONG gioi han toc do
    (tinh chat cua vong); dieu kien vot lo <= vl_max % o MOI phep thu; trong cac cap dat dieu kien,
    lay cap co thoi gian xac lap lon nhat (qua cac phep thu) nho nhat. Luoi: Kp = a Ku, Ti = m Pu."""
    best = None
    for a in [0.05 * k for k in range(1, 10)]:
        for m in (0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8, 12, 16, 24):
            Kp = a * Ku; Ki = Kp * TSW / (m * Pu)
            worst = 0.0; ok = True
            for Ip, Vp, i0, i1 in thu:
                t, i, _ = mo_phong_pt(Kp, Ki, Ip, Vp, i0, i1, N=400, sub=20)
                c = chi_so(t, i, i0, i1)
                if c['vot_lo_pct'] > vl_max or c['t_xl_us'] != c['t_xl_us']: ok = False; break
                worst = max(worst, c['t_xl_us'])
            if ok and (best is None or worst < best[0]): best = (worst, Kp, Ki, a, m)
    return best
