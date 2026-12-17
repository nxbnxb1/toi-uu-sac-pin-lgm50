"""Phan tich bam setpoint cua bo sac: vong dong (mach buck, mo hinh trung binh, thang mili giay) va vong ap (DFN, 5 s).
python3 src/sac_co_dinh/phan_tich_bien_doi.py
Doc ket qua DFN (tai_lieu/sac_co_dinh/dieu_khien/dk-cs-*/log_*, rlog_*), ghi:
  dieu_khien/pi_dong.csv      tham so PI vong dong (khu cuc-khong, hang so thoi gian bd.TAU)
  dieu_khien/bam_dong.csv     chi so bam tung lan doi setpoint dong (khoi dong, doi bac, cap nhat CV)
  dieu_khien/bam_tong_hop.csv tong hop theo ca (vung SOC x nhiet do)
"""
import csv, glob, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import bo_bien_doi as bd
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
D = os.path.join(ROOT, 'tai_lieu', 'sac_co_dinh', 'dieu_khien')
QN, TS, VCV = 5.0, 5.0, 4.116
CASES = [('0_100', T) for T in (10, 25, 40)] + [('0_50', T) for T in (10, 25, 40)] + [('20_80', T) for T in (10, 25, 40)]
TAM = set()       # ca dung du lieu tam (xem load)


def f(path): return [[float(x) for x in l.split(',')] for l in open(path) if l.strip()]


def load(w, T):
    """(log, rlog) cua ca (vung, nhiet do). Neu chua co dk-cs-* cho 0_100 (kernel dk-cs-a chua xong): TAM THOI lay
    log tu dk-bac-* (cung bo dieu khien vong ngoai, khong do R_inst) va rlog cua 0_50 cung nhiet do (trung quy dao
    den 50 % SOC: cung khoi dong va hai lan doi bac; R_inst pha CV lay gia tri cuoi cua rlog do)."""
    g = glob.glob(os.path.join(D, 'dk-cs-*', 'log_%s_%d_e+0.csv' % (w, T)))
    r = glob.glob(os.path.join(D, 'dk-cs-*', 'rlog_%s_%d_e+0.csv' % (w, T)))
    if g and r: return f(g[0]), f(r[0])
    if w == '0_100':
        g = glob.glob(os.path.join(D, 'dk-bac-*', 'log_0_100_%d_e+0.csv' % T))
        r = glob.glob(os.path.join(D, 'dk-cs-*', 'rlog_0_50_%d_e+0.csv' % T))
        if g and r: TAM.add((w, T)); return f(g[0]), f(r[0])
    return None, None


def mo_phong(Kp, Ki, Ip, Vp, Ia, Ib, slew, them_ms=8.0):
    """Mo hinh trung binh (khong dong cat), tu luc ra lenh den het doan doc + them_ms."""
    n = (int(abs(Ib - Ia) / slew / bd.TSW) if slew else 0) + int(them_ms * 1e-3 / bd.TSW)
    t, i, _ = bd.mo_phong_pt(Kp, Ki, Ip, Vp, Ia, Ib, N=n, sub=3, slew=slew)
    return t, i


def main():
    data = {c: load(*c) for c in CASES}
    have = [c for c in CASES if data[c][0] is not None]
    print('co du lieu:', have, '| tam:', sorted(TAM))
    # ---- 1. PI vong dong: khu cuc-khong tai R_inst lon nhat khi dang sac (R nho hon -> nhanh hon, van khong vot lo)
    Rop = [r[6] for c in have for r in data[c][1] if r[1] > 0]
    R0 = [r[6] for c in have for r in data[c][1] if r[1] == 0]
    lo, hi = min(Rop), max(Rop)
    Kp, Ki = bd.pi_khu_cuc(hi)
    print('R_inst %.1f-%.1f mOhm (dong 0: %.0f-%.0f); PI: Kp %.4f V/A, Ki %.1f V/(A s), Ti %.3f ms, tau %.1f ms'
          % (1e3 * lo, 1e3 * hi, 1e3 * min(R0), 1e3 * max(R0), Kp, Ki / bd.TSW, 1e3 * Kp * bd.TSW / Ki, 1e3 * bd.TAU))
    with open(os.path.join(D, 'pi_dong.csv'), 'w', newline='') as fo:
        wr = csv.writer(fo); wr.writerow(['bo', 'tau_ms', 'R_thiet_ke_mohm', 'Kp_V_per_A', 'Ki_V_per_As', 'Ti_ms'])
        wr.writerow(['khu cuc-khong', 1e3 * bd.TAU, round(1e3 * (hi + bd.R_L), 2), round(Kp, 5), round(Ki / bd.TSW, 2), round(1e3 * Kp * bd.TSW / Ki, 4)])
    # ---- 2. cac lan doi setpoint dong
    EV = []
    for c in have:
        L, RL = data[c]
        for r in RL:                                          # buoc lon (khoi dong, doi bac): pin phi tuyen 3 diem
            if abs(r[2] - r[1]) > 0.01 * QN:
                EV.append((c, 'khoi dong' if r[1] == 0 else 'doi bac', r[0], r[1], r[2], (r[1], r[1] + 0.02 * QN, r[2]), (r[3], r[4], r[5])))
        for a, b in zip(L, L[1:]):                            # cap nhat nho cua vong ap (pha CV)
            Ia, Ib = a[5] * QN, b[5] * QN
            if abs(Ib - Ia) > 1e-6 and abs(Ib - Ia) <= 0.01 * QN:
                rr = min(RL, key=lambda r: abs(r[0] - b[0]))
                EV.append((c, 'cap nhat CV', b[0], Ia, Ib, None, rr[6]))
    rows = []; cache = {}
    for c, kind, t0, Ia, Ib, Ip, Vp in EV:
        if kind == 'cap nhat CV':
            # buoc nho: pin tuyen tinh (R_inst), dap ung ty le voi do lon buoc -> mo phong mot lan cho moi R (lam tron 0,5 mOhm)
            R = round(Vp * 2e3) / 2e3
            if R not in cache:
                t, i = mo_phong(Kp, Ki, (2.5, 2.6, 2.49), (4.1, 4.1 + 0.1 * R, 4.1 - 0.01 * R), 2.5, 2.49, bd.SLEW)
                cache[R] = bd.chi_so(t, i, 2.5, 2.49, slew=bd.SLEW)
            m = dict(cache[R]); k = (Ib - Ia) / -0.01
            for q in ('sai_bam_max_A', 'sai_so_cuoi_A', 'dQ_C'): m[q] *= k
            m['sai_bam_max_A'] = abs(m['sai_bam_max_A']); mb = m
        else:
            t, i = mo_phong(Kp, Ki, Ip, Vp, Ia, Ib, bd.SLEW); m = bd.chi_so(t, i, Ia, Ib, slew=bd.SLEW)
            t, i = mo_phong(Kp, Ki, Ip, Vp, Ia, Ib, None, 14.0); mb = bd.chi_so(t, i, Ia, Ib)
        rows.append({'vung': c[0].replace('_', '-'), 'Tamb_C': c[1], 'loai': kind, 't_s': t0, 'I_truoc_A': round(Ia, 4), 'I_dat_A': round(Ib, 4),
                     'buoc_vot_lo_pct': round(mb['vot_lo_pct'], 3), 'buoc_t_xl_ms': round(1e-3 * mb['t_xl_us'], 3),
                     'thoi_gian_doc_ms': round(1e3 * abs(Ib - Ia) / bd.SLEW, 3),
                     'vot_lo_pct': round(m['vot_lo_pct'], 3), 't_xac_lap_ms': round(1e-3 * m['t_xl_us'], 3),
                     'sai_bam_doc_max_mA': round(1e3 * m['sai_bam_max_A'], 3),
                     'sai_so_cuoi_mA': round(1e3 * m['sai_so_cuoi_A'], 4), 'dQ_uC': round(1e6 * m['dQ_C'], 3),
                     'dQ_tuong_doi_ppm': round(1e6 * abs(m['dQ_C']) / (Ib * TS), 3)})
    with open(os.path.join(D, 'bam_dong.csv'), 'w', newline='') as fo:
        w = csv.DictWriter(fo, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    # ---- 3. tong hop theo ca: vong dong + vong ap
    tong = []
    for c in have:
        L, RL = data[c]; v = c[0].replace('_', '-')
        rr = [r for r in rows if r['vung'] == v and r['Tamb_C'] == c[1]]
        big = [r for r in rr if r['loai'] != 'cap nhat CV']; cv = [r for r in rr if r['loai'] == 'cap nhat CV']
        # vong ap: tu luc cham V_cv
        k = next((j for j, r in enumerate(L) if r[11] >= VCV - 0.5e-3), None)
        if k is not None:
            vot = 1e3 * (max(r[11] for r in L[k:]) - VCV)
            # thoi gian tu luc cham den khi |V - Vcv| <= 0,5 mV va giu nguyen
            j = max((jj for jj in range(k, len(L)) if abs(L[jj][7] - VCV) > 0.5e-3), default=k)
            t_xl = (L[j + 1][0] - L[k][0]) / 60 if j + 1 < len(L) else float('nan')   # nan: chua vao +-0,5 mV truoc khi dung
            sai_cuoi = 1e3 * (L[-1][7] - VCV)
        else:
            vot = t_xl = sai_cuoi = float('nan')
        # dong dat (setpoint) so voi bang tra trong pha CC
        cc = L[:k] if k is not None else L
        sai_cc = max(abs(r[5] - r[4]) for r in cc) if cc else float('nan')
        tong.append({'vung': v, 'Tamb_C': c[1], 'so_lan_doi_setpoint': len(rr),
                     'du_lieu_tam': int(c in TAM),
                     'buoc_vot_lo_max_pct': max(r['buoc_vot_lo_pct'] for r in rr), 'buoc_t_xl_max_ms': max(r['buoc_t_xl_ms'] for r in big),
                     'sai_bam_doc_max_mA': max(r['sai_bam_doc_max_mA'] for r in rr),
                     'doc_vot_lo_max_pct': max(r['vot_lo_pct'] for r in rr),
                     'doc_t_xl_max_ms': max((r['t_xac_lap_ms'] for r in big), default=float('nan')),
                     'cv_t_xl_max_ms': max((r['t_xac_lap_ms'] for r in cv), default=float('nan')),
                     'dong_tb_5s_lech_max_mA': round(max(abs(float(r['dQ_uC'])) for r in rr) * 1e-3 / TS, 3),
                     'dQ_tuong_doi_max_ppm': max(r['dQ_tuong_doi_ppm'] for r in rr),
                     'setpoint_CC_lech_bang_tra_C': round(sai_cc, 6),
                     'thoi_gian_CV_phut': round((L[-1][0] + TS - L[k][0]) / 60, 1) if k is not None else 0, 'vong_ap_vot_mV': round(vot, 2), 'vong_ap_t_xl_05mV_phut': round(t_xl, 1), 'vong_ap_sai_cuoi_mV': round(sai_cuoi, 3)})
    with open(os.path.join(D, 'bam_tong_hop.csv'), 'w', newline='') as fo:
        w = csv.DictWriter(fo, fieldnames=list(tong[0])); w.writeheader(); w.writerows(tong)
    for x in tong: print(x)
    return Kp, Ki


if __name__ == '__main__':
    main()
