"""Kiem chung mo hinh thay the cua thiet_ke.py bang du lieu luoi.
 (a) Bo 1 vung (LOO) khi khop phan chenh theo dai.
 (b) Bo nguyen muc 0.5C: noi suy giua 0.3C va 1C roi so voi CCCV 0.5C that (Li mat, thoi gian, eta_min).
 (c) Tach tong theo nhiet do cho cach sac de xuat, CCCV, NMPC.
"""
import sys, os, math
sys.path.insert(0, os.path.dirname(__file__))
import thiet_ke as tk

def main(prof=None):
    if prof is None: prof = (1.0, 0.8, 0.5, 0.5, 0.5)   # bo sac de xuat (bo_sac_de_xuat.py)
    cccv, nmpc, W = tk.load(); S = tk.Surrogate(cccv, W)
    print('(a) LOO, sai so so voi tong Li mat cua vung (chi cac muc dung duoc):')
    for (C, T), errs in sorted(S.looL.items()):
        e = [x for _, x in errs]; print('   Li mat  C=%.1f T=%d  TB %.1f%%  max %.1f%%' % (C, T, 100*sum(e)/len(e), 100*max(e)))
    print('(b) bo muc 0.5C, noi suy 0.3C<->1C:')
    for T in tk.TEMPS:
        eL, et, ee = [], [], []
        for w in W:
            if cccv[(w, 0.5, T)]['cccv_status'] != 'ok': continue
            t5 = (0.5 - 0.3) / 0.7; t5i = (1/0.3 - 1/0.5) / (1/0.3 - 1)
            L = float(cccv[(w, 0.3, T)]['cccv_perm_mAh'])*1e3 + sum(t5*S.dL[(1.0, T)][b] for b in tk.bands(w))
            t = float(cccv[(w, 0.3, T)]['T_CCCV_s']) + sum(t5i*S.dt[(1.0, T)][b] for b in tk.bands(w))
            Lt = float(cccv[(w, 0.5, T)]['cccv_perm_mAh'])*1e3; tt = float(cccv[(w, 0.5, T)]['T_CCCV_s'])
            eL.append(abs(L-Lt)/Lt); et.append(abs(t-tt)/tt)
        t5 = (0.5 - 0.3) / 0.7
        for b in range(tk.NB):
            pe = S.eta[(b, 0.3, T)] + t5*(S.eta[(b, 1.0, T)]-S.eta[(b, 0.3, T)])
            ee.append(pe - S.eta[(b, 0.5, T)])
        print('   T=%d  Li mat TB %.1f%% max %.1f%% | thoi gian TB %.1f%% max %.1f%% | eta noi suy - that: %s mV'
              % (T, 100*sum(eL)/len(eL), 100*max(eL), 100*sum(et)/len(et), 100*max(et), [round(x, 1) for x in ee]))
    print('(c) tong theo nhiet do (Li mat uAh / thoi gian h):')
    for T in tk.TEMPS:
        Lp = sum(S.predict(prof, w, T)[0] for w in W); tp = sum(S.predict(prof, w, T)[1] for w in W)
        line = '   T=%d de xuat %.0f / %.2f' % (T, Lp, tp/3600)
        for C in tk.RATES:
            line += ' | CCCV%.1f %.0f / %.2f' % (C, sum(float(cccv[(w, C, T)]['cccv_perm_mAh'])*1e3 for w in W), sum(float(cccv[(w, C, T)]['T_CCCV_s']) for w in W)/3600)
        for k in ('1', 'Inf'):
            qs = [nmpc[(w, 0.5, T, k)] for w in W]
            ok = [q for q in qs if not math.isnan(float(q['nmpc_perm_mAh']))]
            line += ' | NMPC k=%s %.0f / %.2f (%d/15)' % (k, sum(float(q['nmpc_perm_mAh'])*1e3 for q in ok), sum(float(q['t_charge_s']) for q in ok)/3600, len(ok))
        print(line)

if __name__ == '__main__':
    main()
