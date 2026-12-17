"""Hinh cho mach cong suat + hai vong PI cua bo sac.
python3 src/sac_co_dinh/ve_bien_doi.py -> tai_lieu/sac_co_dinh/hinh_vong_dong.svg, hinh_vong_ap.svg
  hinh_vong_dong: phong to vong dong (thang ms): dap ung buoc (tinh chat vong: vot lo, xac lap) va khi setpoint doc 0,1C/ms.
  hinh_vong_ap:   toan canh 3 vung SOC x 3 nhiet do; khung phong to: mot lan doi bac dong (ms) va vot dien ap quanh 4,116 V (mV)."""
import csv, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import bo_bien_doi as bd
import phan_tich_bien_doi as pt
from ve_dieu_khien import axes, num
ROOT = pt.ROOT
OUT = os.path.join(ROOT, 'tai_lieu', 'sac_co_dinh')
RED, GRAY = '#C8102E', '#333333'
TCOL = {10: '#1F77B4', 25: '#2CA02C', 40: '#E69F00'}


def hdr(W, H):
    return ['<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" font-family="Helvetica,Arial" font-size="13">' % (W, H),
            '<rect width="100%" height="100%" fill="white"/>']


def su_kien(RL):
    return [(r[1], r[2], (r[1], r[1] + 0.02 * pt.QN, r[2]), (r[3], r[4], r[5]), r[0]) for r in RL if abs(r[2] - r[1]) > 0.01 * pt.QN]


def pl(pts, X, Y, col, wd=1.6, extra=''):
    return '<polyline points="%s" fill="none" stroke="%s" stroke-width="%s" %s/>' % (' '.join('%.1f,%.1f' % (X(a), Y(b)) for a, b in pts), col, wd, extra)


def vong_dong(Kp, Ki, w='0_50', T=25):
    L, RL = pt.load(w, T); ev = su_kien(RL)[:3]
    W, H = 1000, 640; s = hdr(W, H); res = []
    for n, (Ia, Ib, Ip, Vp, _) in enumerate(ev):
        x0, w_ = 70 + n * 320, 260
        lo, hi = min(Ia, Ib) - 0.15 * abs(Ib - Ia), max(Ia, Ib) + 0.15 * abs(Ib - Ia)
        st = 1 if hi - lo > 3 else 0.5
        yt = [k * st for k in range(0, 12) if lo <= k * st <= hi]
        for row, slew in enumerate((None, bd.SLEW)):
            t, i = pt.mo_phong(Kp, Ki, Ip, Vp, Ia, Ib, slew, 8.0); m = bd.chi_so(t, i, Ia, Ib, slew=slew); res.append((Ia, Ib, slew, m))
            tm = 8 if row == 0 else 16
            y0, h = (40, 220) if row == 0 else (345, 220)
            X = lambda tt: x0 + w_ * tt / tm; Y = lambda v: y0 + h - h * (v - lo) / (hi - lo)
            ttl = ('(%s) bước %s → %s A' % ('abc'[n], num('%g' % Ia), num('%g' % round(Ib, 2)))) if row == 0 else \
                  ('(%s) setpoint dốc 0,1C/ms' % 'def'[n])
            axes(s, x0, y0, w_, h, range(0, tm + 1, 2 if tm == 8 else 4), yt, X, Y, 'thời gian (ms)', 'dòng pin (A)' if n == 0 else '', ttl, fy='%g')
            sp = [(0, Ia)] + [(1e3 * (k + 1) * bd.TSW, bd.setpoint(Ia, Ib, k, slew)) for k in range(0, len(t), 25)]
            if slew is None: sp = [(0, Ia), (0, Ib), (tm, Ib)]
            s.append(pl([p for p in sp if p[0] <= tm] + ([(tm, Ib)] if sp[-1][0] < tm else []), X, Y, RED, 1.5, 'stroke-dasharray="6 4"'))
            cur = [(0, Ia)] + [(1e3 * a, b) for a, b in list(zip(t, i))[::25] if 1e3 * a <= tm] + ([(tm, i[-1])] if 1e3 * t[-1] < tm else [])
            s.append(pl(cur, X, Y, GRAY, 2))
            up = Ib > Ia; ty = y0 + h - 44 if up else y0 + 18
            s.append('<text x="%d" y="%d" font-size="12">quá điều chỉnh %s %%</text>' % (x0 + w_ - 150, ty, num('%.1f' % m['vot_lo_pct'])))
            s.append('<text x="%d" y="%d" font-size="12">xác lập (±2 %%) %s ms</text>' % (x0 + w_ - 150, ty + 16, num('%.1f' % (1e-3 * m['t_xl_us']))))
            if slew: s.append('<text x="%d" y="%d" font-size="12">lệch lớn nhất %s A</text>' % (x0 + w_ - 150, ty + 32, num('%.2f' % m['sai_bam_max_A'])))
    ly = H - 18
    s.append('<line x1="300" x2="328" y1="%d" y2="%d" stroke="%s" stroke-dasharray="6 4" stroke-width="1.5"/><text x="334" y="%d">setpoint dòng</text>' % (ly, ly, RED, ly + 4))
    s.append('<line x1="470" x2="498" y1="%d" y2="%d" stroke="%s" stroke-width="2"/><text x="504" y="%d">dòng pin (trung bình chu kỳ đóng cắt)</text>' % (ly, ly, GRAY, ly + 4))
    s.append('</svg>'); open(os.path.join(OUT, 'hinh_vong_dong.svg'), 'w').write('\n'.join(s))
    return res


def khung(s, x, y, w, h, xt, yt, X, Y, ttl, fx='%g', fy='%g'):
    """Khung phong to nho: nen trang, vien, vach chia chu nho."""
    s.append('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="white" stroke="#555" stroke-width="1"/>' % (x - 26, y - 16, w + 34, h + 34))
    s.append('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="none" stroke="#999" stroke-width="0.6"/>' % (x, y, w, h))
    s.append('<text x="%.1f" y="%.1f" font-size="10" text-anchor="middle" font-weight="bold">%s</text>' % (x + w / 2, y - 5, ttl))
    for v in xt: s.append('<text x="%.1f" y="%.1f" font-size="9" text-anchor="middle">%s</text>' % (X(v), y + h + 11, num(fx % v)))
    for v in yt:
        s.append('<line x1="%.1f" x2="%.1f" y1="%.1f" y2="%.1f" stroke="#ddd" stroke-width="0.5"/>' % (x, x + w, Y(v), Y(v)))
        s.append('<text x="%.1f" y="%.1f" font-size="9" text-anchor="end">%s</text>' % (x - 3, Y(v) + 3, num(fy % v)))


def vong_ap(Kp, Ki):
    BD = list(csv.DictReader(open(os.path.join(pt.D, 'bam_dong.csv'))))
    W, H = 1000, 610; s = hdr(W, H)
    for n, w in enumerate(('0_100', '0_50', '20_80')):
        x0, w_ = 75 + n * 320, 255
        tmax = {'0_100': 160, '0_50': 60, '20_80': 70}[w]
        X = lambda t: x0 + w_ * t / tmax
        y0, h = 40, 200; Y = lambda c: y0 + h - h * c / 1.5
        axes(s, x0, y0, w_, h, range(0, tmax + 1, 40 if tmax > 100 else 10), (0, 0.5, 1.0, 1.5), X, Y, '', 'dòng sạc' if n == 0 else '',
             '(%s) %s %%' % ('abc'[n], w.replace('_', '→')), fy='%gC')
        y1, h1 = 300, 200; Y1 = lambda v: y1 + h1 - h1 * (v - 3.0) / 1.2
        axes(s, x0, y1, w_, h1, range(0, tmax + 1, 40 if tmax > 100 else 10), (3.0, 3.4, 3.8, 4.2), X, Y1, 'thời gian (phút)', 'điện áp pin (V)' if n == 0 else '', '', fy='%.1f')
        cv = {}
        for T in (10, 25, 40):
            L, RL = pt.load(w, T)
            if L is None: continue
            # dong thuc (trung binh moi chu ky 5 s) = setpoint + dien tich lech qua do vong dong / Ts (bam_dong.csv)
            dq = {round(float(r['t_s'])): float(r['dQ_uC']) * 1e-6 for r in BD if r['vung'] == w.replace('_', '-') and int(r['Tamb_C']) == T}
            def stairs(col, f=lambda r: 0.0):
                pts = []
                for r in L:
                    c = r[col] + f(r); pts += [(r[0] / 60, c), ((r[0] + pt.TS) / 60, c)]
                return pts
            if T == 25: s.append(pl(stairs(4), X, Y, '#bbb', 7, 'opacity="0.6"'))
            s.append(pl(stairs(5, lambda r: -dq.get(round(r[0]), 0.0) / pt.TS / pt.QN), X, Y, TCOL[T], 2))
            s.append(pl(stairs(5), X, Y, 'black', 0.9, 'stroke-dasharray="3 3"'))
            s.append(pl([(r[0] / 60 + pt.TS / 60, r[7]) for r in L], X, Y1, TCOL[T], 1.6))
            k = next((j for j, r in enumerate(L) if r[11] >= pt.VCV - 0.5e-3), None)
            if k is not None: cv[T] = [((r[0] - L[k][0]) / 60, 1e3 * (r[11] - pt.VCV)) for r in L[max(k - 12, 0):]]
        s.append('<line x1="%d" x2="%d" y1="%.1f" y2="%.1f" stroke="%s" stroke-dasharray="6 4"/>' % (x0, x0 + w_, Y1(pt.VCV), Y1(pt.VCV), RED))
        # ---- khung phong to 1: lan doi bac dau tien o 25 C (ms)
        L, RL = pt.load(w, 25); e = [q for q in su_kien(RL) if q[0] > 0][0]; Ia, Ib, Ip, Vp, te = e
        t, i = pt.mo_phong(Kp, Ki, Ip, Vp, Ia, Ib, bd.SLEW, 6.0); m = bd.chi_so(t, i, Ia, Ib, slew=bd.SLEW)
        tm = 8; kx, ky, kw, kh = x0 + w_ - 112, y0 + 22, 104, 62
        ca, cb = Ib / pt.QN - 0.05, Ia / pt.QN + 0.05
        KX = lambda tt: kx + kw * tt / tm; KY = lambda c: ky + kh - kh * (c - ca) / (cb - ca)
        khung(s, kx, ky, kw, kh, (0, 4, 8), (Ib / pt.QN, Ia / pt.QN), KX, KY, 'đổi bậc, 25 °C (ms)', fy='%gC')
        s.append(pl([(0, Ia / pt.QN)] + [(1e3 * (j + 1) * bd.TSW, bd.setpoint(Ia, Ib, j, bd.SLEW) / pt.QN) for j in range(0, len(t), 50) if 1e3 * (j + 1) * bd.TSW <= tm] + [(tm, Ib / pt.QN)], KX, KY, RED, 1.2, 'stroke-dasharray="4 3"'))
        s.append(pl([(0, Ia / pt.QN)] + [(1e3 * a, b / pt.QN) for a, b in list(zip(t, i))[::50] if 1e3 * a <= tm], KX, KY, GRAY, 1.6))
        s.append('<text x="%.1f" y="%.1f" font-size="9" text-anchor="end">quá điều chỉnh %s %%</text>' % (kx + kw - 2, ky + 11, num('%.1f' % m['vot_lo_pct'])))
        s.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#555" stroke-width="0.7"/>' % (X(te / 60), Y((Ia + Ib) / 2 / pt.QN), kx - 26, ky + kh / 2))
        s.append('<circle cx="%.1f" cy="%.1f" r="4" fill="none" stroke="#555"/>' % (X(te / 60), Y((Ia + Ib) / 2 / pt.QN)))
        # ---- khung phong to 2: dien ap quanh V_cv (mV)
        if cv:
            tm2 = max(10, min(max(p[-1][0] for p in cv.values()), 30)); tm2 = 5 if max(p[-1][0] for p in cv.values()) < 5 else tm2
            kx, ky, kw, kh = x0 + w_ - 138, y1 + h1 - 92, 130, 62
            KX = lambda tt: kx + kw * (tt + 1) / (tm2 + 1); KY = lambda v: ky + kh - kh * (v + 2) / 5
            khung(s, kx, ky, kw, kh, (0, tm2), (-2, 0, 2), KX, KY, 'V − 4,116 V (mV) theo phút')
            s.append('<line x1="%.1f" x2="%.1f" y1="%.1f" y2="%.1f" stroke="%s" stroke-dasharray="4 3"/>' % (kx, kx + kw, KY(0), KY(0), RED))
            for T, p in cv.items():
                s.append(pl([(a, max(-2, b)) for a, b in p if -1 <= a <= tm2], KX, KY, TCOL[T], 1.4))
            s.append('<text x="%.1f" y="%.1f" font-size="9" text-anchor="end">vọt %s mV</text>' % (kx + kw - 2, ky + 10, ' / '.join(num('%.1f' % max(b for _, b in p)) for p in cv.values())))
            tc = [pt.load(w, T)[0] for T in cv]; t_touch = min(next(r[0] for r in L_ if r[11] >= pt.VCV - 0.5e-3) for L_ in tc) / 60
            s.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#555" stroke-width="0.7"/>' % (X(t_touch), Y1(pt.VCV), kx + kw / 2, ky - 16))
            s.append('<circle cx="%.1f" cy="%.1f" r="4" fill="none" stroke="#555"/>' % (X(t_touch), Y1(pt.VCV)))
        else:
            s.append('<text x="%d" y="%d" font-size="11" fill="#555" text-anchor="end">không vào pha CV (V &lt; 4,116 V)</text>' % (x0 + w_ - 6, y1 + h1 - 10))
    for i, T in enumerate((10, 25, 40)):
        s.append('<line x1="%d" x2="%d" y1="%d" y2="%d" stroke="%s" stroke-width="3"/><text x="%d" y="%d">%d °C</text>' % (340 + 100 * i, 368 + 100 * i, H - 14, H - 14, TCOL[T], 374 + 100 * i, H - 10, T))
    s.append('<line x1="660" x2="688" y1="%d" y2="%d" stroke="%s" stroke-dasharray="6 4"/><text x="694" y="%d">setpoint áp 4,116 V</text>' % (H - 14, H - 14, RED, H - 10))
    ly = H - 38
    s.append('<line x1="80" x2="108" y1="%d" y2="%d" stroke="#bbb" stroke-width="7" opacity="0.6"/><text x="114" y="%d">bảng tra theo SOC</text>' % (ly, ly, ly + 4))
    s.append('<line x1="270" x2="298" y1="%d" y2="%d" stroke="black" stroke-width="0.9" stroke-dasharray="3 3"/><text x="304" y="%d">setpoint dòng = min(bảng tra, PI áp)</text>' % (ly, ly, ly + 4))
    s.append('<line x1="560" x2="588" y1="%d" y2="%d" stroke="#555" stroke-width="2"/><text x="594" y="%d">dòng thực qua mạch buck (trung bình 5 s), màu theo nhiệt độ</text>' % (ly, ly, ly + 4))
    s.append('</svg>'); open(os.path.join(OUT, 'hinh_vong_ap.svg'), 'w').write('\n'.join(s))


if __name__ == '__main__':
    Kp, Ki = pt.main()
    for x in vong_dong(Kp, Ki): print('vong dong', x[0], x[1], x[2], {k: round(v, 3) for k, v in x[3].items()})
    vong_ap(Kp, Ki)
