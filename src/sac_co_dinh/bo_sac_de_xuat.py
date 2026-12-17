"""Bo sac de xuat (MOT bo sac, nhieu bac CC theo SOC + CV): phuong phap chon dong va so sanh voi CCCV 0,3/0,5/1C.
Python thuan, chi dung du lieu luoi CCCV tren DFN (tai_lieu/ket_qua_luoi/grid_all.csv) qua mo hinh thay the thiet_ke.py.

Yeu cau -> phuong phap (tai_lieu/sac_co_dinh.md):
  B1 Thong ke: mo hinh cong tinh theo 5 dai 20 % SOC, Li mat vinh vien va thoi gian sac theo dong cua tung dai
     va nhiet do moi truong (khop binh phuong toi thieu tren luoi CCCV 15 vung x 3 dong x 3 nhiet do).
  B2 Rang buoc: (an toan) moi dai co dong gioi han: lon nhat ma o CA 10, 25, 40 C the ma Li >= 45 mV va T <= 45 C;
     dong khong tang theo SOC, doi bac thang tai bien dai; buoc luoi dong 0,05C.
  B3 Duyet toan bo cac dang dong thoa B2; moi dang: tong Li mat va tong thoi gian tren 45 dieu kien
     (15 vung SOC x 3 nhiet do, nhu nhau), tuong doi so voi CCCV 0,5C.
  B4 "Vua giam lao hoa, vua giam thoi gian": lay bien Pareto; chuan hoa hai truc ve [0, 1] tren bien;
     chon diem goi (knee) = diem xa nhat ve phia goc toa do so voi doan noi hai dau bien. Khong can trong so.
Ghi: tai_lieu/sac_co_dinh/{ung_vien,pareto,bo_sac_de_xuat,so_sanh,moc_thoi_gian}.csv va cac hinh SVG."""
import csv, functools, itertools, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import thiet_ke as tk

GRID = [round(0.3 + 0.05 * i, 2) for i in range(15)]      # 0,30 .. 1,00C
RAMP = False     # dong doi bac thang tai bien dai (khong doc giam)
SLOPE = 0.05     # C / 1 % SOC, chi dung khi RAMP = True
NSL = 20         # lat 1 % SOC moi dai
BANDS = ['0–20 %', '20–40 %', '40–60 %', '60–80 %', '80–100 %']
RED, G3, G5, G1 = '#C8102E', '#1F77B4', '#2CA02C', '#E69F00'
CCCV = (('CCCV 0,3C', 0.3, G3, 'stroke-dasharray="1 3"'), ('CCCV 0,5C', 0.5, G5, 'stroke-dasharray="6 4"'), ('CCCV 1C', 1.0, G1, 'stroke-dasharray="2 3"'))

def band_limit(S, b):
    return max(c for c in GRID if S.safe(tuple(c if i == b else 0.3 for i in range(tk.NB))))

def cur(prof, soc):
    """Dong [C] tai SOC (%): bac thang, doi dong ngay tai bien dai (RAMP = False).
    RAMP = True: ban cu, giam dong tuyen tinh SLOPE o cuoi dai tren (da bo)."""
    b = min(int(soc // 20), tk.NB - 1); top = 20 * (b + 1)
    if RAMP and b < tk.NB - 1 and prof[b + 1] < prof[b]:
        wr = (prof[b] - prof[b + 1]) / SLOPE
        if soc > top - wr: return prof[b] + (prof[b + 1] - prof[b]) * (soc - (top - wr)) / wr
    return prof[b]

class Eval:
    def __init__(self, S, W):
        self.S, self.W = S, W
        self.band = functools.lru_cache(None)(self._band)

    def _band(self, b, Cb, Cn, T):
        p = [0.3] * tk.NB; p[b] = Cb
        if b < tk.NB - 1: p[b + 1] = Cn
        L = t = 0.0
        for k in range(NSL):
            C = cur(tuple(p), 20 * b + (k + 0.5) * 20 / NSL)
            L += self.S.band_val(self.S.dL, b, C, T) / NSL; t += self.S.band_val(self.S.dt, b, C, T, inv=True) / NSL
        return L, t

    def cond(self, p, w, T):
        a, e = map(int, w.split('-'))
        q = self.S.cccv[(w, 0.3, T)]
        L = float(q['cccv_perm_mAh']) * 1e3; t = float(q['T_CCCV_s'])
        for b in range(a // 20, e // 20):
            l, tt = self.band(b, p[b], p[b + 1] if b < tk.NB - 1 else p[b], T); L += l; t += tt
        return L, t          # uAh, s

    def total(self, p, temps=tk.TEMPS):
        L = t = 0.0
        for w in self.W:
            for T in temps:
                l, tt = self.cond(p, w, T); L += l; t += tt
        return L, t

def search(S, W):
    E = Eval(S, W)
    lim = [band_limit(S, b) for b in range(tk.NB)]
    Lr, tr = E.total((0.5,) * tk.NB)
    cands = []
    for p in itertools.product(GRID, repeat=tk.NB):
        if any(p[i + 1] > p[i] + 1e-9 for i in range(tk.NB - 1)) or any(p[i] > lim[i] + 1e-9 for i in range(tk.NB)): continue
        L, t = E.total(p)
        cands.append({'p': p, 'dt': 100 * (t / tr - 1), 'dL': 100 * (L / Lr - 1)})
    cs = sorted(cands, key=lambda c: (c['dt'], c['dL']))
    P, best = [], 9e9
    for c in cs:
        if c['dL'] < best - 1e-9: P.append(c); best = c['dL']
    x0, x1 = min(c['dt'] for c in P), max(c['dt'] for c in P)
    y0, y1 = min(c['dL'] for c in P), max(c['dL'] for c in P)
    for c in P:
        c['nx'] = (c['dt'] - x0) / (x1 - x0); c['ny'] = (c['dL'] - y0) / (y1 - y0)
        c['d'] = (1 - c['nx'] - c['ny']) / 2 ** 0.5          # khoang cach toi doan noi hai dau bien (phia goc)
    knee = max(P, key=lambda c: c['d'])
    return E, lim, cands, P, knee, (Lr, tr)

# ---------------- hinh ----------------
def svg_head(W, H):
    return ['<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" font-family="Helvetica,Arial" font-size="13">' % (W, H),
            '<rect width="100%" height="100%" fill="white"/>']

def axes(s, x0, y0, w, h, xt, yt, X, Y, xl, yl, title, fx='%g', fy='%g'):
    s.append('<text x="%d" y="%d" font-weight="bold">%s</text>' % (x0, y0 - 14, title))
    for v in xt:
        s.append('<line x1="%.1f" x2="%.1f" y1="%d" y2="%d" stroke="#e3e3e3"/><text x="%.1f" y="%d" text-anchor="middle">%s</text>' % (X(v), X(v), y0, y0 + h, X(v), y0 + h + 16, num(fx % v)))
    for v in yt:
        s.append('<line x1="%d" x2="%d" y1="%.1f" y2="%.1f" stroke="#e3e3e3"/><text x="%d" y="%.1f" text-anchor="end">%s</text>' % (x0, x0 + w, Y(v), Y(v), x0 - 6, Y(v) + 4, num(fy % v)))
    s.append('<rect x="%d" y="%d" width="%d" height="%d" fill="none" stroke="#888"/>' % (x0, y0, w, h))
    s.append('<text x="%.1f" y="%d" text-anchor="middle">%s</text>' % (x0 + w / 2, y0 + h + 34, xl))
    s.append('<text transform="translate(%d,%.1f) rotate(-90)" text-anchor="middle">%s</text>' % (x0 - 46, y0 + h / 2, yl))

def num(t):
    return t.replace('.', ',').replace('-', '−')

def legend(s, x, y, items, dy=18):
    for i, (col, dash, lab) in enumerate(items):
        yy = y + dy * i
        s.append('<line x1="%d" x2="%d" y1="%d" y2="%d" stroke="%s" stroke-width="3" %s/><text x="%d" y="%d">%s</text>' % (x, x + 28, yy, yy, col, dash, x + 34, yy + 4, lab))

def fig_pareto(cands, P, knee, path):
    W, H = 560, 430; s = svg_head(W, H)
    x0, y0, w, h = 75, 40, 450, 290
    X = lambda v: x0 + w * (v + 22) / 23; Y = lambda v: y0 + h - h * (v + 0.25) / 2.25
    axes(s, x0, y0, w, h, range(-20, 1, 5), (0, 0.5, 1.0, 1.5, 2.0), X, Y,
         'thời gian sạc so với CCCV 0,5C (%)', 'Li mất vĩnh viễn so với CCCV 0,5C (%)', 'Các dạng dòng thoả ràng buộc và biên Pareto', fy='%.1f')
    for c in cands:
        if -22 <= c['dt'] <= 0.8 and c['dL'] <= 1.95: s.append('<circle cx="%.1f" cy="%.1f" r="1.6" fill="#cfcfcf"/>' % (X(c['dt']), Y(c['dL'])))
    s.append('<polyline points="%s" fill="none" stroke="#6A3D9A" stroke-width="2.5"/>' % ' '.join('%.1f,%.1f' % (X(c['dt']), Y(c['dL'])) for c in P))
    a, b = P[0], P[-1]
    s.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#6A3D9A" stroke-dasharray="5 4"/>' % (X(a['dt']), Y(a['dL']), X(b['dt']), Y(b['dL'])))
    s.append('<circle cx="%.1f" cy="%.1f" r="6" fill="%s"/>' % (X(knee['dt']), Y(knee['dL']), RED))
    s.append('<text x="%.1f" y="%.1f" fill="%s" font-weight="bold">điểm knee: %s</text>' % (X(-21.5), Y(0.12), RED, num(' – '.join('%gC' % c for c in knee['p'][:3])) + ' …'))
    s.append('<text x="%.1f" y="%.1f" fill="%s">(%s %% thời gian, %s %% Li mất)</text>' % (X(-21.5), Y(0.12) + 16, RED, num('%+.1f' % knee['dt']), num('%+.1f' % knee['dL'])))
    s.append('<rect x="%.1f" y="%.1f" width="8" height="8" fill="%s"/>' % (X(0) - 4, Y(0) - 4, G5))
    s.append('<text x="%.1f" y="%.1f" text-anchor="end" fill="%s">CCCV 0,5C</text>' % (X(0) - 8, Y(0) + 18, G5))
    ly = y0 + h + 60
    s.append('<circle cx="%d" cy="%d" r="3" fill="#bbbbbb"/><text x="%d" y="%d">dạng dòng (%d)</text>' % (x0 - 40, ly, x0 - 30, ly + 4, len(cands)))
    legend(s, x0 + 110, ly, [('#6A3D9A', '', 'biên Pareto')])
    legend(s, x0 + 240, ly, [('#6A3D9A', 'stroke-dasharray="5 4"', 'đoạn nối hai đầu biên')])
    s.append('</svg>'); open(path, 'w').write('\n'.join(s))

def fig_dong(p, lim, path):
    W, H = 720, 400; s = svg_head(W, H)
    x0, y0, w, h = 75, 40, 400, 270
    X = lambda v: x0 + w * v / 100; Y = lambda c: y0 + h - h * c / 1.15
    axes(s, x0, y0, w, h, range(0, 101, 20), (0, 0.25, 0.5, 0.75, 1.0), X, Y, 'SOC hiện tại (%)', 'dòng sạc', 'Dòng sạc theo SOC', fy='%gC')
    lp = ['%.1f,%.1f' % (X(20 * b + e), Y(lim[b])) for b in range(tk.NB) for e in (0, 20)]
    s.append('<polyline points="%s" fill="#f6dfe3" stroke="none"/>' % ' '.join(lp + ['%.1f,%.1f' % (X(100), Y(0)), '%.1f,%.1f' % (X(0), Y(0))]))
    for name, C, col, dash in CCCV:
        s.append('<line x1="%.1f" x2="%.1f" y1="%.1f" y2="%.1f" stroke="%s" stroke-width="3" %s/>' % (X(0), X(100), Y(C), Y(C), col, dash))
    # pha CV: dong thuc tu mo phong vong kin tren DFN (0->100 %), dong giam khi ap cham 4,116 V
    cv = []
    for T in (10, 25, 40):
        f = os.path.join(tk.OUT, 'dieu_khien', 'dk-cs-a', 'log_0_100_%d_e+0.csv' % T)
        if not os.path.exists(f): continue
        R = [[float(v) for v in l.split(',')] for l in open(f) if l.strip()]
        pts = [(r[1] * 100, r[5]) for r in R if r[1] >= 0.4]
        k = next(i for i, q in enumerate(pts) if q[1] < 0.5 - 1e-6)
        pts = pts[max(k - 1, 0):]; cv.append((T, pts))
        s.append('<polyline points="%s" fill="none" stroke="%s" stroke-width="1.8"/>' % (' '.join('%.1f,%.1f' % (X(a), Y(c) - 2) for a, c in pts), RED))
    if cv:
        a0, a1 = min(q[1][0][0] for q in cv), max(q[1][0][0] for q in cv); e1 = max(q[1][-1][0] for q in cv)
        s.append('<text x="%.1f" y="%.1f" font-size="11.5" text-anchor="end" fill="%s">pha CV: dòng giảm dần</text>' % (X(100) - 6, Y(0.62), RED))
        s.append('<text x="%.1f" y="%.1f" font-size="11.5" text-anchor="end" fill="%s">(10 / 25 / 40 °C)</text>' % (X(100) - 6, Y(0.62) + 14, RED))
        chu = 'Pha CV (4,116 V) bắt đầu ở %.0f–%.0f %% SOC, dừng khi dòng ≤ C/50 (khoảng %.0f %% SOC) hoặc đạt SOC đích.' % (a0, a1, e1)
    else:
        chu = 'Sau cùng: pha CV ở 4,116 V tới khi dòng ≤ C/50 hoặc đạt SOC đích.'
    qmax = int(a1 * 10) if cv else 1000   # bang tra chi ve toi luc vao CV muon nhat
    s.append('<polyline points="%s" fill="none" stroke="%s" stroke-width="3.5"/>' % (' '.join('%.1f,%.1f' % (X(q / 10), Y(cur(p, q / 10)) - 2) for q in range(0, qmax + 1)), RED))
    lx, ly = x0 + w + 18, y0 + 20
    legend(s, lx, ly, [(RED, '', 'Bộ sạc đề xuất'), (G1, 'stroke-dasharray="2 3"', 'CCCV 1C'), (G5, 'stroke-dasharray="6 4"', 'CCCV 0,5C'),
                                   (G3, 'stroke-dasharray="1 3"', 'CCCV 0,3C')])
    s.append('<rect x="%d" y="%d" width="28" height="12" fill="#f6dfe3"/><text x="%d" y="%d">dòng cho phép</text><text x="%d" y="%d">(an toàn ở 10–40 °C)</text>' % (lx, ly + 66, lx + 34, ly + 76, lx + 34, ly + 94))
    s.append('<text x="%d" y="%d" font-size="12" fill="#555">Dòng đổi bậc ngay tại biên dải (SOC ước lượng 20 %%, 40 %%).</text>' % (x0 - 50, y0 + h + 56))
    s.append('<text x="%d" y="%d" font-size="12" fill="#555">%s</text>' % (x0 - 50, y0 + h + 72, chu))
    s.append('</svg>'); open(path, 'w').write('\n'.join(s))

def series(E, cccv, name, C, start, T, p):
    pts = [(start, 0.0, 'ok')]
    for x in range(start + 20, 101, 20):
        w = f'{start}-{x}'
        if C is None: L, t = E.cond(p, w, T); st = 'ok'
        else: q = cccv[(w, C, T)]; t = float(q['T_CCCV_s']); st = q['cccv_status']
        pts.append((x, t / 60, st))
    return pts

def fig_thoi_gian(E, cccv, p, path):
    W, H = 900, 400; s = svg_head(W, H)
    allser = [('Bộ sạc đề xuất', None, RED, '')] + list(CCCV)
    for k, T in enumerate((25, 10)):
        x0, y0, w, h = 70 + 450 * k, 50, 360, 270
        X = lambda v: x0 + w * v / 240; Y = lambda soc: y0 + h - h * soc / 100
        axes(s, x0, y0, w, h, range(0, 241, 30), range(0, 101, 20), X, Y, 'thời gian (phút)', 'SOC (%)', 'Sạc từ 0 %%, môi trường %d °C' % T)
        for name, C, col, dash in allser[::-1]:
            pts = series(E, cccv, name, C, 0, T, p)
            s.append('<polyline points="%s" fill="none" stroke="%s" stroke-width="%s" %s/>' % (' '.join('%.1f,%.1f' % (X(q[1]), Y(q[0])) for q in pts), col, '3' if C is None else '2.5', dash))
            for q in pts[1:]:
                if q[2] != 'ok': s.append('<text x="%.1f" y="%.1f" font-size="14" fill="%s" text-anchor="middle">✗</text>' % (X(q[1]), Y(q[0]) + 5, col))
                else: s.append('<circle cx="%.1f" cy="%.1f" r="3" fill="%s"/>' % (X(q[1]), Y(q[0]), col))
        if k == 0:
            legend(s, x0 + 200, y0 + h - 84, [(RED, '', 'Bộ sạc đề xuất')] + [(c, d, n) for n, _, c, d in CCCV[::-1]])
    s.append('<text x="70" y="%d" font-size="12" fill="#555">Điểm: SOC đích 20, 40, …, 100 %%. ✗: CCCV vi phạm an toàn (mạ Li hoặc vượt áp).</text>' % (H - 10))
    s.append('</svg>'); open(path, 'w').write('\n'.join(s))

def fig_so_sanh(rows, path):
    """Cot nhom theo nhiet do: thoi gian sac trung binh (phut) va Li mat trung binh (uAh) moi lan sac; so lan vi pham."""
    W, H = 900, 330; s = svg_head(W, H)
    names = [('Bộ sạc đề xuất', RED), ('CCCV 0,3C', G3), ('CCCV 0,5C', G5), ('CCCV 1C', G1)]
    panels = [('t', 'Thời gian sạc trung bình mỗi lần (phút)', (0, 30, 60, 90, 120), '%.0f'), ('L', 'Li mất vĩnh viễn trung bình mỗi lần (µAh)', (0, 20, 40, 60, 80), '%.0f')]
    for k, (key, title, yt, fv) in enumerate(panels):
        x0, y0, w, h = 60 + 450 * k, 40, 380, 210
        lo, hi = yt[0], yt[-1]
        X = lambda g: x0 + w * (g + 0.5) / 3; Y = lambda v: y0 + h - h * (v - lo) / (hi - lo)
        s.append('<text x="%d" y="%d" font-weight="bold">%s</text>' % (x0, y0 - 14, title))
        for v in yt:
            s.append('<line x1="%d" x2="%d" y1="%.1f" y2="%.1f" stroke="#e3e3e3"/><text x="%d" y="%.1f" text-anchor="end">%g</text>' % (x0, x0 + w, Y(v), Y(v), x0 - 6, Y(v) + 4, v))
        s.append('<rect x="%d" y="%d" width="%d" height="%d" fill="none" stroke="#888"/>' % (x0, y0, w, h))
        bw = 24
        for g, T in enumerate(tk.TEMPS):
            s.append('<text x="%.1f" y="%d" text-anchor="middle">%d °C</text>' % (X(g), y0 + h + 17, T))
            for m, (n, col) in enumerate(names):
                r = rows[(n, T)]; v = r[key]
                xc = X(g) + (m - 1.5) * (bw + 3)
                s.append('<rect x="%.1f" y="%.1f" width="%d" height="%.1f" fill="%s"/>' % (xc - bw / 2, Y(v), bw, Y(0) - Y(v), col))
                s.append('<text x="%.1f" y="%.1f" font-size="10" text-anchor="middle">%s</text>' % (xc, Y(v) - 4, num(fv % v)))
                if key == 't' and r['bad']:
                    s.append('<text x="%.1f" y="%.1f" font-size="10" fill="%s" text-anchor="middle">✗%d</text>' % (xc, Y(v) - 16, RED, r['bad']))
    for m, (n, col) in enumerate(names):
        xx = 150 + 170 * m
        s.append('<rect x="%d" y="%d" width="14" height="14" fill="%s"/><text x="%d" y="%d">%s</text>' % (xx, H - 44, col, xx + 20, H - 32, n))
    s.append('<text x="60" y="%d" font-size="12" fill="#555">Trung bình trên 15 vùng SOC (lưới). ✗n: số vùng CCCV vi phạm an toàn (mạ Li hoặc vượt áp) trên 15 vùng; vùng dừng sớm tính tới lúc dừng.</text>' % (H - 8))
    s.append('</svg>'); open(path, 'w').write('\n'.join(s))

def write_csv(path, rows):
    with open(path, 'w', newline='', encoding='utf-8') as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0])); wr.writeheader(); wr.writerows(rows)

def main():
    cccv, _, W = tk.load()
    S = tk.Surrogate(cccv, W)
    E, lim, cands, P, knee, (Lr, tr) = search(S, W)
    p = knee['p']
    print('gioi han', lim, '| so dang dong', len(cands), '| Pareto', len(P))
    print('diem goi', p, 'thoi gian %+.1f %%, Li mat %+.2f %%' % (knee['dt'], knee['dL']))
    O = tk.OUT
    write_csv(os.path.join(O, 'ung_vien.csv'), [{'dong': ' / '.join('%g' % c for c in c_['p']), 'thoi_gian_pct': round(c_['dt'], 2), 'Li_mat_pct': round(c_['dL'], 3)} for c_ in cands])
    write_csv(os.path.join(O, 'pareto.csv'), [{'dong': ' / '.join('%g' % c for c in c_['p']), 'thoi_gian_pct': round(c_['dt'], 2), 'Li_mat_pct': round(c_['dL'], 3),
                                                'thoi_gian_chuan_hoa': round(c_['nx'], 3), 'Li_mat_chuan_hoa': round(c_['ny'], 3), 'khoang_cach': round(c_['d'], 4)} for c_ in P])
    # so sanh voi CCCV, theo nhiet do (trung binh 15 vung)
    rows, out = {}, []
    for T in tk.TEMPS:
        L, t = E.total(p, (T,)); rows[('Bộ sạc đề xuất', T)] = {'t': t / 60 / len(W), 'L': L / len(W), 'bad': 0}
        for n, C, _, _ in CCCV:
            qs = [cccv[(w, C, T)] for w in W]
            rows[(n, T)] = {'t': sum(float(q['T_CCCV_s']) for q in qs) / 60 / len(W), 'L': sum(float(q['cccv_perm_mAh']) for q in qs) * 1e3 / len(W),
                            'bad': sum(q['cccv_status'] != 'ok' for q in qs)}
    for (n, T), r in rows.items():
        out.append({'cach_sac': n, 'Tamb_C': T, 'thoi_gian_tb_phut': round(r['t'], 1), 'Li_mat_tb_uAh': round(r['L'], 2), 'so_vung_vi_pham': r['bad']})
    for n in ['Bộ sạc đề xuất'] + [c[0] for c in CCCV]:
        t = sum(rows[(n, T)]['t'] for T in tk.TEMPS) / 3; L = sum(rows[(n, T)]['L'] for T in tk.TEMPS) / 3; bad = sum(rows[(n, T)]['bad'] for T in tk.TEMPS)
        out.append({'cach_sac': n, 'Tamb_C': 'tat_ca', 'thoi_gian_tb_phut': round(t, 1), 'Li_mat_tb_uAh': round(L, 2), 'so_vung_vi_pham': bad})
        print('%-16s t %.1f phut  L %.2f uAh  vi pham %d/45' % (n, t, L, bad))
    write_csv(os.path.join(O, 'so_sanh.csv'), out)
    # tung dieu kien
    cond = []
    for w in W:
        for T in tk.TEMPS:
            L, t = E.cond(p, w, T); r = {'vung': w, 'Tamb_C': T, 'de_xuat_phut': round(t / 60, 1), 'de_xuat_uAh': round(L, 2)}
            for n, C, _, _ in CCCV:
                q = cccv[(w, C, T)]
                r[n + '_phut'] = round(float(q['T_CCCV_s']) / 60, 1); r[n + '_uAh'] = round(float(q['cccv_perm_mAh']) * 1e3, 2); r[n + '_trang_thai'] = q['cccv_status']
            cond.append(r)
    write_csv(os.path.join(O, 'bo_sac_de_xuat.csv'), cond)
    # moc thoi gian
    moc = []
    for T in tk.TEMPS:
        for a, b in ((20, 80), (0, 80), (0, 100), (80, 100)):
            w = f'{a}-{b}'; r = {'Tamb_C': T, 'vung': w, 'de_xuat_phut': round(E.cond(p, w, T)[1] / 60)}
            for n, C, _, _ in CCCV:
                q = cccv[(w, C, T)]; r[n + '_phut'] = round(float(q['T_CCCV_s']) / 60); r[n + '_trang_thai'] = q['cccv_status']
            moc.append(r)
    write_csv(os.path.join(O, 'moc_thoi_gian.csv'), moc)
    for r in moc: print(r)
    fig_pareto(cands, P, knee, os.path.join(O, 'hinh_pareto.svg'))
    fig_dong(p, lim, os.path.join(O, 'hinh_bo_sac.svg'))
    fig_thoi_gian(E, cccv, p, os.path.join(O, 'hinh_thoi_gian.svg'))
    fig_so_sanh(rows, os.path.join(O, 'hinh_so_sanh.svg'))
    # cac dieu kien Li mat tang/giam so voi CCCV 0,5C
    d = [(r['de_xuat_uAh'] / r['CCCV 0,5C_uAh'] - 1) * 100 for r in cond]
    print('so voi CCCV 0,5C tung dieu kien: Li mat giam o %d/45, tang lon nhat %+.1f %%, giam lon nhat %+.1f %%' % (sum(x < 0 for x in d), max(d), min(d)))
    t5 = [(r['de_xuat_phut'] / r['CCCV 0,5C_phut'] - 1) * 100 for r in cond]
    print('thoi gian: nhanh hon o %d/45, tu %+.1f den %+.1f %%' % (sum(x < -0.5 for x in t5), min(t5), max(t5)))

if __name__ == '__main__':
    main()
