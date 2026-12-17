"""Hinh va bang cho bo dieu khien PI cua bo sac de xuat (vong kin tren DFN, ket qua Kaggle).
python3 src/sac_co_dinh/ve_dieu_khien.py  -> tai_lieu/sac_co_dinh/hinh_dieu_khien.svg, dieu_khien/tong_hop.csv"""
import csv, glob, os
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
D = os.path.join(ROOT, 'tai_lieu', 'sac_co_dinh', 'dieu_khien')
VCV = 4116.0
RED, GRAY = '#C8102E', '#333333'
TCOL = {10: '#1F77B4', 25: '#2CA02C', 40: '#E69F00'}

def num(t): return t.replace('.', ',').replace('-', '−')

ERRS = (0, 5, -5)
ECOL = {0: '#333333', 5: '#1F77B4', -5: '#C8102E'}

def load(w, T, e=0):
    f = glob.glob(os.path.join(D, 'dk-bac-*', 'log_%s_%d_e%+d.csv' % (w, T, e)))[0]
    # cot: t, SOC uoc luong, SOC that dau/cuoi chu ky, I_ref, I cap, I thiet ke(SOC that), V, T, eta min, x_s max, V max trong chu ky
    return [[float(x) for x in l.split(',')] for l in open(f)]

def axes(s, x0, y0, w, h, xt, yt, X, Y, xl, yl, title, fx='%g', fy='%g'):
    s.append('<text x="%d" y="%d" font-weight="bold">%s</text>' % (x0, y0 - 12, title))
    for v in xt:
        s.append('<line x1="%.1f" x2="%.1f" y1="%d" y2="%d" stroke="#e3e3e3"/><text x="%.1f" y="%d" text-anchor="middle">%s</text>' % (X(v), X(v), y0, y0 + h, X(v), y0 + h + 16, num(fx % v)))
    for v in yt:
        s.append('<line x1="%d" x2="%d" y1="%.1f" y2="%.1f" stroke="#e3e3e3"/><text x="%d" y="%.1f" text-anchor="end">%s</text>' % (x0, x0 + w, Y(v), Y(v), x0 - 6, Y(v) + 4, num(fy % v)))
    s.append('<rect x="%d" y="%d" width="%d" height="%d" fill="none" stroke="#888"/>' % (x0, y0, w, h))
    s.append('<text x="%.1f" y="%d" text-anchor="middle">%s</text>' % (x0 + w / 2, y0 + h + 34, xl))
    s.append('<text transform="translate(%d,%.1f) rotate(-90)" text-anchor="middle">%s</text>' % (x0 - 46, y0 + h / 2, yl))

def fig(path):
    W, H = 900, 400
    s = ['<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" font-family="Helvetica,Arial" font-size="13">' % (W, H), '<rect width="100%" height="100%" fill="white"/>']
    # (a) dong theo SOC that, 0 -> 100 %, 25 C
    L = load('0_100', 25)
    x0, y0, w, h = 70, 40, 340, 260
    X = lambda v: x0 + w * v / 100; Y = lambda c: y0 + h - h * c / 1.1
    axes(s, x0, y0, w, h, range(0, 101, 20), (0, 0.25, 0.5, 0.75, 1.0), X, Y, 'SOC thật của pin (%)', 'dòng sạc', '(a) Dòng cấp theo SOC thật (0→100 %, 25 °C)', fy='%gC')
    kcv = next(i for i, r in enumerate(L) if r[11] * 1e3 >= VCV - 0.5)
    s.append('<polyline points="%s" fill="none" stroke="#999" stroke-width="7" opacity="0.35"/>' % ' '.join('%.1f,%.1f' % (X(100 * r[2]), Y(r[6])) for r in L[:kcv + 1]))
    s.append('<polyline points="%s" fill="none" stroke="%s" stroke-width="1.8"/>' % (' '.join('%.1f,%.1f' % (X(100 * r[2]), Y(r[5])) for r in L), RED))
    s.append('<line x1="%.1f" x2="%.1f" y1="%d" y2="%d" stroke="#888" stroke-dasharray="4 3"/>' % (X(100 * L[kcv][2]), X(100 * L[kcv][2]), y0, y0 + h))
    s.append('<text x="%.1f" y="%d" font-size="12" fill="#555" text-anchor="end">bắt đầu CV →</text>' % (X(100 * L[kcv][2]) - 4, y0 + 16))
    ly = y0 + h + 58
    s.append('<line x1="%d" x2="%d" y1="%d" y2="%d" stroke="#999" stroke-width="7" opacity="0.35"/><text x="%d" y="%d">thiết kế</text>' % (x0 - 60, x0 - 34, ly, ly, x0 - 28, ly + 4))
    xx = x0 + 60
    s.append('<line x1="%d" x2="%d" y1="%d" y2="%d" stroke="%s" stroke-width="2"/><text x="%d" y="%d">dòng cấp (vòng kín trên DFN)</text>' % (xx, xx + 22, ly, ly, RED, xx + 27, ly + 4))
    # (b) lech ap trong pha CV
    x0, y0, w, h = 530, 40, 340, 260
    X = lambda t: x0 + w * t / 600; Y = lambda v: y0 + h - h * (v + 1) / 4
    axes(s, x0, y0, w, h, range(0, 601, 100), (-1, 0, 1, 2, 3), X, Y, 'thời gian từ lúc chạm 4,116 V (s)', 'V − 4,116 V (mV)', '(b) Điện áp ở pha CV (0→100 %)')
    s.append('<line x1="%d" x2="%d" y1="%.1f" y2="%.1f" stroke="%s" stroke-dasharray="6 4"/><text x="%d" y="%.1f" font-size="12" fill="%s" text-anchor="end">ngưỡng 2 mV</text>' % (x0, x0 + w, Y(2), Y(2), RED, x0 + w - 4, Y(2) - 5, RED))
    for i, T in enumerate((10, 25, 40)):
        L = load('0_100', T); k = next(j for j, r in enumerate(L) if r[11] * 1e3 >= VCV - 0.5); t0 = L[k][0]
        pts = [(r[0] - t0 + 5, r[11] * 1e3 - VCV) for r in L[k:] if r[0] - t0 <= 600]
        s.append('<polyline points="%s" fill="none" stroke="%s" stroke-width="2"/>' % (' '.join('%.1f,%.1f' % (X(a), Y(b)) for a, b in pts), TCOL[T]))
        s.append('<line x1="%d" x2="%d" y1="%d" y2="%d" stroke="%s" stroke-width="3"/><text x="%d" y="%d">%d °C</text>' % (x0 + 20 + 90 * i, x0 + 48 + 90 * i, y0 + h + 62, y0 + h + 62, TCOL[T], x0 + 54 + 90 * i, y0 + h + 66, T))
    s.append('</svg>'); open(path, 'w').write('\n'.join(s))

def steps(L):
    """SOC that tai cac diem doi bac cua I_ref (1C->0,8C, 0,8C->0,5C)."""
    out = []
    for a, b in zip(L, L[1:]):
        if b[4] < a[4] - 1e-6: out.append(round(100 * b[2], 1))
    return out

def table(path):
    sur = {(r['vung'], r['Tamb_C']): r for r in csv.DictReader(open(os.path.join(ROOT, 'tai_lieu/sac_co_dinh/bo_sac_de_xuat.csv')))}
    rows = []
    for f in sorted(glob.glob(os.path.join(D, 'dk-bac-*', 'kq_*.csv'))):
        for r in csv.reader(open(f)):
            a, b, T, e = float(r[0]), float(r[1]), int(float(r[2])), round(100 * float(r[3])); w = '%d_%d' % (100 * a, 100 * b)
            L = load(w, T, e); sv = sur[('%d-%d' % (100 * a, 100 * b), str(T))]
            cc = [x for x in L if x[7] * 1e3 < VCV - 1 and x[5] >= x[4] - 1e-9]
            rows.append({'vung': '%d-%d' % (100 * a, 100 * b), 'Tamb_C': T, 'sai_so_SOC_pct': e,
                         'doi_bac_SOC_that_pct': ' '.join('%g' % v for v in steps(L)),
                         'sai_dong_CC_maxC': round(max(abs(x[5] - x[4]) for x in cc), 4),
                         'SOC_that_cuoi_pct': round(100 * float(r[13]), 1), 'ly_do_dung': r[15],
                         'vuot_ap_mV': round(float(r[11]) - VCV, 2),
                         'eta_min_mV': round(float(r[9]), 1), 'xs_max': round(float(r[12]), 4), 'Tmax_C': round(float(r[10]), 1),
                         'thoi_gian_phut_DFN': round(float(r[4]) / 60, 1), 'thoi_gian_phut_thay_the': float(sv['de_xuat_phut']),
                         'Li_mat_uAh_DFN': round(1e3 * float(r[5]), 1), 'Li_mat_uAh_thay_the': float(sv['de_xuat_uAh'])})
    rows.sort(key=lambda x: (x['vung'] != '0-100', x['Tamb_C'], ERRS.index(x['sai_so_SOC_pct'])))
    with open(path, 'w', newline='') as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0])); wr.writeheader(); wr.writerows(rows)
    for x in rows: print(x)

if __name__ == '__main__':
    fig(os.path.join(ROOT, 'tai_lieu/sac_co_dinh/hinh_dieu_khien.svg'))
    table(os.path.join(D, 'tong_hop.csv'))
