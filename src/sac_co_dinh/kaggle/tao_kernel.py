"""Tao cac kernel Kaggle chay bo sac co dinh tren DFN (Octave).
python3 tao_kernel.py <thu_muc_ra> <so_kernel> [A|B|smoke]
Chia viec theo uoc luong thoi gian (LPT) vao so_kernel x 4 tien trinh."""
import csv, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
PROFILES = {0: (0.5, 0.5, 0.5, 0.5, 0.5),   # CCCV 0,5C chay lai bang Octave (doi chung + kiem tra)
            1: (1, 1, 0.7, 0.5, 0.5),       # nhanh
            2: (1, 0.8, 0.6, 0.5, 0.5),     # trung binh
            3: (1, 0.5, 0.5, 0.5, 0.5)}     # cham (ben)
# giay may / giay mo phong tren Kaggle: CCCV 0,5C do duoc 0,51 (10 C) va 0,17 (25 C); bo sac nhieu
# bac do duoc 0,51 o 25 C (gap 3 lan) -> nhan 3 cho ho so 1-3; 40 C uoc luong nhu 25 C
TFAC = {10: 0.51, 25: 0.17, 40: 0.17}
PFAC = {0: 1.0, 1: 3.0, 2: 3.0, 3: 3.0}
# dot A (bao cao som): 5 vung mot dai + 0-100 (di qua moi cho chuyen bac); dot B: 9 vung con lai
WAVE_A = {'0-20', '20-40', '40-60', '60-80', '80-100', '0-100'}
NSLOT = 4

def jobs():
    T = {}
    for x in csv.DictReader(open(os.path.join(ROOT, 'tai_lieu/ket_qua_luoi/grid_all.csv'))):
        if x['Cbase'] == '0.5':
            T[(x['window'], int(x['Tamb_C']))] = float(x['T_CCCV_s'])
    out = []
    for p, r in PROFILES.items():
        if p not in USE: continue
        for (w, t), tc in T.items():
            if (w in WAVE_A) != (WAVE == 'A'): continue
            a, b = (int(v) for v in w.split('-'))
            cost = ((tc + (b - a) / 100 * 7200) * TFAC[t] + 60) * PFAC[p]
            out.append(((p,) + r + (a / 100, b / 100, t), cost))
    return out

USE = (1, 2, 3)      # CCCV 0,5C (ho so 0) da khop MATLAB toi 0,003 %: dung so luoi MATLAB lam doi chung
WAVE = 'A'

def main():
    global WAVE
    outdir, nk = sys.argv[1], int(sys.argv[2])
    WAVE = sys.argv[3] if len(sys.argv) > 3 else 'A'
    smoke = WAVE == 'smoke'
    if smoke: WAVE = 'A' 
    J = jobs()
    if smoke:
        J = [j for j in J if (j[0][0] == 0 and j[0][6:] == (0.6, 0.8, 25)) or (j[0][0] == 1 and j[0][6:] == (0.2, 0.6, 25))]
    J.sort(key=lambda j: -j[1])
    slots = [[[], 0.0] for _ in range(nk * NSLOT)]
    for j, c in J:
        s = min(slots, key=lambda s: s[1]); s[0].append(j); s[1] += c
    chay = open(os.path.join(HERE, 'chay.m')).read()
    for k in range(nk):
        mine = slots[k * NSLOT:(k + 1) * NSLOT]
        print(f'kernel {k}: ' + ', '.join(f'{len(s[0])} viec/{s[1]/3600:.1f} h' for s in mine))
        lists = ['\n'.join(','.join(f'{v:g}' for v in j) for j in s[0]) for s in mine]
        py = f'''import subprocess, os, glob
CHAY = {chay!r}
LISTS = {lists!r}
subprocess.run('apt-get update -qq >/dev/null 2>&1; DEBIAN_FRONTEND=noninteractive apt-get install -y -qq octave >/tmp/apt.log 2>&1', shell=True)
c = glob.glob('/kaggle/input/**/dfn_params.m', recursive=True)
env = dict(os.environ, CODEDIR=os.path.dirname(os.path.dirname(c[0])), OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
os.chdir('/kaggle/working'); open('chay.m', 'w').write(CHAY)
ps = []
for i, L in enumerate(LISTS):
    if not L: continue
    open(f'jobs_{{i}}.csv', 'w').write(L + '\\n')
    e = dict(env, JOBFILE=f'jobs_{{i}}.csv', OUTFILE=f'kq_{WAVE}{k}_{{i}}.csv')
    ps.append(subprocess.Popen('octave-cli --no-gui -q chay.m > log_{{}}.txt 2>&1'.format(i), shell=True, env=e))
for p in ps: p.wait()
for f in sorted(glob.glob('kq_*.csv')): print(f, open(f).read(), flush=True)
for f in sorted(glob.glob('log_*.txt')): print(f, open(f).read()[-1500:], flush=True)
'''
        kd = os.path.join(outdir, f'k{k}'); os.makedirs(kd, exist_ok=True)
        open(os.path.join(kd, 'run.py'), 'w').write(py)
        name = ('fix-smoke' if smoke else f'fix-dfn-{WAVE.lower()}{k}')
        json.dump({'id': f'nxbnxb/{name}', 'title': name, 'code_file': 'run.py', 'language': 'python',
                   'kernel_type': 'script', 'is_private': True, 'enable_gpu': False, 'enable_internet': True,
                   'dataset_sources': ['nxbnxb/lgm50-dfn-code'], 'competition_sources': [], 'kernel_sources': []},
                  open(os.path.join(kd, 'kernel-metadata.json'), 'w'))

if __name__ == '__main__':
    main()
