"""Tao kernel Kaggle chay bo dieu khien bo sac de xuat vong kin tren DFN (Octave).
python3 tao_kernel_dk.py <thu_muc_ra> <ten_kernel> <ca1;ca2;...>   (ca = soc0,soc1,Tamb_C; moi ca 1 tien trinh)
Ma bo_dieu_khien.m va chay_dk.m duoc nhung vao run.py (khong can cap nhat dataset)."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
outdir, name, cases = sys.argv[1], sys.argv[2], sys.argv[3].split(';')
SCRIPT = sys.argv[4] if len(sys.argv) > 4 else 'chay_dk'   # 'chay_zn': thi nghiem Ziegler-Nichols
slots = [[] for _ in range(4)]
for i, c in enumerate(cases): slots[i % 4].append(c)
CHAY = open(os.path.join(HERE, SCRIPT + '.m')).read()
ZN = open(os.path.join(HERE, '..', 'zn_thu.m')).read()
BDK = open(os.path.join(HERE, '..', 'bo_dieu_khien.m')).read()
py = f'''import subprocess, os, glob
CHAY = {CHAY!r}
BDK = {BDK!r}
ZN = {ZN!r}
LISTS = {['\n'.join(s) for s in slots]!r}
subprocess.run('apt-get update -qq >/dev/null 2>&1; DEBIAN_FRONTEND=noninteractive apt-get install -y -qq octave >/tmp/apt.log 2>&1', shell=True)
c = glob.glob('/kaggle/input/**/dfn_params.m', recursive=True)
env = dict(os.environ, CODEDIR=os.path.dirname(os.path.dirname(c[0])), OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
os.chdir('/kaggle/working'); open('chay.m', 'w').write(CHAY); open('bo_dieu_khien.m', 'w').write(BDK); open('zn_thu.m', 'w').write(ZN)
ps = []
for i, L in enumerate(LISTS):
    if not L: continue
    open(f'jobs_{{i}}.csv', 'w').write(L + '\\n')
    e = dict(env, JOBFILE=f'jobs_{{i}}.csv', OUTFILE=f'kq_{{i}}.csv')
    ps.append(subprocess.Popen(f'octave-cli --no-gui -q chay.m > olog_{{i}}.txt 2>&1', shell=True, env=e))
for p in ps: p.wait()
for f in sorted(glob.glob('kq_*.csv') + glob.glob('zn_*.csv')): print(f, open(f).read(), flush=True)
for f in sorted(glob.glob('olog_*.txt')): print(f, open(f).read()[-1500:], flush=True)
'''
kd = os.path.join(outdir, name); os.makedirs(kd, exist_ok=True)
open(os.path.join(kd, 'run.py'), 'w').write(py)
json.dump({'id': f'nxbnxb/{name}', 'title': name, 'code_file': 'run.py', 'language': 'python',
           'kernel_type': 'script', 'is_private': True, 'enable_gpu': False, 'enable_internet': True,
           'dataset_sources': ['nxbnxb/lgm50-dfn-code'], 'competition_sources': [], 'kernel_sources': []},
          open(os.path.join(kd, 'kernel-metadata.json'), 'w'))
print(kd)
