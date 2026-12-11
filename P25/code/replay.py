"""Clean replay of the P25 package (run from the package root):  python -I code/replay.py [--skip-search]

1. hashes the table inputs, 2. re-runs the deterministic search for N=400 (seed 51, 250 basin-hopping
iterations, ~8 min on one core) from Borisov's table code, 3. rebuilds tammes.json (nine table codes
verbatim + the new N=400 code) and compares it with submission/tammes.json, 4. runs both checkers.
"""
import hashlib, json, os, subprocess, sys
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NS = [72, 85, 100, 110, 130, 150, 161, 218, 250, 400]
LIVE = {72: '0.906849285445', 85: '0.922004026342', 100: '0.933385128903', 110: '0.939026290863',
        130: '0.948266309315', 150: '0.955020893900', 161: '0.958127159882', 218: '0.968881995145',
        250: '0.972800862000', 400: '0.982882791368'}
FROZEN = {72: '0.906849285445', 85: '0.922004026342', 100: '0.933385128903', 110: '0.939026290863',
          130: '0.948266309315', 150: '0.955020893900', 161: '0.958127174616', 218: '0.968881995145',
          250: '0.972802667761', 400: '0.982905526758'}
os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')


def table(n):
    return [[float(x) for x in l.split(',')] for l in open(os.path.join(ROOT, 'inputs', f'cohn_3_{n}.txt')) if l.strip()]


for n in NS:
    p = os.path.join(ROOT, 'inputs', f'cohn_3_{n}.txt')
    print(f'input {hashlib.sha256(open(p, "rb").read()).hexdigest()}  inputs/cohn_3_{n}.txt')

out = os.path.join(ROOT, 'replay_400.txt')
if '--skip-search' not in sys.argv:
    cmd = [sys.executable, '-I', os.path.join(ROOT, 'code', 'opt.py'), '400', 'mbh', '1e9', '51',
           os.path.join(ROOT, 'inputs', 'cohn_3_400.txt'), '250', out]
    print('$ python opt.py 400 mbh 1e9 51 inputs/cohn_3_400.txt 250 replay_400.txt', flush=True)
    subprocess.run(cmd, check=True, cwd=ROOT)

sub = json.load(open(os.path.join(ROOT, 'submission', 'tammes.json')))
for n in NS[:-1]:
    assert sub[str(n)] == table(n), f'N={n} differs from the table code'
print('N=72..250 in submission/tammes.json are the table codes verbatim')
if os.path.exists(out):
    R = np.loadtxt(out, delimiter=',')
    S = np.array(sub['400'])
    print(f'N=400 regenerated vs submitted: max |coordinate difference| = {np.abs(R - S).max():.3e}')

sys.path.insert(0, os.path.join(ROOT, 'code'))
import check, mpmath
data = check.load(os.path.join(ROOT, 'submission', 'tammes.json'))
mpmath.mp.dps = 50
for n in NS:
    P = data[n]
    assert P.shape == (n, 3)
    ce, arg, nc = check.max_cos_exact(P)
    cm = check.max_cos_mp(P)
    assert abs(ce - cm) < mpmath.mpf(10) ** -40
    a = mpmath.acos(ce)
    live, frozen = mpmath.mpf(LIVE[n]), mpmath.mpf(FROZEN[n])
    verdict = 'BEATS live table' if ce < live - mpmath.mpf(10) ** -12 else 'matches live table (within rounding)'
    print(f'N={n:3d} maxcos {mpmath.nstr(ce, 20)}  angle {mpmath.nstr(a, 18)} rad  '
          f'live {LIVE[n]} (cos diff {mpmath.nstr(live - ce, 4)}, angle diff {mpmath.nstr(a - mpmath.acos(live), 4)} rad)  '
          f'frozen {FROZEN[n]} (cos diff {mpmath.nstr(frozen - ce, 4)})  -> {verdict}', flush=True)
