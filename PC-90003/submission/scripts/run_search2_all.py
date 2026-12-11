"""Run search2.py for main then obtuse, sequentially (one core). Usage: python -I run_search2_all.py <work_dir>"""
import sys, os, subprocess
w = os.path.abspath(sys.argv[1]); py = sys.executable
rel = os.path.join(w, 'zenodo_x', 'LeeMarshall1113-heptagon-packing-f39d6ae')
env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
for mode, seed, n in (('main', '90003', '2000'), ('obt', '90004', '400')):
    with open(os.path.join(w, 'search', f'slsqp_{mode}.out'), 'w') as fo:
        subprocess.run([py, '-I', os.path.join(w, 'scripts', 'search2.py'), os.path.join(w, 'scripts'), rel,
                        os.path.join(w, 'search', f'slsqp_{mode}.json'), seed, mode, n,
                        os.path.join(w, 'search', 'search_seed90003.json')], stdout=fo, stderr=subprocess.STDOUT, env=env, cwd=os.path.join(w, 'search'))
