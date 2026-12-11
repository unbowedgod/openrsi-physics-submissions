"""Parse every bnb2 log of the release and check: final verdict, hashes, env, root boxes,
and that the union of roots covers the canonical domains. Usage: python -I coverage.py <release_root>"""
import sys, os, json, re, glob
from fractions import Fraction as Fr
root = sys.argv[1]
WANT = {'rig.py': '1ad0261beb059ca81f69fddca96199bfd8148dd808836fff676c6a825baecc9f',
        'bnb2.py': '9f4fb62823165b03a002d874285c43d3313c305f41bc8b739c3c07ae73bba9b4',
        'chart_excl.py': '304d874316cdb78304cf9c078e34ca7f6c8f49a163df1f947273ae32084b284d',
        'f_w030.npy': 'ced5a7aa9466085f72fb20ffe698897925a71f1d6666e5c24b77d383ff2da1df',
        'charts_w030c.json': '3237cf5447489b47a73584b16fde632ca76b510c3290214ae206351c7256f8f1',
        'D5_nodes.npy': '87d669a7419b037b801f753c173da484833a49ab2e00726375a8448d6ff1c020',
        'D5_bins.json': 'afa2c4ac0d7330f73feb17f0cb16cb6426a7b6889ceef306db626ace6fbd9b85',
        'dl_ref.json': '79d8402d24fa812c0b369fc733a882ac74e8ac5c49e21befc81cd8b06a7c2fc0'}
def parse(p):
    L = open(p, encoding='utf-8', errors='replace').read().splitlines()
    info = dict(path=os.path.relpath(p, root), hashes={}, env={}, argv=None, final=None, resumed=False, header=L[0] if L else '')
    for ln in L:
        if ln.startswith('sha256 '):
            _, f, h = ln.split()[:3]; info['hashes'][os.path.basename(f)] = h
        elif ln.startswith('env '):
            k, v = ln[4:].split(' = ', 1); info['env'][k] = v
        elif ln.startswith('argv '):
            if info['argv'] is None: info['argv'] = json.loads(ln[5:])
        elif ln.startswith('resumed') or 'resumed from' in ln: info['resumed'] = True
        elif ln.startswith('{') and '"done"' in ln:
            info['final'] = json.loads(ln)
    return info
logs = sorted(glob.glob(os.path.join(root, 'runs', '*', '*.log')))
rows = []
bad = []
for p in logs:
    I = parse(p)
    if I['argv'] is None: continue
    rows.append(I)
    for k, v in I['hashes'].items():
        if k in WANT and v != WANT[k]: bad.append((I['path'], 'hash', k, v))
    fin = I['final']
    if fin is None: bad.append((I['path'], 'no final line'))
    elif not (fin.get('done') is True and fin.get('stuck') == 0 and fin.get('open') == 0):
        bad.append((I['path'], 'final', {k: fin.get(k) for k in ('done', 'stuck', 'open')}))
    if I['argv'][3] != '1.5326754446782214': bad.append((I['path'], 'target', I['argv'][3]))
    if I['env'].get('HEPT_MU') != '[-1.1684855e-12, -1.1684853e-12]': bad.append((I['path'], 'mu', I['env'].get('HEPT_MU')))
    if I['env'].get('HEPT_DUAL2') != '1': bad.append((I['path'], 'dual2', I['env'].get('HEPT_DUAL2')))
    if I['argv'][:3] != ['runs/f_w030.npy', '3', '2']: bad.append((I['path'], 'argv', I['argv'][:3]))
print('logs with argv:', len(rows))
for r in rows:
    fin = r['final'] or {}
    reg = json.loads(r['argv'][5])
    mode = 'obt' if 'HEPT_OBT4' in r['env'] else ('main' if 'HEPT_CHARTS' in r['env'] else '??')
    r['mode'] = mode; r['reg'] = reg
    print(f"{r['path']:45s} {mode:4s} t0=[{reg['lo'][3]}, {reg['hi'][3]}] resumed={r['resumed'] or ('HEPT_RESUME' in r['env'])} processed={fin.get('processed')} done={fin.get('done')} stuck={fin.get('stuck')} open={fin.get('open')} chart={fin.get('chart')}")
print('PROBLEMS:', len(bad))
for b in bad: print('  ', b)
# coverage of the a1 runs (original sweep dirs only)
for mode, d in (('main', 'sweep_main_a1'), ('obt', 'sweep_obt_a1')):
    R_ = [r for r in rows if r['path'].replace('\\', '/').split('/')[1] == d]
    others = set()
    ivs = []
    for r in R_:
        lo, hi = r['reg']['lo'], r['reg']['hi']
        others.add((tuple(lo[:3] + lo[4:]), tuple(hi[:3] + hi[4:])))
        ivs.append((Fr(lo[3]), Fr(hi[3]), r['path']))
    ivs.sort()
    gaps = []; cur = ivs[0][0]
    for a, b, p in ivs:
        if a > cur: gaps.append((float(cur), float(a)))
        cur = max(cur, b)
    print(mode, 'roots', len(R_), 'distinct other-coordinate boxes', others)
    print(mode, 't0 union from', float(ivs[0][0]), 'to', float(cur), 'gaps', gaps)
