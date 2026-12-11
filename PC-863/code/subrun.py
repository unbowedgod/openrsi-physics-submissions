"""Ridge classes of a facet of L(2,2,4,4) via a PANDA sub-run on its vertex set with stabilizer maps."""
import sys, os, re, subprocess, subprocess, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from adm2244 import *
from canon2244 import stabilizer_fast, apply, AXP
IDX = np.arange(256).reshape(4, 4, 4, 4)
COLKEY = {bytes(V64[:, c].astype(np.uint8)): c for c in range(V64.shape[1])}
NAMES = [f"p{a}{b}_{x}{y}" for (a, b, x, y) in coords]
def coord_perm(g):
    gam = apply(IDX, g).ravel()            # T'[j] = T[gam[j]]
    Vg = V64[gam]                           # row j = vertex gam[j]
    phi = [COLKEY[bytes(Vg[:, c].astype(np.uint8))] for c in range(V64.shape[1])]
    return phi
def write_panda(S, path, rng, ngen=12):
    T = [i for i in range(NV) if S[i] == 0]
    stab = stabilizer_fast(S)
    gens = [stab[i] for i in rng.choice(len(stab), size=min(ngen, len(stab)), replace=False)] if len(stab) > 1 else []
    lines = ["Names", " ".join(NAMES), "Maps"]
    for g in gens:
        phi = coord_perm(g)
        lines.append(" ".join(NAMES[phi[c]] for c in range(len(NAMES))))
    lines.append("Vertices")
    for i in T: lines.append(" ".join(str(int(t)) for t in V64[i]))
    open(path, 'w', newline='\n').write("\n".join(lines) + "\n")
    return len(stab), len(T)
def parse_ineqs(txt):
    out = []
    sec = txt.split('Inequalities:', 1)[1] if 'Inequalities:' in txt else ''
    for l in sec.splitlines():
        if '<=' not in l: continue
        lhs, rhs = l.split('<=')
        c = np.zeros(64, dtype=object)
        for m in re.finditer(r'([+-]?)(\d*)(p\d+_\d+)', lhs):
            c[NAMES.index(m.group(3))] += (-1 if m.group(1) == '-' else 1) * (int(m.group(2)) if m.group(2) else 1)
        out.append((c, int(rhs)))
    return out
def run_panda(path, threads=4, timeout=None, extra=''):
    """Run PANDA on an input file. PANDA binary: env PANDA (default 'panda' on PATH). On Windows the
    binary is run inside WSL (env PANDA_WSL_DISTRO, default 'Ubuntu') with the file path translated."""
    import platform
    exe = os.environ.get('PANDA', 'panda')
    ap = os.path.abspath(path)
    if platform.system() == 'Windows':
        drive, rest = ap[0].lower(), ap[2:].replace('\\', '/')
        wpath = f'/mnt/{drive}{rest}'
        cmd = ['wsl', '-d', os.environ.get('PANDA_WSL_DISTRO', 'Ubuntu'), '--', 'bash', '-c', f'ulimit -v 6000000; {exe} -t {threads} {extra} "{wpath}" 2>&1']
    else:
        cmd = ['bash', '-c', f'ulimit -v 6000000; {exe} -t {threads} {extra} "{ap}" 2>&1']
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    return r.stdout
