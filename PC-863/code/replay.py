"""Clean replay of the PC-863 (2,2,4,4) completeness certificate.

Inputs: ../submission/reps_2244.json (34 facet-class representatives).
Steps (all exact rational/integer arithmetic):
 A. Representatives: each is a facet of L(2,2,4,4) (validity on the 256 deterministic vertices, affine
    rank of the tight set = 47), pairwise inequivalent and with orbit sizes summing to the facet count,
    using an explicit enumeration of the relabelling group (r2_verify_reps.py).
 B. Closure: for every non-positivity class K, all ridges of K are enumerated (cdd double description,
    gmp, for <=112 tight vertices; PANDA sub-run with stabilizer maps and --integer-type=safe otherwise),
    each ridge is rotated to the adjacent facet and the neighbour is canonicalised (canon2244); every
    neighbour must lie in one of the 34 classes.
 C. NS vertices: symmetric adjacency decomposition over the vertices of the no-signalling polytope
    (ns_adm.py), then each nonlocal vertex class must violate a facet of a known class (ns_witness.py).
 Lemma (see README): B + C imply that the list is complete.
Usage: python replay.py [--skip-closure]   (prints one JSON verdict as the last line)"""
import sys, os, json, subprocess, time, hashlib
HERE = os.path.dirname(os.path.abspath(__file__))
SUB = os.path.join(HERE, '..', 'submission')
WORK = os.path.join(HERE, '..', 'replay_work')
os.makedirs(WORK, exist_ok=True)
def py(*args):
    r = subprocess.run([sys.executable, *args], cwd=WORK, capture_output=True, text=True)
    sys.stdout.write(r.stdout[-3000:]); sys.stderr.write(r.stderr[-3000:])
    if r.returncode: raise SystemExit('step failed: ' + ' '.join(args))
    return r.stdout
t0 = time.time()
reps = json.load(open(os.path.join(SUB, 'reps_2244.json')))
# state file in the format used by the scripts
sys.path.insert(0, HERE)
import numpy as np
from canon2244 import canon, GROUP_ORDER
classes = {}
for c in reps['classes']:
    S = c['slack_on_deterministic_vertices']
    cf, stab = canon(np.array(S))
    k = hashlib.sha1(cf).hexdigest()
    assert k[:10] == c['id'], 'canonical id mismatch'
    classes[k] = dict(S=S, tight=S.count(0), maxslack=max(S), orbit=GROUP_ORDER // stab, stab=stab, done=True)
json.dump({'classes': classes, 'log': []}, open(os.path.join(WORK, 'adm_state.json'), 'w'))
print('== A. representatives'); outA = py(os.path.join(HERE, 'r2_verify_reps.py'), 'adm_state.json', 'verify_reps.json')
A = json.loads(outA.strip().splitlines()[-1])
B = None
if '--skip-closure' not in sys.argv:
    print('== B. closure of the non-positivity classes')
    nonpos = sorted([(c['tight'], k) for k, c in classes.items() if c['tight'] != 240])
    recs = []
    for i in range(len(nonpos)):
        out = py(os.path.join(HERE, 'r2_closure.py'), str(i))
        recs.append(json.loads(out.strip().splitlines()[-1]))
    B = dict(classes_checked=len(recs), unknown_neighbours=sum(r['unknown_neighbours'] for r in recs), methods=sorted(set(r['method'].split(' ')[0] for r in recs)))
print('== C. NS vertex classes and witnesses')
py(os.path.join(HERE, 'ns_adm.py'))
outC = py(os.path.join(HERE, 'ns_witness.py'), 'ns_vertex_classes.json', 'ns_witness.json')
C = json.load(open(os.path.join(WORK, 'ns_witness.json')))
nsv = json.load(open(os.path.join(WORK, 'ns_vertex_classes.json')))
verdict = dict(problem='PC-863', scenario='(X,Y,A,B)=(2,2,4,4)', facet_classes=A['distinct'], facets=A['total_facets'],
               reps_ok=A['all_ok'], closure=B, ns_vertex_classes=len(nsv),
               ns_nonlocal_classes_with_known_witness=C['all_nonlocal_have_known_witness'],
               complete=bool(A['all_ok'] and B is not None and B['unknown_neighbours'] == 0 and B['classes_checked'] == A['distinct'] - 1 and C['all_nonlocal_have_known_witness']),
               seconds=round(time.time() - t0))
print(json.dumps(verdict))
