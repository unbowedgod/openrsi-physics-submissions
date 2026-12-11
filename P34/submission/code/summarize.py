"""Summarise all verification artefacts into one text report (check_output.txt)."""
import json, numpy as np, sys, os
base = sys.argv[1] if len(sys.argv) > 1 else '..'
def run_summary(d):
    C = np.load(os.path.join(d, 'chunks.npy')); R = [json.loads(l) for l in open(os.path.join(d, 'results.jsonl'))]
    ids = {r['id'] for r in R}
    S = np.array([r['stats'] for r in R]).sum(0)
    leaves = int(S[1] + S[2] + S[3] + S[4] + S[5] + S[6] + S[7])
    out = {'chunks': len(C), 'chunks_closed': len(R), 'all_chunks_covered': ids == set(range(len(C))),
           'boxes': int(S[0]), 'leaves': leaves, 'tree_consistent': bool(2 * (S[0] - leaves) + len(C) == S[0]),
           'leaf_contraction_empty': int(S[1]), 'leaf_x_eq_single': int(S[2]), 'leaf_x_eq_cluster': int(S[3]),
           'leaf_y_eq_single': int(S[4]), 'leaf_y_eq_cluster': int(S[5]), 'leaf_krawczyk_cube': int(S[6]),
           'leaf_cluster_identity': int(S[7]), 'aborted_chunks': int(sum(1 for r in R if r['stats'][9])),
           'unresolved_boxes': int(S[10]), 'cpu_seconds': round(sum(r['sec'] for r in R), 1),
           'max_depth': int(max(r['stats'][8] for r in R))}
    out['verdict'] = 'COMPLETE: every box excluded or inside a verified uniqueness cube' if (out['all_chunks_covered'] and out['unresolved_boxes'] == 0 and out['aborted_chunks'] == 0 and out['tree_consistent']) else 'INCOMPLETE'
    return out
def distinct(Z):   # embed.py lists every >= 6-body line in both orientations, so the cubes come in near-coincident pairs
    return sum(1 for i in range(len(Z)) if not any(np.abs(Z[i] - Z[j]).max() < 1e-9 for j in range(i)))
print('== Problem 34 / Theorem A-B verification report ==')
print('Official Problem 34 checker: NOT RUN (Hugging Face package gated, HTTP 401 without token).')
R3 = run_summary(os.path.join(base, 'runs/replay_fix'))
print('R3 replay_fix (bb5.py with the underflow guard; kboxes_sym.npy)', json.dumps(R3))
K = json.load(open('krawczyk_sym_report.json'))
print('Krawczyk symmetric cubes', json.dumps({'n': len(K), 'krawczyk_ok': sum(r['ok'] for r in K), 'exactly_invariant': sum(r['invariant'] for r in K),
      'contain_R1_cube': sum(r['contains_old'] for r in K), 'rho': K[0]['rho'], 'class0': sum(r['class'] == 0 for r in K), 'class2': sum(r['class'] == 2 for r in K),
      'distinct_centres_1e-9_apart': distinct(np.array([r['centre'] for r in K], float))}))
E = json.load(open('exist_report.json'))
print('Existence in cubes', json.dumps({'n': len(E), 'exist_ok': sum(r['exist_ok'] for r in E), 'inside_verified_cube': sum(r['inside_verified_box'] for r in E)}))
A = json.load(open(os.path.join(base, 'runs/audit/audit_check.json'))); B = json.load(open(os.path.join(base, 'runs/audit/audit_retry.json')))
print('Independent leaf audit (leaves sampled from R1; checker independent of bb5.py)', json.dumps({'sampled_leaves': A['n'], 'confirmed_budget_2048': A['confirmed'], 'retried': B['n'],
      'confirmed_on_retry_budget_60000': B['confirmed'], 'total_confirmed': A['confirmed'] + B['confirmed'], 'max_subboxes_retry': max(r['subboxes'] for r in B['results'])}))
print('-- pre-fix runs: bb5.py before the underflow guard of 2026-12-11; kept as a record, superseded by R3 replay_fix above --')
for name, d in (('R1 full1 (kboxes.npy)', 'runs/full1'), ('R3 replay_sym (kboxes_sym.npy)', 'runs/replay_sym')):
    p = os.path.join(base, d)
    if os.path.exists(os.path.join(p, 'results.jsonl')):
        print('pre-fix', name, json.dumps(run_summary(p)))
old = {r['id']: r for r in map(json.loads, open(os.path.join(base, 'runs/replay_sym/results.jsonl')))}
new = [json.loads(l) for l in open(os.path.join(base, 'runs/replay_fix/results.jsonl'))]
print('R3 replay_fix vs pre-fix replay_sym, per chunk', json.dumps({'chunks_compared': len(new),
      'stats_identical': sum(r['stats'] == old[r['id']]['stats'] and r['unres'] == old[r['id']]['unres'] for r in new),
      'krawczyk_cube_leaves_identical_per_chunk': all(r['stats'][6] == old[r['id']]['stats'][6] for r in new)}))
print('Final verdict (R3 replay_fix, fixed code):', R3['verdict'])
