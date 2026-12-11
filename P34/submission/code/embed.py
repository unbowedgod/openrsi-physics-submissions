"""Embeddings of known CCs with >= 6 collinear bodies (classes 0 and 2) into the 5-on-a-line gauge.
Returns list of 11-vectors z = (x1..x5, u1..u3, v1..v3) satisfying the gauge (c=0 in x, ordering, c_y>=0, x1+x5>=0)
up to ties (all tie-orderings are generated)."""
import json, itertools, numpy as np
def canon_line(q, idx_line):
    # rotate so that bodies idx_line lie on the x-axis, centre of mass at x=0
    P = q[list(idx_line)]
    d = P[-1] - P[0]; th = np.arctan2(d[1], d[0])
    Rm = np.array([[np.cos(-th), -np.sin(-th)], [np.sin(-th), np.cos(-th)]])
    q2 = (q - q.mean(0)) @ Rm.T
    yline = q2[list(idx_line), 1].mean()
    q2[:, 1] -= yline         # line at y=0 (com y = -yline)
    return q2
def embeddings(q, line_sets):
    out = []
    for L in line_sets:
        for five in itertools.combinations(L, 5):
            off = [i for i in range(8) if i not in five]
            q2 = canon_line(q, L)
            for sx in (1, -1):
                for sy in (1, -1):
                    Q = q2.copy(); Q[:, 0] *= sx; Q[:, 1] *= sy
                    Q[:, 0] -= Q[:, 0].mean()
                    x = np.sort(Q[list(five), 0])
                    offp = Q[off]
                    if offp[:, 1].sum() < -1e-12: continue
                    if x[0] + x[-1] < -1e-12: continue
                    # all orderings of off bodies consistent with u1<=u2<=u3 (ties -> all)
                    for perm in itertools.permutations(range(3)):
                        o = offp[list(perm)]
                        if o[0, 0] <= o[1, 0] + 1e-9 and o[1, 0] <= o[2, 0] + 1e-9:
                            z = np.concatenate([x, o[:, 0], o[:, 1]])
                            if not any(np.abs(z - w).max() < 1e-9 for w in out):
                                out.append(z)
    return out
def known_embeddings(path='classes_n8.json'):
    res = json.load(open(path))
    E = []
    for cid in (0, 2):
        q = np.array(res[cid]['q'])
        # lines with >= 6 bodies
        lines = set()
        for i, j in itertools.combinations(range(8), 2):
            d = q[j] - q[i]; d /= np.linalg.norm(d); nrm = np.array([-d[1], d[0]])
            on = tuple(k for k in range(8) if abs((q[k] - q[i]) @ nrm) < 1e-8)
            if len(on) >= 6: lines.add(tuple(sorted(on, key=lambda k: (q[k] @ d))))
        for L in lines:
            for z in embeddings(q, [L]):
                E.append((cid, z))
    return E
if __name__ == '__main__':
    E = known_embeddings()
    print(len(E), 'embeddings;', sum(1 for c, _ in E if c == 0), 'from class 0,', sum(1 for c, _ in E if c == 2), 'from class 2')
    np.save('embeddings.npy', np.array([z for _, z in E])); np.save('embeddings_cls.npy', np.array([c for c, _ in E]))
