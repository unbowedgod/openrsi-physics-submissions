"""Symmetrised Krawczyk boxes. For each embedding e we build the reflection map T_e(z) = (x, P u, -P v)
(P pairs each off body with its mirror image: identity for class 0; swap of the two mirror bodies for class 2),
symmetrise the centre so that T_e(z_e) = z_e exactly in floating point, and verify Krawczyk on the cube
Z = [z_e - rho, z_e + rho], which is then exactly T_e-invariant. Uniqueness + invariance => the only zero of the
full system in Z satisfies T_e(z) = z, i.e. some v_a = 0 (an off body ON the line): never exactly 5 on the line.
Also checks that every box of kboxes.npy (used by the running B&B) is contained in its new verified box."""
import numpy as np, json
from scipy.linalg import qr
import krawczyk as KR
E = json.load(open('krawczyk_report.json')); old = np.load('kboxes.npy')
RHO = 3e-4 + 1e-8
out = []; rep = []
for e, rec in enumerate(E):
    z = np.array(rec['z'])
    v = z[8:11]; u = z[5:8]
    online = [a for a in range(3) if abs(v[a]) < 1e-8]
    P = list(range(3))
    if rec['class'] == 2:
        assert len(online) == 1, (e, v)
        a0 = online[0]; pair = [a for a in range(3) if a != a0]
        assert abs(u[pair[0]] - u[pair[1]]) < 1e-8 and abs(v[pair[0]] + v[pair[1]]) < 1e-8, (e, u, v)
        P[pair[0]], P[pair[1]] = pair[1], pair[0]
        um = 0.5 * (u[pair[0]] + u[pair[1]]); vm = 0.5 * (v[pair[0]] - v[pair[1]])
        z[5 + pair[0]] = um; z[5 + pair[1]] = um; z[8 + pair[0]] = vm; z[8 + pair[1]] = -vm; z[8 + a0] = 0.0
    else:
        assert len(online) == 3, (e, v)
        z[8:11] = 0.0
    # exact invariance check of the centre
    Tz = np.concatenate([z[:5], z[5:8][P], -z[8:11][P]])
    assert np.array_equal(Tz, z), e
    J = KR.J_float(z); _, _, piv = qr(J.T, pivoting=True); rows = sorted(piv[:11].tolist())
    C = np.linalg.inv(J[rows])
    ok, (Zlo, Zhi), K = KR.krawczyk(z, RHO, rows, C)
    Zlo = np.array(Zlo); Zhi = np.array(Zhi)
    TZlo = np.concatenate([Zlo[:5], Zlo[5:8][P], -Zhi[8:11][P]]); TZhi = np.concatenate([Zhi[:5], Zhi[5:8][P], -Zlo[8:11][P]])
    inv = np.array_equal(TZlo, Zlo) and np.array_equal(TZhi, Zhi)
    contains_old = bool(np.all(Zlo <= old[e][:, 0]) and np.all(Zhi >= old[e][:, 1]))
    import mpmath
    margin = min(min(float(mpmath.mpf(K[k].a)) - Zlo[k] for k in range(11)), min(Zhi[k] - float(mpmath.mpf(K[k].b)) for k in range(11)))
    print(e, rec['class'], 'P', P, 'krawczyk', ok, 'invariant', inv, 'contains old box', contains_old, f'margin {margin:.2e}', flush=True)
    rep.append({'idx': e, 'class': rec['class'], 'P': P, 'ok': bool(ok), 'invariant': bool(inv), 'contains_old': contains_old,
                'rho': RHO, 'centre': z.tolist(), 'rows': rows, 'Zlo': Zlo.tolist(), 'Zhi': Zhi.tolist()})
    out.append(np.stack([Zlo, Zhi], -1))
np.save('kboxes_sym.npy', np.array(out)); json.dump(rep, open('krawczyk_sym_report.json', 'w'), indent=1)
print('all ok:', all(r['ok'] and r['invariant'] and r['contains_old'] for r in rep))
