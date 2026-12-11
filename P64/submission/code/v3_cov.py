"""V3. Gibbs covariance Cov(s_e,s_f) on theta graphs, two independent evaluations:
 (A) direct: Z = int K_P K_Q K_R dmu_N(t) with closed-form path kernels and their J-derivatives;
 (B) label formula Cov_q(r_a(J_e), r_b(J_f)), q(a,b) ~ d_a rho^P_a d_b rho^Q_b int C~_a C~_b K_R dmu.
Paths have length 1 or 2; e is the FIRST edge of P (at terminal u), f is the edge of Q named by 'fpos' (0: at u, 1: at v)."""
import mpmath as mp
from tp2mp import gegen_table, dl, kl
from v2_tn import nodes
mp.mp.dps = 50
def path(N, Js, mark=None):
    """returns (K, dK) where dK = d/dJ_mark K"""
    n2 = mp.mpf(N)/2
    if len(Js) == 1:
        J = mp.mpf(Js[0]); return (lambda t: mp.e**(J*t)), (lambda t: t*mp.e**(J*t))
    J1, J2 = map(mp.mpf, Js); A = J1**2+J2**2; B = 2*J1*J2
    K = lambda t: mp.hyp0f1(n2, (A+B*t)/4)
    if mark == 0: dK = lambda t: (J1+J2*t)/N*mp.hyp0f1(n2+1, (A+B*t)/4)
    else:         dK = lambda t: (J2+J1*t)/N*mp.hyp0f1(n2+1, (A+B*t)/4)
    return K, dK
def covA(N, P, Q, R, fpos, Qn=120):
    KP, dKP = path(N, P, 0); KQ, dKQ = path(N, Q, fpos)
    KR = [path(N, r)[0] for r in R]
    s = [mp.mpf(0)]*4
    for t, w in nodes(N, Qn):
        r = w*mp.fprod(k(t) for k in KR) if KR else w
        a, da, b, db = KP(t), dKP(t), KQ(t), dKQ(t)
        s[0] += r*a*b; s[1] += r*da*b; s[2] += r*a*db; s[3] += r*da*db
    Z = s[0]; return s[3]/Z - s[1]*s[2]/Z**2
def covB(N, P, Q, R, fpos, L=45, Qn=120):
    lam = mp.mpf(N)/2-1
    def rho(Js, a): return mp.fprod(kl(N, a, J) for J in Js)
    def r(a, J):  # d/dJ log k_a(J)
        return mp.diff(lambda x: mp.log(kl(N, a, x)), mp.mpf(J))
    KR = [path(N, rr)[0] for rr in R]
    M = [[mp.mpf(0)]*L for _ in range(L)]
    for t, w in nodes(N, Qn):
        C = gegen_table(N, L, t); g = w*(mp.fprod(k(t) for k in KR) if KR else 1)
        for a in range(L):
            for b in range(L): M[a][b] += g*C[a]*C[b]
    q = [[dl(N, a)*rho(P, a)*dl(N, b)*rho(Q, b)*M[a][b] for b in range(L)] for a in range(L)]
    Z = mp.fsum(mp.fsum(row) for row in q)
    ra = [r(a, P[0]) for a in range(L)]; rb = [r(b, Q[fpos]) for b in range(L)]
    E1 = mp.fsum(q[a][b]*ra[a] for a in range(L) for b in range(L))/Z
    E2 = mp.fsum(q[a][b]*rb[b] for a in range(L) for b in range(L))/Z
    E12 = mp.fsum(q[a][b]*ra[a]*rb[b] for a in range(L) for b in range(L))/Z
    return E12 - E1*E2
cases = [  # (N, P, Q, R, fpos, label)
 (5, [1, 2], [3, 1], [[2, 2]], 0, "K_{2,3}: e,f share terminal u"),
 (5, [1, 2], [3, 1], [[2, 2]], 1, "K_{2,3}: e at u, f at v"),
 (7, [4, 0.5], [0.5, 4], [[3, 3], [1]], 1, "K_{2,3}+uv"),
 (5, [6, 6], [6, 6], [[6, 6], [6, 6]], 0, "K_{2,4} strong coupling"),
 (9, [0.3, 0.2], [0.4, 0.1], [[0.2, 0.3]], 1, "K_{2,3} weak coupling"),
 (7, [2], [1, 5], [[2, 3], [4, 1]], 1, "theta(1,2,2,2)"),
]
for N, P, Q, R, fp, lab in cases:
    a = covA(N, P, Q, R, fp); b = covB(N, P, Q, R, fp)
    print(f"N={N} {lab}: Cov direct = {mp.nstr(a, 20)}  label formula = {mp.nstr(b, 20)}  |diff| = {mp.nstr(abs(a-b), 3)}", flush=True)
    assert a > 0 and abs(a-b) < mp.mpf(10)**-25*abs(a)
