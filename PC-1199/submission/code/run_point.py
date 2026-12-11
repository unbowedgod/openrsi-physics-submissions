"""Certify Delta(t; sigma, hbar) for one parameter point over all D_t x D_t blocks.

usage: python run_point.py t sigma hbar [out.jsonl]
sigma, hbar are decimal strings; the certified statement is for these exact decimal values.
"""
import sys, json, time
import numpy as np
from kim_cert import chain_data, sector_bases, W_full, sector_W, block_T, gershgorin_certify
from exact_ops import exact_operators

_cache = {}


def setup(t):
    if t in _cache:
        return _cache[t]
    cd = chain_data(t)
    labels, B = sector_bases(t, cd)
    ops, log = exact_operators(t, cd)
    _cache[t] = (cd, labels, B, ops, log)
    return _cache[t]


def exact_counts(V1, V2, ops):
    """number of independent exact eigen-operators (+1, -1) in block (V1, V2) (rigorous lower bound)"""
    d1, d2 = V1.shape[1], V2.shape[1]
    res = {}
    for sgn in (+1, -1):
        vecs = []
        if sgn == +1 and V1 is V2:
            vecs.append(np.eye(d1).ravel())                 # sector projector
        for name, s, A in ops:
            if s != sgn:
                continue
            a = V1.conj().T @ A @ V2
            if np.linalg.norm(a) > 1e-8:
                vecs.append(a.ravel())
        if not vecs:
            res[sgn] = 0
            continue
        M = np.array(vecs)
        sv = np.linalg.svd(M, compute_uv=False)
        # entries are accurate to ~1e-13; singular values > 1e-6 are certainly nonzero (Weyl)
        res[sgn] = int(np.sum(sv > 1e-6))
        assert np.all((sv > 1e-6) | (sv < 1e-10)), sv
    return res[+1], res[-1]


def certify_point(t, sigma, hbar, verbose=False):
    cd, labels, B, ops, log = setup(t)
    t0 = time.time()
    Wm, Wr = W_full(t, hbar, cd)
    WL = {L: sector_W(Wm, Wr, B[L][0], B[L][1]) for L in labels}
    blocks = []
    for i, L1 in enumerate(labels):
        for L2 in labels[i:]:
            V1, V2 = B[L1][0], B[L2][0]
            npl, nmi = exact_counts(V1, V2 if L2 != L1 else V1, ops)
            Tm, Tr = block_T(WL[L1][0], WL[L1][1], WL[L2][0], WL[L2][1], B[L1][2], B[L2][2], sigma)
            tb = time.time()
            r = gershgorin_certify(Tm, Tr, n_exact_plus=npl, n_exact_minus=nmi)
            r.pop("lam", None)
            r["top_center"] = None if r.get("top_center") is None else [r["top_center"].real, r["top_center"].imag]
            r.update(L1=list(L1), L2=list(L2), n_exact_plus=npl, n_exact_minus=nmi, sec=round(time.time() - tb, 2))
            blocks.append(r)
            if verbose:
                print(L1, L2, r.get("method"), "n=%d nS=%s +%s/-%s cert=%s rho in [%.10f, %.10f] num %.10f eps=%.1e %.1fs %s" % (
                    r["n"], r.get("nS"), r.get("n_plus"), r.get("n_minus"), r["certified"], r.get("rho_lower", 0),
                    r.get("rho_upper", 9), r.get("num_rho", 0), r.get("eps", 9), r["sec"], r.get("reason", "")), flush=True)
    allcert = all(b["certified"] for b in blocks)
    rho_up = max(b.get("rho_upper", 9.0) for b in blocks)
    rho_lo = max(b.get("rho_lower", 0.0) for b in blocks)
    mult = lambda L: 2 if L[0] == "k" else 1
    n_plus = sum(b.get("n_plus", 0) * mult(b["L1"]) * mult(b["L2"]) * (1 if b["L1"] == b["L2"] else 2) for b in blocks)
    n_minus = sum(b.get("n_minus", 0) * mult(b["L1"]) * mult(b["L2"]) * (1 if b["L1"] == b["L2"] else 2) for b in blocks)
    out = dict(t=t, sigma=sigma, hbar=hbar, certified=allcert, gap_lower=1 - rho_up, gap_upper=1 - rho_lo,
               num_gap=1 - max(b.get("num_rho", 0) for b in blocks), n_eig_plus1=n_plus, n_eig_minus1=n_minus,
               nblocks=len(blocks), max_eps=max(b["eps"] for b in blocks if "eps" in b),
               max_disc_radius=max(b.get("maxrad", 0) for b in blocks),
               methods=sorted(set(b.get("method", "?") for b in blocks)),
               seconds=round(time.time() - t0, 1), blocks=blocks)
    return out


if __name__ == "__main__":
    t = int(sys.argv[1]); sigma = sys.argv[2]; hbar = sys.argv[3]
    out = certify_point(t, sigma, hbar, verbose=True)
    s = {k: v for k, v in out.items() if k != "blocks"}
    print(json.dumps(s))
    if len(sys.argv) > 4:
        with open(sys.argv[4], "a") as f:
            f.write(json.dumps(out) + "\n")
