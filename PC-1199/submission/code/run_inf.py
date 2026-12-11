"""Certify Delta(t; sigma, hbar) >= lower for ALL sigma >= sigma0 and ALL hbar (and Delta at sigma = infinity).
usage: python run_inf.py t[,t2,...] sigma0 [out.jsonl] [clus_rad_max]
clus_rad_max (default 1e-3) caps the radius of the discs around +-1; any value < 1 is rigorous because
the clusters must in addition be disjoint from every other disc (see kim_inf.py)."""
import sys, json, time
import numpy as np
from kim_cert import chain_data, sector_bases, W_full, sector_W
from exact_ops import exact_operators
from run_point import exact_counts
from kim_inf import certify_block_inf


def certify_inf(t, sigma0, verbose=False, clus_rad_max=1e-3):
    t0 = time.time()
    cd = chain_data(t)
    labels, B = sector_bases(t, cd)
    ops, log = exact_operators(t, cd)
    Wm, Wr = W_full(t, "0", cd)          # hbar drops out on K; the hbar-dependence elsewhere is bounded
    WL = {L: sector_W(Wm, Wr, B[L][0], B[L][1]) for L in labels}
    del Wm, Wr
    blocks = []
    for i, L1 in enumerate(labels):
        for L2 in labels[i:]:
            V1, V2 = B[L1][0], B[L2][0]
            npl, nmi = exact_counts(V1, V2 if L2 != L1 else V1, ops)
            tb = time.time()
            r = certify_block_inf(WL[L1][0], WL[L1][1], WL[L2][0], WL[L2][1], B[L1][2], B[L2][2], sigma0, npl, nmi,
                                  clus_rad_max=clus_rad_max)
            r.update(L1=list(L1), L2=list(L2), n_exact_plus=npl, n_exact_minus=nmi, sec=round(time.time() - tb, 2))
            blocks.append(r)
            if verbose:
                print(L1, L2, "n=%d nK=%d +%s/-%s cert=%s rho in [%.10f, %.10f] num_inf %.10f eps=%.1e radPerp=%.1e %.1fs" % (
                    r.get("n", 0), r["nK"], r.get("n_plus"), r.get("n_minus"), r["certified"], r.get("rho_lower", 0),
                    r.get("rho_upper", 9), r.get("num_rho_inf", 0), r.get("eps", 9), r.get("radPerp", 9), r["sec"]), flush=True)
    mult = lambda L: 2 if L[0] == "k" else 1
    cnt = lambda key: sum(b.get(key, 0) * mult(b["L1"]) * mult(b["L2"]) * (1 if b["L1"] == b["L2"] else 2) for b in blocks)
    out = dict(t=t, sigma0=sigma0, clus_rad_max=clus_rad_max, certified=all(b["certified"] for b in blocks),
               gap_lower=1 - max(b.get("rho_upper", 9.0) for b in blocks),
               gap_upper=1 - max(b.get("rho_lower", 0.0) for b in blocks),
               num_gap_inf=1 - max(b.get("num_rho_inf", 0.0) for b in blocks),
               n_eig_plus1=cnt("n_plus"), n_eig_minus1=cnt("n_minus"), nblocks=len(blocks),
               max_eps=max(b.get("eps", 9) for b in blocks), max_radPerp=max(b.get("radPerp", 9) for b in blocks),
               exact_log=log, seconds=round(time.time() - t0, 1), blocks=blocks)
    return out


if __name__ == "__main__":
    s0 = sys.argv[2]
    crm = float(sys.argv[4]) if len(sys.argv) > 4 else 1e-3
    for t in map(int, sys.argv[1].split(",")):
        out = certify_inf(t, s0, verbose=True, clus_rad_max=crm)
        print(json.dumps({k: v for k, v in out.items() if k not in ("blocks", "exact_log")}), flush=True)
        if len(sys.argv) > 3 and sys.argv[3] != "-":
            with open(sys.argv[3], "a") as f:
                f.write(json.dumps(out) + "\n")
