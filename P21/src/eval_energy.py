"""Independent FP64 CPU energy of a submission dir/npz + clifford.txt.  usage: eval_energy.py mps.npz [clifford.txt]"""
import sys, time, json, numpy as np, p21

mps = sys.argv[1]; cl = sys.argv[2] if len(sys.argv) > 2 else None
gates = p21.read_gates(cl)
order, A = p21.load_mps(mps)
assert sorted(order) == list(range(p21.N))
dims = p21.bond_dims(A)
assert dims[0] == 1 and dims[-1] == 1 and all(A[k].shape[1] == 2 for k in range(p21.N))
assert all(A[k].shape[2] == A[k + 1].shape[0] for k in range(p21.N - 1))
W, wmax, nt = p21.build_mpo(p21.hamiltonian_strings(gates), order)
t = time.time()
E, nrm = p21.energy(A, W, verbose=True)
print(json.dumps({"energy": E, "norm": nrm, "max_bond_dim": max(dims), "n_gates": len(gates),
                  "max_channels": wmax, "n_terms": nt, "seconds": round(time.time() - t, 1)}))
