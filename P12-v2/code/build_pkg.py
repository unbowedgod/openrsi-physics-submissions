"""Assemble submissions/P12: copy witnesses + code, run all checks into check_output.txt, write SHA256SUMS.
usage: build_pkg.py <witness.json> [<witness.json> ...]   (README.md, issue_draft.md written separately)"""
import sys, os, shutil, subprocess, hashlib, json
HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.dirname(HERE)
PKG = os.path.join(os.path.dirname(os.path.dirname(WORK)), "submissions", os.environ.get("P12_PKG", "P12"))
PY = sys.executable
os.makedirs(os.path.join(PKG, "submission"), exist_ok=True)
os.makedirs(os.path.join(PKG, "code"), exist_ok=True)
for f in ["symcap.py", "symopt.py", "symfast.py", "combkern.py", "opt_comb.py", "cert.py", "brute_check.py",
          "r2_jsum.py", "epi_check.py", "mkwit.py", "to_zbasis.py", "bos.py", "bos_opt.py", "build_pkg.py"]:
    shutil.copy(os.path.join(HERE, f), os.path.join(PKG, "code", f))
shutil.copy(os.path.join(WORK, "log.md"), os.path.join(PKG, "log.md"))
env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
out = []
def run(args, title):
    r = subprocess.run([PY] + args, cwd=os.path.join(PKG, "code"), capture_output=True, text=True, env=env)
    out.append(f"===== {title}\n$ python {' '.join(args)}\n{r.stdout}{r.stderr}")
    print(title, "exit", r.returncode, flush=True)
for w in sys.argv[1:]:
    name = os.path.basename(w)
    dst = os.path.join(PKG, "submission", name)
    shutil.copy(w, dst)
    run(["-I", "cert.py", os.path.join("..", "submission", name)], f"cert.py (rigorous certificate) {name}")
    z = name.replace(".json", "_zbasis.json")
    run(["to_zbasis.py", os.path.join("..", "submission", name), os.path.join("..", "submission", z)], f"Z-basis export {name}")
    run(["epi_check.py", os.path.join("..", "submission", z)], f"float re-evaluation of Z-basis export {z}")
run(["brute_check.py"], "brute-force 2^M check of the sector formula")
run(["r2_jsum.py"], "R2 exact-rational closed-form kernel vs recursion kernel")
# third-party reference files are fetched for the check and NOT redistributed (removed afterwards)
REF = os.path.join(PKG, "reference"); os.makedirs(REF, exist_ok=True)
for f in ["xz-n40.json", "two-pauli-n40.json"]:
    shutil.copy(os.path.join(WORK, "ext", "epi", "mathematics", "quantum-capacity", f), os.path.join(REF, f))
run(["epi_check.py", os.path.join("..", "reference", "xz-n40.json")], "evaluation of published Epi BB84 n=40 record state")
run(["epi_check.py", os.path.join("..", "reference", "two-pauli-n40.json")], "evaluation of published Epi two-Pauli n=40 record state")
shutil.rmtree(REF)
open(os.path.join(PKG, "check_output.txt"), "w", encoding="utf-8").write("\n".join(out))
sums = []
for root, _, files in os.walk(PKG):
    for f in sorted(files):
        p = os.path.join(root, f); rel = os.path.relpath(p, PKG).replace("\\", "/")
        if rel == "SHA256SUMS" or "__pycache__" in rel: continue
        sums.append(f"{hashlib.sha256(open(p,'rb').read()).hexdigest()}  {rel}")
open(os.path.join(PKG, "SHA256SUMS"), "w").write("\n".join(sorted(sums, key=lambda s: s.split('  ')[1])) + "\n")
print("package:", PKG)
