"""Run the offline R3 checks sequentially and retain stdout, versions and results."""
import argparse
from datetime import datetime, timezone
from fractions import Fraction
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import re
import runpy
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
COMPONENTS = ["strips", "holes", "plaquette", "joint"]
CERT = ROOT / "r3_cert.lean"
TOOLCHAINS = ["leanprover/lean4:v4.33.1", "leanprover/lean4:v4.36.0"]


def prior_checks(results):
    for name in ("SHA256SUMS.txt", "r2_sha256.txt"):
        lines = (ROOT/name).read_text().splitlines()
        for line in lines:
            digest, filename = line.split(maxsplit=1)
            assert sha256((ROOT/filename).read_bytes()).hexdigest() == digest
        print("Preserved manifest", name, "entries", len(lines))
    original = json.loads((ROOT/"r2_joint_2x6.json").read_bytes())
    patch, masks, pairs = runpy.run_path(str(ROOT/"r3_joint.py"))["data"]()
    assert patch == {(x, y): c for x, y, c in original["sites"]}
    assert masks == {(x, y): c for x, y, c in original["singleton_masks"]}
    assert pairs == [(tuple(p), tuple(q), entry["values"]) for entry in original["pair_terms"]
                     for p, q in [entry["sites"]]]
    previous = json.loads((ROOT/"r2_direct_2x6.json").read_bytes())
    joint = results["joint"]
    assert joint["blocks"] == previous["blocks"]
    assert Fraction(joint["dual_lower_bound"])-1 == Fraction(previous["one_step_excess"])
    print("R2 patch, masks and pair tables match. All sixteen DFS rows match the R3 parity sums.")


def run(outdir, exact_only, compare_prior, log):
    start = time.monotonic()
    def line(*args):
        print(*args, file=log, flush=True)

    def command(argv):
        line("$", subprocess.list2cmdline(list(map(str, argv))))
        proc = subprocess.run(argv, cwd=ROOT, env=dict(os.environ, TMP=str(outdir), TEMP=str(outdir),
                              TMPDIR=str(outdir)), capture_output=True, encoding="utf-8", errors="strict")
        log.write(proc.stdout)
        if proc.stderr:
            line("[stderr]")
            log.write(proc.stderr)
        line("exit", proc.returncode)
        proc.check_returncode()
        return proc.stdout

    line("PC-657 R3 offline exact replay", datetime.now(timezone.utc).isoformat())
    line("host", platform.node(), "system", platform.platform())
    line("cwd", ROOT, "scratch", outdir)
    line("driver command", subprocess.list2cmdline([sys.executable, *sys.orig_argv[1:]]))
    line("Pure Python, no numerical library, solver process or worker pool. Lean uses -j1.")
    line("Python", sys.version, "executable", sys.executable)
    results = {}
    for component in COMPONENTS:
        script = ROOT / f"r3_{component}.py"
        line("SHA256", sha256(script.read_bytes()).hexdigest(), script.name)
        results[component] = json.loads(command([sys.executable, "-I", "-B", "-X", "utf8", str(script)]))
    rows = [list(map(int, match)) for match in re.findall(
        r"⟨(\d+), (\d+), (\d+), (\d+)⟩", CERT.read_text(encoding="utf-8"))]
    assert rows == [row[2:] for row in results["joint"]["blocks"]]
    line("The sixteen Lean row literals equal the independent block counts and observable sums.")
    if compare_prior:
        from contextlib import redirect_stdout
        with redirect_stdout(log):
            prior_checks(results)
    if not exact_only:
        declarations = re.findall(r"^#print axioms (\w+)$", CERT.read_text(encoding="utf-8"), re.M)
        line("SHA256", sha256(CERT.read_bytes()).hexdigest(), CERT.name)
        for toolchain in TOOLCHAINS:
            command(["elan", "run", toolchain, "lean", "--version"])
            out = command(["elan", "run", toolchain, "lean", "-j1", CERT.name])
            for name in declarations:
                assert out.count(f"'PC657R3.{name}'") == 1
            assert "sorryAx" not in out and "ofReduceBool" not in out
        line("Lean axioms printed for", len(declarations), "declarations on each toolchain.")
    data = (json.dumps(results, indent=2) + "\n").encode("ascii")
    (outdir/"r3_exact.json").write_bytes(data)
    line("SHA256", sha256(data).hexdigest(), "r3_exact.json")
    line("PASS", "elapsed seconds", round(time.monotonic()-start, 3))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "r3_scratch" / "replay")
    parser.add_argument("--exact-only", action="store_true", help="skip the two Lean runs")
    parser.add_argument("--compare-prior", action="store_true", help="also compare original R1/R2 inputs and receipts")
    args = parser.parse_args()
    outdir = args.output.resolve()
    outdir.mkdir(exist_ok=True, parents=True)
    with (outdir/"r3_check_output.txt").open("w", encoding="utf-8", newline="\n") as log:
        run(outdir, args.exact_only, args.compare_prior, log)
    print("PASS", outdir/"r3_check_output.txt")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Assertions are required.")
    main()
