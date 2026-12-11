"""Replay the local proof, Jin's pinned verifier, and the public source access checks."""

import argparse
from datetime import UTC, datetime
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import monotonic

from r2_replay import one_cpu


HERE = Path(__file__).resolve().parent
PARTS = ("all", "local", "jin", "sources")
MATHLIB_REV = "0df444a360eaa60ab8c11dca51a86af692955474"
LEAN_REV = "819816b2e0a3bf405af45ae5c7af2491d8f5bee6"
BRIDGES = ("shiftedCost", "dilationCost", "positiveDriver", "transportedGain",
           "movingEndpoint", "suffixLoss", "leftCost")


def run(command, display, env=None):
    print("$ " + display, flush=True)
    start = monotonic()
    with subprocess.Popen(command, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, encoding="utf-8") as proc:
        lines = []
        for line in proc.stdout:
            print(line, end="", flush=True)
            lines.append(line.rstrip("\r\n"))
        status = proc.wait()
    print(f"exit={status} elapsed_s={monotonic()-start:.3f}", flush=True)
    if status:
        raise RuntimeError(f"failed: {display}")
    return lines


def lean_check():
    # An already-built mathlib checkout, either standalone or in a Lake workspace.
    mathlib = Path(os.environ["PC705_MATHLIB"]).resolve(strict=True)
    lean = os.environ.get("PC705_LEAN", "lean")
    env = dict(os.environ, ELAN_TOOLCHAIN="leanprover/lean4:v4.33.1", GIT_OPTIONAL_LOCKS="0")
    version = run([lean, "--version"], "lean --version", env)
    if not any("4.33.1" in line and LEAN_REV in line for line in version):
        raise RuntimeError("Lean: expected 4.33.1 at " + LEAN_REV)
    rev = run(["git", "-C", str(mathlib), "rev-parse", "HEAD"],
              "git -C <mathlib> rev-parse HEAD", env)
    status = run(["git", "-C", str(mathlib), "status", "--porcelain", "--untracked-files=no"],
                 "git -C <mathlib> status --porcelain --untracked-files=no", env)
    if rev != [MATHLIB_REV] or status:
        raise RuntimeError("mathlib: expected clean tracked source at " + MATHLIB_REV)
    manifest = json.loads((mathlib / "lake-manifest.json").read_text(encoding="utf-8"))
    # Lake flattens transitive dependencies into siblings when mathlib is a dependency.
    deps = mathlib.parent if mathlib.parent.name == "packages" else mathlib / manifest["packagesDir"]
    projects = [mathlib, *(deps / p["name"] for p in manifest["packages"])]
    libraries = [p / ".lake/build/lib/lean" for p in projects]
    if not libraries[0].is_dir():
        raise RuntimeError("mathlib must have prebuilt Lean libraries")
    # Some source dependencies contain tooling only. Lean resolves every actual import.
    libraries = [lib for lib in libraries if lib.is_dir()]
    env["LEAN_PATH"] = os.pathsep.join(map(str, libraries))
    lines = run([lean, "-j1", "-M1280", "r3_bridges.lean"],
                "lean -j1 -M1280 r3_bridges.lean", env)
    expected = [f"'PC705.{name}' depends on axioms: [propext, Classical.choice, Quot.sound]"
                for name in BRIDGES]
    if lines != expected:
        raise ArithmeticError("expected exactly seven standard axiom reports from Lean")
    print("PASS seven local Lean declarations and their exact axiom reports")


def worker(part):
    core = one_cpu()
    print("PC-705 clean package replay UTC", datetime.now(UTC).isoformat())
    print("section", part, "one logical CPU", core, "Python", platform.python_version(),
          "system", platform.system(), platform.release(), platform.machine())
    if part in ("all", "local", "jin"):
        import numpy
        print("NumPy", numpy.__version__)

    def python(*args):
        run([sys.executable, "-B", "-u", "-X", "utf8", *args],
            "python -B -u -X utf8 " + " ".join(args))

    if part in ("all", "sources"):
        print("\nPublic source and official access inspection")
        python("source_access.py")
    if part in ("all", "local"):
        print("\nIndependent local computations")
        python("audit_r1.py")
        python("r2_kernel.py")
        python("r2_inner.py")
        python("r3_inner.py")
        python("band_records.py")
        lean_check()
    if part in ("all", "jin"):
        print("\nKaiwen Jin's upstream calculation (pinned in-memory retrieval)")
        python("r2_replay.py", "--part", "all")
    print("PASS requested section", part)


def inputs(folder):
    return {p.name: sha256(p.read_bytes()).hexdigest() for p in sorted(folder.iterdir())
            if p.is_file() and p.suffix in (".py", ".lean", ".csv")}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--part", choices=PARTS, default="all")
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        worker(args.part)
        return
    core = one_cpu()
    start = monotonic()
    original = inputs(HERE)
    with TemporaryDirectory(dir=HERE.parent, prefix=".pc705-replay-") as name:
        stage = Path(name).resolve()
        if stage.parent != HERE.parent or any(stage.iterdir()):
            raise RuntimeError("expected a new empty directory inside the package")
        for filename, digest in original.items():
            shutil.copyfile(HERE / filename, stage / filename)
            print(f"replay input {digest}  {filename}")
        if inputs(stage) != original:
            raise RuntimeError("copy differs from package")
        env = dict(os.environ, PYTHONIOENCODING="utf-8", PYTHONDONTWRITEBYTECODE="1",
                   GIT_OPTIONAL_LOCKS="0")
        env.pop("PYTHONPATH", None)
        print(f"staged {len(original)} inputs in a fresh directory; one logical CPU {core}", flush=True)
        subprocess.run([sys.executable, "-B", "-u", "-X", "utf8", "replay.py", "--worker",
                        "--part", args.part], cwd=stage, env=env, check=True)
        if (inputs(stage) != original or inputs(HERE) != original or
                {p.name for p in stage.iterdir()} != set(original)):
            raise RuntimeError("staged inputs changed or extra files appeared")
    print(f"PASS clean replay part={args.part} inputs_unchanged={len(original)} "
          f"elapsed_s={monotonic()-start:.3f}", flush=True)


if __name__ == "__main__":
    main()
