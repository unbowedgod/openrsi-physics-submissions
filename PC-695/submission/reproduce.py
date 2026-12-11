"""Run the three local PC-695 checkers in a clean package layout, or verify its files."""

import argparse
import hashlib
import os
from pathlib import Path
import platform
import runpy
import shutil
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone
from importlib.metadata import version


PAYLOAD = Path(__file__).resolve().parent
ROOT = PAYLOAD.parent
CHECKERS = ("check_r1.py", "check_r2.py", "r3_check.py")
MANIFEST = PAYLOAD / "SHA256SUMS"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_files():
    expected = {}
    for line in MANIFEST.read_text(encoding="ascii").splitlines():
        checksum, name = line.split("  ", 1)
        if name in expected:
            raise ValueError(f"Duplicate manifest entry {name}")
        expected[name] = checksum
    actual = {
        p.relative_to(ROOT).as_posix(): digest(p)
        for p in ROOT.rglob("*") if p.is_file() and p != MANIFEST
    }
    if actual != expected:
        changed = sorted(k for k in actual.keys() | expected.keys() if actual.get(k) != expected.get(k))
        raise ValueError("Package manifest mismatch: " + ", ".join(changed))
    print(f"PASS: {len(actual)} files match SHA256SUMS; no additional files")


def pin_cpu(cpu=None):
    import psutil

    process = psutil.Process()
    if cpu is None:
        cpu = min(process.cpu_affinity())
    process.cpu_affinity([cpu])
    if process.cpu_affinity() != [cpu]:
        raise RuntimeError("Single-CPU affinity could not be verified")
    return process


def run_worker(name, cpu):
    process = pin_cpu(cpu)
    path = PAYLOAD / name
    print(f"BEGIN submission/{name} | SHA256 {digest(path)} | CPUs {process.cpu_affinity()}")
    started = time.perf_counter()
    before = process.cpu_times()
    runpy.run_path(str(path), run_name="__main__")
    after = process.cpu_times()
    seconds = after.user + after.system - before.user - before.system
    wall = time.perf_counter() - started
    if process.cpu_affinity() != [cpu]:
        raise RuntimeError("CPU affinity changed during the checker")
    peak = getattr(process.memory_info(), "peak_wset", None)
    print(f"END {name} | wall_s {wall:.6f} | cpu_s {seconds:.6f} | peak_working_set_bytes {peak}")


def run_all():
    cpu = pin_cpu().cpu_affinity()[0]
    for setting in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[setting] = "1"
    print("PC-695 local verification | UTC", datetime.now(timezone.utc).isoformat())
    print(platform.python_implementation(), sys.version.replace("\n", " "), "|", platform.platform())
    print("Dependencies:", ", ".join(f"{p} {version(p)}" for p in ("sympy", "mpmath", "psutil")))
    print("Invocation: python -I -B submission/reproduce.py")
    print("Clean working directory initially contains only submission/ | sequential | logical CPU", cpu)
    with tempfile.TemporaryDirectory(dir=ROOT, prefix=".pc695-") as clean:
        shutil.copytree(PAYLOAD, Path(clean) / "submission")
        for name in CHECKERS:
            sys.stdout.flush()
            result = subprocess.run(
                [sys.executable, "-I", "-B", "-u", "submission/reproduce.py", "--worker", name, "--cpu", str(cpu)],
                cwd=clean,
            )
            print(f"EXIT {name} {result.returncode}", flush=True)
            result.check_returncode()
    print("PASS: three local checkers exited 0 on one logical CPU")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_mutually_exclusive_group()
    actions.add_argument("--verify", action="store_true", help="check all distributed file hashes")
    actions.add_argument("--worker", choices=CHECKERS, help=argparse.SUPPRESS)
    parser.add_argument("--cpu", type=int, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.verify:
        verify_files()
    elif args.worker:
        if args.cpu is None:
            parser.error("a worker needs a CPU")
        run_worker(args.worker, args.cpu)
    else:
        run_all()
