"""Run the three local PC-432 checkers sequentially, or verify the package manifest."""

import argparse
import hashlib
from importlib.metadata import version
from pathlib import Path
import platform
import runpy
import subprocess
import sys
from time import perf_counter


HERE = Path(__file__).resolve().parent
CHECKERS = ("verify.py", "r2_verify.py", "r3_verify.py")
MANIFEST = HERE / "SHA256SUMS"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_files():
    root = HERE.parent
    expected = {}
    for line in MANIFEST.read_text(encoding="ascii").splitlines():
        checksum, name = line.split("  ", 1)
        if name in expected:
            raise ValueError(f"Duplicate manifest entry: {name}")
        expected[name] = checksum
    actual = {p.relative_to(root).as_posix(): digest(p)
              for p in root.rglob("*") if p.is_file() and p != MANIFEST}
    if actual != expected:
        differences = sorted(k for k in actual.keys() | expected.keys()
                             if actual.get(k) != expected.get(k))
        raise SystemExit(f"Manifest mismatch: {', '.join(differences)}")
    print(f"Verified {len(actual)} files against submission/SHA256SUMS")


def pin_to_one_cpu():
    import psutil

    process = psutil.Process()
    cpu = min(process.cpu_affinity())
    process.cpu_affinity([cpu])
    if process.cpu_affinity() != [cpu]:
        raise RuntimeError("Could not bind the checker to one logical CPU")
    return process


def run_worker(script):
    process = pin_to_one_cpu()
    start = perf_counter()
    runpy.run_path(str(HERE / script), run_name="__main__")
    elapsed = perf_counter() - start
    if sys.platform == "win32":
        peak_mib = process.memory_info().peak_wset / 2**20
    else:  # Linux ru_maxrss is in KiB.
        import resource
        peak_mib = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    print(f"{script} | affinity={process.cpu_affinity()} | "
          f"peak resident MiB={peak_mib:.2f} | seconds={elapsed:.3f}", file=sys.stderr)


def run_all():
    process = pin_to_one_cpu()
    print(f"PC-432 | local checks | {platform.python_implementation()} "
          f"{platform.python_version()} | {platform.system()} {platform.machine()}")
    print(f"NumPy {version('numpy')} | psutil {version('psutil')} | "
          f"logical CPUs allowed={len(process.cpu_affinity())} | sequential workers")
    for script in CHECKERS:
        print(f"\n--- {script} | sha256={digest(HERE / script)} ---", flush=True)
        command = [sys.executable, "-I", "-B", Path(__file__).name, "--worker", script]
        result = subprocess.run(command, cwd=HERE, stdout=subprocess.PIPE)
        output = result.stdout.replace(b"\r\n", b"\n")
        sys.stdout.write(output.decode("utf-8"))
        print(f"--- exit={result.returncode} | stdout_sha256_lf="
              f"{hashlib.sha256(output).hexdigest()} ---", flush=True)
        if result.returncode:
            raise SystemExit(result.returncode)
    print("\nPASS | three local checkers | catalog verification: expert")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--verify-files", action="store_true")
    mode.add_argument("--worker", choices=CHECKERS, help=argparse.SUPPRESS)
    args = parser.parse_args()
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    if args.verify_files:
        verify_files()
    elif not __debug__:
        raise SystemExit("Run with assertions enabled.")
    elif sys.platform not in ("linux", "win32"):
        raise SystemExit("The affinity and resource wrapper supports Windows and Linux.")
    elif args.worker:
        run_worker(args.worker)
    else:
        run_all()
