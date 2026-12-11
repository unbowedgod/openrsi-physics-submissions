"""Run the three PC-430 certificates sequentially, with one logical CPU."""

import os
from pathlib import Path
import platform
import subprocess
import sys

import mpmath
import psutil
import sympy


def main():
    process = psutil.Process()
    cpu = min(process.cpu_affinity())
    process.cpu_affinity([cpu])
    if process.cpu_affinity() != [cpu]:
        raise RuntimeError("Could not restrict the replay to a single CPU")
    thread_limits = (
        "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
    )
    env = {**os.environ, **dict.fromkeys(thread_limits, "1")}
    print(f"CPython {platform.python_version()} | SymPy {sympy.__version__} | "
          f"mpmath {mpmath.__version__} | psutil {psutil.__version__}", flush=True)
    print("One logical CPU | sequential isolated Python processes", flush=True)
    directory = Path(__file__).resolve().parent
    for name in ("verify.py", "r2_replay.py", "r3_verify.py"):
        print(f"\n--- {name} ---", flush=True)
        subprocess.run([sys.executable, "-I", "-B", name], cwd=directory,
                       env=env, check=True)
    print("PASS PC-430 local package replay", flush=True)


if __name__ == "__main__":
    main()
