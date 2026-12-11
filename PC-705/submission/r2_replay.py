"""Read-only, single-CPU replay of Jin's frozen AIM 322 sources and records."""

import argparse
import contextlib
import ctypes
import hashlib
import io
import json
import os
from pathlib import Path
import sys
import time
import types
from unittest.mock import patch
from urllib.request import urlopen


REV = "e4aec6e0a078b2211ce7d2594467c0128870aa30"
BASE = (f"https://raw.githubusercontent.com/yuiyuiui/AIM/{REV}/research/"
        "solutions/322-generalized-wright-global-attraction/")
MANIFEST_HASH = "a9d835a71a7aae0385f76b402cf51620c6f5c57ac9ef250075912e41a7dc88a2"
MODULES = (
    "certify_extremal_ramps", "certify_arc_profiles", "certify_trial_ratio",
    "certify_tangent_coefficients", "certify_finite_depth", "verify_aim322_certificate",
)


def one_cpu():
    for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[name] = "1"
    if os.name == "nt":
        from ctypes import wintypes
        kernel = ctypes.WinDLL("kernel32", use_last_error=True)
        handle = wintypes.HANDLE(-1)
        allowed, system = ctypes.c_size_t(), ctypes.c_size_t()
        if not kernel.GetProcessAffinityMask(handle, ctypes.byref(allowed), ctypes.byref(system)):
            raise ctypes.WinError(ctypes.get_last_error())
        # The shared review machine often has other exercises pinned to CPU 0.
        bit = (1 << 6) if allowed.value & (1 << 6) else allowed.value & -allowed.value
        if not kernel.SetProcessAffinityMask(handle, ctypes.c_size_t(bit)):
            raise ctypes.WinError(ctypes.get_last_error())
        return bit.bit_length() - 1
    cpu = min(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {cpu})
    return cpu


def peak_bytes():
    if os.name == "nt":
        from ctypes import wintypes
        class Counters(ctypes.Structure):
            _fields_ = ([("cb", wintypes.DWORD), ("page_faults", wintypes.DWORD)] +
                        [(key, ctypes.c_size_t) for key in
                         ("peak", "working", "peak_paged", "paged", "peak_nonpaged",
                          "nonpaged", "pagefile", "peak_pagefile")])
        counters = Counters()
        counters.cb = ctypes.sizeof(counters)
        ok = ctypes.WinDLL("psapi", use_last_error=True).GetProcessMemoryInfo(
            wintypes.HANDLE(-1), ctypes.byref(counters), counters.cb)
        if not ok:
            raise ctypes.WinError(ctypes.get_last_error())
        return counters.peak
    import resource
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value if sys.platform == "darwin" else 1024 * value


def fetch(name):
    with urlopen(BASE + name, timeout=45) as response:
        return response.read()


def frozen_inputs():
    manifest = fetch("SHA256SUMS.txt")
    if hashlib.sha256(manifest).hexdigest() != MANIFEST_HASH:
        raise ValueError("manifest digest")
    inputs = {}
    for line in manifest.decode("ascii").splitlines():
        digest, name = line.split()
        data = fetch(name)
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"digest mismatch for {name}")
        inputs[name] = data
    return inputs


class Output(io.StringIO):
    """Save the original JSON lines and display each as soon as it is produced."""
    def write(self, value):
        sys.__stdout__.write(value)
        sys.__stdout__.flush()
        return super().write(value)


def replay(part):
    cpu = one_cpu()
    inputs = frozen_inputs()
    import numpy
    print(f"commit={REV} manifest_sha256={MANIFEST_HASH} verified_files={len(inputs)}",
          f"python={sys.version.split()[0]} numpy={numpy.__version__} logical_cpu={cpu}", flush=True)
    # Execute the byte-identical files without extracting a second source tree.
    for name in MODULES:
        path = "code/" + name + ".py"
        module = types.ModuleType(name)
        module.__file__ = path
        sys.modules[name] = module
        exec(compile(inputs[path], path, "exec"), module.__dict__)

    def read_catalog(path):
        if path.as_posix() != "code/ARC_CERTIFICATES.json":
            raise ValueError(f"unexpected verifier file read: {path}")
        return inputs[path.as_posix()].decode("ascii")

    sys.argv = ["verify_aim322_certificate.py", "--part", part]
    started, used_cpu = time.perf_counter(), time.process_time()
    output = Output()
    with patch.object(Path, "read_text", read_catalog), contextlib.redirect_stdout(output):
        sys.modules["verify_aim322_certificate"].main()
    reference = json.loads(inputs["code/reproduction.json"])
    expected = []
    if part in ("all", "local"):
        expected.append(reference["local"])
    if part != "local":
        bands = reference["outer"]
        expected.extend(bands if part == "all" else bands[:2] if part == "outer-low" else bands[2:])
    observed = [json.loads(line) for line in output.getvalue().splitlines()]
    for row in observed:
        row.pop("wall_seconds", None)
    if observed != expected:
        raise ArithmeticError("mismatch against reproduction.json, including its local record")
    print(f"PASS part={part} matching_records={len(observed)} "
          f"wall_s={time.perf_counter()-started:.3f} cpu_s={time.process_time()-used_cpu:.3f} "
          f"peak_working_set_bytes={peak_bytes()}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--part", default="all", choices=("all", "local", "outer-low", "outer-high"))
    replay(parser.parse_args().part)
