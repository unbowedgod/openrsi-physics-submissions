"""Check the package inventory and compare the complete fresh verifier output."""

import hashlib
import subprocess
import sys
from pathlib import Path


def main():
    root = Path(__file__).resolve().parent.parent
    manifest = root / "SHA256SUMS"
    inventory = {}
    for line in manifest.read_text(encoding="ascii").splitlines():
        digest, name = line.split("  ", 1)
        if name in inventory:
            raise ValueError(f"Duplicate name in manifest: {name}")
        inventory[name] = digest
    actual = {p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file()}
    if actual != set(inventory) | {manifest.name}:
        raise ValueError(f"Package inventory differs: {sorted(actual ^ (set(inventory) | {manifest.name}))}")
    for name, expected in inventory.items():
        if hashlib.sha256((root / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"SHA-256 mismatch: {name}")
    print(f"Verified {len(inventory)} manifest entries.", flush=True)
    result = subprocess.run(
        [sys.executable, "-I", "-B", str(root / "submission" / "verify.py")],
        stdout=subprocess.PIPE, check=True,
    )
    output = result.stdout.replace(b"\r\n", b"\n")
    if output != (root / "check_output.txt").read_bytes():
        raise ValueError("Fresh output differs from check_output.txt")
    print(output.decode("ascii"), end="")
    print(f"Matched {len(output)} stdout bytes, SHA-256 {hashlib.sha256(output).hexdigest()}.")


if __name__ == "__main__":
    main()
