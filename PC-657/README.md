# PC-657 · Five-color spatial mixing

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/563

**Partial result.** A two-column transfer bound of $5/9$ lets us compare fixed and free ends of a long two-row block. Using Platnick and Randall’s free-end Lemma 3.1, the fully surrounded $2\times 2^{25}$ block has weighted contraction margin at least $13777217054/48828125$. The written argument deduces exponential weak spatial mixing on every finite induced square-lattice region and uniqueness of the infinite-volume Gibbs measure. [Proof and sources](submission/proof.md) · [Platnick–Randall, Lemma 3.1](https://arxiv.org/html/2611.35288v1#S3.SS1)

Strong spatial mixing is obtained for two restricted families. One has bounded strip width. The other has at most $m$ missing sites strictly nearer to the target than the exterior defect. The latter uses WSM and, for incompatible common pins, a local reweighting under the crossing-edge convention. The constants depend on the width or on $m$. Unrestricted defect-distance SSM remains open. [Public problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-657)

The exact worst one-pin plaquette transport is $13/16$. A specified pair at Hamming distance one on a $31\times31$ square has unconditional one-step $W_1>1+1/720000$ for the uniformly translated, clipped $2\times6$ heat bath. The proof gives the initial patch, observable and sixteen block sums. [Finite calculations](submission/proof.md) · [Numerical results](check_output.txt)

## Reproduce the local checks

Start in the directory containing this README. The six source files are byte-for-byte copies of the Round 3 core. Install CPython 3.10 or later and make the two Lean toolchains below available through elan. The shipped checks use only the Python standard library and Lean’s bundled libraries. The recorded run used CPython 3.11.15. With both Lean toolchains installed the replay runs offline.

```text
elan toolchain install leanprover/lean4:v4.33.1
elan toolchain install leanprover/lean4:v4.36.0
```

This PowerShell block pins the parent and its children to one available logical CPU, checks the inherited affinity, runs the four exact computations and both Lean versions serially, and validates the deterministic JSON. Use a fresh checkout or an empty output directory named `.verify`. The two generated files there are the replay transcript and `r3_exact.json`.

```powershell
$ErrorActionPreference = 'Stop'
$process = Get-Process -Id $PID
$originalMask = $process.ProcessorAffinity.ToInt64()
$oneCpu = $originalMask -band (-$originalMask)
try {
    $process.ProcessorAffinity = [IntPtr]$oneCpu
    if ((Get-Process -Id $PID).ProcessorAffinity.ToInt64() -ne $oneCpu) { throw 'Affinity setup failed' }
    python -I -B -c "import ctypes; k=ctypes.windll.kernel32; m=ctypes.c_size_t(); s=ctypes.c_size_t(); assert k.GetProcessAffinityMask(ctypes.c_void_p(-1),ctypes.byref(m),ctypes.byref(s)); assert m.value.bit_count()==1; print('Child process affinity mask',hex(m.value))"
    if ($LASTEXITCODE -ne 0) { throw 'Child affinity check failed' }
    python -I -B -X utf8 submission/r3_replay.py --output .verify
    if ($LASTEXITCODE -ne 0) { throw 'Replay failed' }
    $digest = (Get-FileHash -Algorithm SHA256 -LiteralPath '.verify/r3_exact.json').Hash.ToLowerInvariant()
    if ($digest -ne 'feab890ee098323bbb7561798ed6cb8b205791849959e2d282999be2e94039b7') { throw 'Exact JSON hash mismatch' }
    Write-Output "Exact JSON SHA-256 $digest"
} finally {
    $process.ProcessorAffinity = [IntPtr]$originalMask
}
```

On Linux choose a permitted CPU shown by `taskset -pc $$`. For example, when CPU 0 is permitted, run the following in a fresh checkout.

```sh
taskset -c 0 python3 -I -B -X utf8 submission/r3_replay.py --output .verify
printf '%s  %s\n' feab890ee098323bbb7561798ed6cb8b205791849959e2d282999be2e94039b7 .verify/r3_exact.json | sha256sum -c -
```

The driver checks the sixteen Python rows against Lean’s literals and runs `lean -j1 r3_cert.lean` under 4.33.1 and 4.36.0. Each kernel prints the axioms for all ten declarations. The full command transcript and package file hashes are in the receipt. The mathematical arguments about coupling and limits require review in [the proof](submission/proof.md). [Local check output](check_output.txt)

To check the bytes of the eight source, proof and log files against the receipt, run this from the same directory in PowerShell. The receipt also lists README.md and issue_draft.md as they were at the recorded run. Both were reworded afterwards for posting, so they are skipped here.

```powershell
$hashRows = @(Select-String -LiteralPath check_output.txt -Pattern '^([a-f0-9]{64})  (.+)$' | Where-Object { $_.Matches[0].Groups[2].Value -notin @('README.md','issue_draft.md') })
if ($hashRows.Count -ne 8) { throw 'Incomplete package manifest' }
foreach ($row in $hashRows) {
    $groups = $row.Matches[0].Groups
    if ((Get-FileHash -Algorithm SHA256 -LiteralPath $groups[2].Value).Hash -ne $groups[1].Value) {
        throw "Hash mismatch for $($groups[2].Value)"
    }
}
```

The catalog assigns a Lean verifier. At the public task revision, requests for the official statement, checker and challenge files returned HTTP 401. Their contents, exact submission format and official verdict are unavailable. This package supplies a local partial result for review. The work log records the prior ancillary replay and sources, including Denis Titov’s earlier literature report. [Catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) · [Work log](log.md) · [Issue text](ISSUE.md)
