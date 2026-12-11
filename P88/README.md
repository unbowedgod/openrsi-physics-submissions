# Problem 88 · Seven-party Klein-bottle facet obstructions

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/548

**Partial result (restricted obstructions, no facet found).** With seven parties and one purifier, a Klein-bottle facet needs at least seven hexagons or octagons under elementary exchange. The same bound holds with arbitrary block exchange when all positive faces split the terminals four against four. The finite proof excludes 320 rooted maps through five large faces and another 57 at six, using 12 and four exact integer certificates for arbitrary positive coefficient magnitudes.

With mixed face ranks allowed and no perimeter cap, an arbitrary-block Klein map requires a geometric vertex with at least three terminals on its smaller shore. The singleton/pair census finds six tori and zero Klein bottles. A separate valid inequality has twenty squares, one CMI-compatible cycle at each square and Klein topology. Its 40 conditional mutual information (CMI) normals have rank 34. Holographic monogamy raises the forced rank to 53, bounding the saturation dimension by 74. A seven-party facet needs 126. [Proof and cellulation rules](submission/proof.md) · [Explicit inequality and cycles](submission/seven_party_example.json)

The results assume distinct reduced signed terms, incidence at every nested face–vertex pair, simple disk faces, and edges identified by both faces and both endpoints. Seven large faces are necessary in the two stated cases. Existence at seven, a general facet, and a general no-go remain open. The public task asks for a facet at some party count from five through eleven. Both detailed official files returned HTTP 401, so official cycle legality, contraction encoding and benchmark performance are unverified. [Problem 88](https://openrsi.foundation/openrsi-physics/#task-frontier-hec-klein-bottle) · [Public task card](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-hec-klein-bottle)

## Replay

Run from the directory containing this README, with CPython 3.11.15 as tested. The verifier uses only the standard library and the included data. It confirms affinity to one logical CPU on Windows or Linux. Keep assertions enabled. The first command regenerates the graph list in memory and compares it with the supplied representatives. The second reconstructs the topology, signed-support orbit coverage, integer witnesses and ranks.

```text
python -I -S -B -X utf8 submission/generate_graphs.py
python -I -S -B -u -X utf8 submission/verify.py
```

The clean Windows run exited 0 in 49.793 seconds with empty stderr. Its raw stdout is 6,872 bytes, SHA-256 `919c54b113487d0e086c4f3022d71e039bb173f49478ee39a3269951e4f912eb`. Output formatting can depend on Python version and platform line endings. The last line is a **local** verdict. [Full stdout](check_output.txt) · [Run and source log](log.md) · [Package hashes](submission/manifest.json)

To verify every file hash and the package inventory from the same directory, run the following command. The manifest lists byte lengths and SHA-256 for all files except itself and SHA256SUMS.

```text
python -I -S -B -c "from pathlib import Path as P; import hashlib,json; m=P('submission/manifest.json'); h=json.loads(m.read_bytes())['files']; assert set(h)=={p.as_posix() for p in P('.').rglob('*') if p.is_file() and p!=m and p.name!='SHA256SUMS'}; assert all(P(k).stat().st_size==v['bytes'] and hashlib.sha256(P(k).read_bytes()).hexdigest()==v['sha256'] for k,v in h.items()); print('PASS',len(h),'file hashes')"
```

## Sources and credit

The torus and projective-plane families are due to Czech, Shuai, Wang and Zhang. Czech, Liu and Yu proved their facetness. Czech and Shuai explain nesting and CMI edges. Bao et al. give the graph model and contraction criterion. He, Hubeny and Rangamani supply the superbalance theorem used by the integer exclusions. Hayden, Headrick and Maloney supply holographic monogamy. [Surface families](https://arxiv.org/abs/2309.15145) · [Facetness](https://arxiv.org/html/2401.13029v4) · [Nesting](https://arxiv.org/html/2501.17222v1) · [Graph model](https://arxiv.org/pdf/1505.07839) · [Superbalance](https://arxiv.org/pdf/2002.04558) · [Monogamy](https://arxiv.org/pdf/1107.2940)

Local Round 1 supplied the square example, the first 320 maps and the 12 certificates. Round 2 supplied the balanced-face reduction and the rank-53 argument. Round 3 added the 57 maps, four certificates, mixed-rank obstruction and independent search. The benchmark team separately reported a five-party toric L2 result with score zero, five- and six-party exclusions under its rules, and a decomposable nine-party Klein example. Those results belong to the earlier benchmark run. [Public results catalog](https://openrsi.foundation/openrsi-physics/data/tasks.json)

The bundled graph rows were generated locally by degree-sequence enumeration. Brendan McKay’s catalogue provided an independent reference for their isomorphism classes. No catalogue rows, papers or gated files are redistributed. [Graph generator](submission/generate_graphs.py) · [McKay’s catalogue](https://users.cecs.anu.edu.au/~bdm/data/graphs.html) · [Issue text](ISSUE.md)
