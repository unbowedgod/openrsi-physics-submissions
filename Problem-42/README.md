# Problem 42 | Gluon squared matrix elements

| Submitted circuit | Gluons | Real scalar operations | Inputs |
|---|---:|---:|---|
| [n5.slp](submission/n5.slp) | 5 | 85 | Four-momenta |
| [n6.slp](submission/n6.slp) | 6 | 2,944 | Four-momenta |

Both circuits compute the SU(3) colour- and helicity-summed tree-level squared matrix element. The inputs use outgoing signed momenta, leg numbering from 1, and components in energy, x, y, z order. The six-gluon circuit uses momentum conservation to omit leg 5. Its rational coordinates can be singular on exactly planar events.

## Reproduce the comparison

From this directory, clone the reference programs outside the repository and run the Python standard-library verifier.

```sh
git clone https://gist.github.com/7e38a2bf468f7401f167464fd2f8639e.git ../../issue12-reference
git -C ../../issue12-reference checkout 62fdaeeb2ad645a8655c665376d985310e56119e
python submission/verify_crosscheck.py ../../issue12-reference
```

The verifier constructs each event from rational Weyl spinors, checks the mass shell and momentum conservation exactly, and evaluates both circuits using rational arithmetic. The six-gluon reference reads the same spinors used to construct the signed momenta. The 20 ratios per multiplicity equal one exactly. Text digests in the [receipt](check_output.txt) use LF line endings.
