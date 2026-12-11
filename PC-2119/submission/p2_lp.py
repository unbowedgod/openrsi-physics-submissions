"""Exact LP (cddlib GMP): max g.lambda over P_2 = PPT_2 ∩ C_2, for each L_2 facet-orbit representative g.lambda <= h.
Since P_2 and the facet are Clifford-covariant, the orbit representatives suffice."""
import json
from fractions import Fraction
import cdd.gmp as cg
from p2_exact import P_rows

rows = P_rows(2)
ok = True
for r in json.load(open('facets_L2.json')):
    g, h = r['g'], r['h']
    # cdd LP: rows [b, -A] (b - A x >= 0); objective row [c0, c...] maximize c0 + c.x
    lp = cg.linprog_from_array(rows + [[0] + [int(v) for v in g[1:]]], obj_type=cg.LPObjType.MAX)
    cg.linprog_solve(lp)
    assert lp.status == cg.LPStatusType.OPTIMAL, lp.status
    val = Fraction(lp.obj_value)
    print(f"orbit size {r['orbit_size']:5d}: h = {h}, max over P_2 = {val}  {'OK' if val <= h else 'FAIL'}")
    ok &= val <= h
print('EB_2 ⊆ L_2 certified' if ok else 'not certified by P_2')
