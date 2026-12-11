"""Compare R1 (arb, analytic, alpha = sqrt(pi)) with R2 (mpmath, finite differences, alpha = 1.2; D(k)/2 with alpha = 1)."""
import json, glob
import mpmath as mp
mp.mp.dps = 40
r1 = json.load(open('r1_result.json'))['reps']
r2 = {}
for f in sorted(glob.glob('r2_result_*.json')):
    r2.update(json.load(open(f)))
worst = 0.0
for long, d1 in r1.items():
    short = long.split()[0]
    d2 = r2[short]
    H1 = [[mp.mpf(x) for x in row] for row in d1['H_str']]; H2 = [[mp.mpf(x) for x in row] for row in d2['H']]
    dH = max(abs(H1[i][j] - H2[i][j]) for i in range(8) for j in range(8))
    Dh = [[mp.mpf(x) for x in row] for row in d2['D_half']]
    dD = max(abs(H1[5 + i][5 + j] - Dh[i][j]) for i in range(3) for j in range(3))
    dE = abs(float(d1['E_BCC'].split('+/-')[0].strip('[ ')) - float(d2['E0']))
    dH = float(dH); dD = float(dD); worst = max(worst, dH, dD)
    print(f"{short}: max|H_R1 - H_R2(FD)| = {dH:.2e}   max|H_uu,R1 - D(k0)/2| = {dD:.2e}   |E_R1 - E_R2| = {dE:.1e}   R2 eig = {', '.join(e[:12] for e in d2['eig'])}")
print(f"worst entry difference over all 7 representations: {worst:.2e}")
