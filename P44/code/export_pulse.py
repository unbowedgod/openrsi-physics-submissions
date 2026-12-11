"""Export equal-segment phase pulse to the checker's integer format {"scale": S, "segments": [[dt, x, y], ...]}
(Omega = (x + i y)/S with x^2+y^2 <= S^2, dt/S per segment), the format of the public #90/#153/#234 submissions.
usage: export_pulse.py pulse.json T_num T_den out.json   (scale = M * T_den * 10^k <= 1e18, so dt is an exact integer)"""
import sys, json, math
from fractions import Fraction
d = json.load(open(sys.argv[1])); M = len(d['phi']); Tn, Td = int(sys.argv[2]), int(sys.argv[3])
S = M*Td
while S*10 <= 10**18: S *= 10
assert S <= 10**18
dt = Fraction(Tn, Td)/M*S; assert dt.denominator == 1
segs = []
for ph in d['phi']:
    x, y = round(S*math.cos(ph)), round(S*math.sin(ph))
    while x*x + y*y > S*S:
        if abs(x) >= abs(y): x -= 1 if x > 0 else -1
        else: y -= 1 if y > 0 else -1
    segs.append([int(dt), x, y])
json.dump({'scale': S, 'segments': segs}, open(sys.argv[4], 'w'), separators=(',', ':'))
print('M', M, 'scale', S, 'T =', Fraction(int(dt)*M, S), float(Fraction(int(dt)*M, S)))
