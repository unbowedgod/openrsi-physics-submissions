"""Shared helpers: exact (de)serialisation of Arb balls, problem setup."""
import json
from flint import arb


def ser(x):
    m, e = x.mid().man_exp()
    rm, re = x.rad().man_exp()
    return [str(m), str(e), str(rm), str(re)]


def de(a):
    v = arb(int(a[0])) * arb(2) ** int(a[1])
    r = arb(int(a[2])) * arb(2) ** int(a[3])
    return v + arb(0, r.upper()) if int(a[2]) != 0 else v


def setup():
    d = json.load(open('moth1_setup.json'))
    E = de(d['E'])
    centers = [([de(x) for x in c['z']], c['mid'], c['sgn']) for c in d['centers']]
    return E, centers, d
