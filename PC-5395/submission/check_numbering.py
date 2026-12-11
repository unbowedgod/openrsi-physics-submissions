#!/usr/bin/env python3
"""Check that the ray vectors in certificates.json carry the catalogue numbers used by Boege-Bolt-Studeny.
Input: the BBS notebook mathematica/doc-vectors-all.nb from https://cinet.link/data/selfadhe-lattices
(SHA-256 59f0b5090af04f70db84ae22e82d3a8e8642c485b5453d432ce4e6312e4978db when downloaded 2026-12-10).
The notebook lists {31-vector, number} pairs; vectors are in cardinality-lexicographic order of the
nonempty subsets of {1,...,5}.  Usage: python3 -I check_numbering.py doc-vectors-all.nb [certificates.json]"""
import json, re, sys
toks = re.findall(r'"([^"]*)"', open(sys.argv[1], encoding='utf-8', errors='replace').read())
cat = {}
i = 0
while i < len(toks):
    if toks[i] == '{':
        j = i + 1; vec = []; ok = True
        while j < len(toks) and toks[j] != '}':
            if toks[j] == ',':
                j += 1; continue
            if re.fullmatch(r'-?\d+', toks[j]):
                vec.append(int(toks[j])); j += 1
            else:
                ok = False; break
        if ok and len(vec) == 31 and j + 2 < len(toks) and toks[j + 1] == ',' and re.fullmatch(r'\d+', toks[j + 2]):
            cat[int(toks[j + 2])] = vec; i = j + 3; continue
    i += 1
data = json.load(open(sys.argv[2] if len(sys.argv) > 2 else 'certificates.json'))
print('catalogue entries parsed:', len(cat))
allok = True
for group in ('targets', 'other_undecided'):
    for k, e in sorted(data[group].items(), key=lambda kv: int(kv[0])):
        ok = cat.get(int(k)) == e['vector']
        allok &= ok
        print(group, k, 'matches catalogue' if ok else 'MISMATCH')
print(json.dumps({'numbering_ok': allok, 'catalogue_size': len(cat)}))
