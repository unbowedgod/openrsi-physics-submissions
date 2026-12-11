import re, json, sys
t = open(sys.argv[1]).read()
toks = re.findall(r'"([^"]*)"', t)
# find pattern: "{" then 31 numbers separated by "," then "}" "," N "}"
res = {}
i = 0
nums = []
while i < len(toks):
    if toks[i] == '{':
        j = i + 1; vec = []
        ok = True
        while j < len(toks) and toks[j] != '}':
            if toks[j] == ',': j += 1; continue
            if re.fullmatch(r'-?\d+', toks[j]): vec.append(int(toks[j])); j += 1
            else: ok = False; break
        if ok and len(vec) == 31 and j + 2 < len(toks) and toks[j+1] == ',' and re.fullmatch(r'\d+', toks[j+2]):
            res[int(toks[j+2])] = vec
            i = j + 3; continue
    i += 1
json.dump(res, open(sys.argv[2], 'w'))
print(len(res), sorted(res)[:10], '...')
