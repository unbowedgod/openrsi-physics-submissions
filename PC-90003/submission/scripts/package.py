"""Assemble submissions/PC-90003 from the work folder, replacing local paths by <WORK>/<HOME>,
then write SHA256SUMS. Usage: python -I package.py <work_dir> <dest_dir>"""
import sys, os, re, shutil, hashlib, glob
w, dest = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
home = os.path.expanduser('~')
def variants(p):
    out = {p, p.replace('\\', '/'), p.replace('\\', '\\\\'), p.replace('\\', '/').replace('C:/', '/c/')}
    return sorted(out, key=len, reverse=True)
def redact(text):
    for v in variants(w): text = text.replace(v, '<WORK>')
    for v in variants(home): text = text.replace(v, '<HOME>')
    return text
if os.path.exists(dest): shutil.rmtree(dest)
os.makedirs(os.path.join(dest, 'submission', 'scripts')); os.makedirs(os.path.join(dest, 'submission', 'results', 'replay'))
def put(src, rel):
    t = open(src, encoding='utf-8', errors='strict').read()
    open(os.path.join(dest, rel), 'w', encoding='utf-8', newline='\n').write(redact(t))
draft = os.path.join(w, 'submissions_draft')
put(os.path.join(draft, 'README.md'), 'README.md')
put(os.path.join(draft, 'issue_draft.md'), 'issue_draft.md')
put(os.path.join(draft, 'AUDIT-REPORT.md'), os.path.join('submission', 'AUDIT-REPORT.md'))
put(os.path.join(draft, 'check_output.txt'), 'check_output.txt')
put(os.path.join(w, 'log.md'), 'log.md')
for s in ('coverage.py', 'check_rig_consts.py', 'hept_check.py', 'crosscheck_code.py', 'search.py', 'search2.py',
          'run_search2_all.py', 'replay_driver.py', 'make_check_output.py', 'package.py'):
    put(os.path.join(w, 'scripts', s), os.path.join('submission', 'scripts', s))
for s in ('coverage_out.txt',):
    put(os.path.join(w, s), os.path.join('submission', 'results', s))
for s in ('rig_consts.txt', 'crosscheck_code.txt', 'search_seed90003.json', 'search.out', 'slsqp_main.json', 'slsqp_main.out',
          'slsqp_obt.json', 'slsqp_obt.out'):
    if os.path.exists(os.path.join(w, 'search', s)):
        put(os.path.join(w, 'search', s), os.path.join('submission', 'results', s))
for f in sorted(glob.glob(os.path.join(w, 'replay', '*.part*.log'))):
    put(f, os.path.join('submission', 'results', 'replay', os.path.basename(f)))
put(os.path.join(w, 'entry_90003.json'), os.path.join('submission', 'results', 'catalog_entry_PC-90003.json'))
# leak scan: the local user name, any Windows user-profile path, any mail address of a common provider
# (patterns are built at run time so that this file does not match itself)
pats = [os.path.basename(home), 'Users' + chr(92), 'Users' + '/'] + ['@' + d for d in ('gmail', 'outlook', 'icloud', 'yahoo')]
bad = []
for root, _, files in os.walk(dest):
    for f in files:
        t = open(os.path.join(root, f), encoding='utf-8').read()
        for pat in pats:
            if pat in t: bad.append((os.path.relpath(os.path.join(root, f), dest), pat))
print('leak scan:', bad if bad else 'clean')
lines = []
for root, _, files in os.walk(dest):
    for f in sorted(files):
        p = os.path.join(root, f); r = os.path.relpath(p, dest).replace('\\', '/')
        if r == 'SHA256SUMS': continue
        lines.append(f"{hashlib.sha256(open(p, 'rb').read()).hexdigest()}  {r}")
open(os.path.join(dest, 'SHA256SUMS'), 'w', newline='\n').write('\n'.join(sorted(lines, key=lambda s: s[66:])) + '\n')
print(len(lines), 'files hashed')
