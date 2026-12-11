"""Assemble the submission folder from the work folder, redact local paths, build check_output.txt, write SHA256SUMS.
usage: python package.py WORK_DIR OUT_DIR
README.md and issue_draft.md are written by hand into OUT_DIR (kept if present); submission/REPORT.md is copied from
WORK_DIR/REPORT.md."""
import sys, os, re, shutil, hashlib, subprocess

work, out = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
sub = os.path.join(out, "submission")
for d in ("code", "results", "data"):
    os.makedirs(os.path.join(sub, d), exist_ok=True)

CODE = ["kim_cert.py", "exact_ops.py", "run_point.py", "run_grid.py", "kim_inf.py", "run_inf.py", "check_full.py",
        "num_gap.py", "r2_compare.py", "r2_inf.py", "check_duality.py", "rank_margin.py", "summarize.py",
        "summarize_inf.py", "make_check_output.py", "package.py"]
RESULTS = ["tables.md", "gaps_certified.csv", "strong_disorder.md", "gaps_strong_disorder.csv"]
DATA = ["cert_le8_w0.jsonl", "cert_le8_w1.jsonl", "cert_le8_w2.jsonl", "cert_t9_w0.jsonl", "cert_t9b_w0.jsonl",
        "cert_t9c_w0.jsonl", "cert_inf.jsonl", "cert_inf_s3.jsonl", "r2_w0.jsonl", "r2_inf.jsonl", "r2_inf_s3.jsonl",
        "tasks_le8.txt", "tasks_t9.txt", "tasks_t9b.txt", "tasks_t9c.txt", "check_duality.out", "rank_margin.out"]
R3DATA = ["cert_r3_w0.jsonl", "cert_r3_inf.jsonl", "tasks_r3.txt"]

PAT = [(re.compile(r"[A-Za-z]:[\\/]+Users[\\/]+[^\\/\s]+[\\/]+[^\s\"'`)]*"), "<LOCAL>"),
       (re.compile(r"/[a-z]/Users/[^/\s]+/[^\s\"'`)]*"), "<LOCAL>"),
       (re.compile(r"%USERPROFILE%[^\s\"'`)]*"), "<LOCAL>")]


def copy_text(src, dst):
    s = open(src, encoding="utf-8").read()
    for p, r in PAT:
        s = p.sub(r, s)
    with open(dst, "w", encoding="utf-8", newline="\n") as f:
        f.write(s.replace("\r\n", "\n"))


for f in CODE:
    copy_text(os.path.join(work, "code", f), os.path.join(sub, "code", f))
for f in RESULTS:
    copy_text(os.path.join(work, "results", f), os.path.join(sub, "results", f))
for f in DATA:
    p = os.path.join(work, "runs", f)
    if os.path.exists(p):
        copy_text(p, os.path.join(sub, "data", f))
for f in R3DATA:
    copy_text(os.path.join(work, "r3", "runs", f), os.path.join(sub, "data", f))
copy_text(os.path.join(work, "REPORT.md"), os.path.join(sub, "REPORT.md"))
copy_text(os.path.join(work, "log.md"), os.path.join(out, "log.md"))

res = subprocess.run([sys.executable, os.path.join(sub, "code", "make_check_output.py"), os.path.join(sub, "data")],
                     capture_output=True, text=True, check=True)
with open(os.path.join(out, "check_output.txt"), "w", encoding="utf-8", newline="\n") as f:
    f.write(res.stdout)

bad = []
for root, _, files in os.walk(out):
    for fn in files:
        p = os.path.join(root, fn)
        if fn == "SHA256SUMS":
            continue
        txt = open(p, encoding="utf-8", errors="replace").read()
        for w in filter(None, os.environ.get("PKG_PRIVATE_WORDS", "").split(",")):  # local private words, not shipped
            if w.lower() in txt.lower():
                bad.append((os.path.relpath(p, out), w))
        for rx in (r"[A-Za-z]:[\\/]+Users", r"/[a-z]/Users/"):
            if re.search(rx, txt):
                bad.append((os.path.relpath(p, out), rx))
print("private-string hits:", bad)

lines = []
for root, _, files in os.walk(out):
    for fn in files:
        p = os.path.join(root, fn)
        rel = os.path.relpath(p, out).replace(os.sep, "/")
        if rel == "SHA256SUMS":
            continue
        lines.append("%s  %s" % (hashlib.sha256(open(p, "rb").read()).hexdigest(), rel))
with open(os.path.join(out, "SHA256SUMS"), "w", encoding="utf-8", newline="\n") as f:
    f.write("\n".join(sorted(lines, key=lambda l: l.split("  ", 1)[1])) + "\n")
print("files hashed:", len(lines))
