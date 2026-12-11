"""Read public metadata. Observe official file access without reading a gated payload."""

from hashlib import sha256
import json
from urllib.error import HTTPError
from urllib.request import Request, urlopen


SITE = "https://openrsi.foundation/openrsi-physics/"
DATASET = "OpenPhysics-Bench/physics-commons-tasks"
REV = "d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9"
FOLDER = "tasks/PC-000705"
FILES = (
    "environment/task/files/lean/Challenge.lean", "environment/task/task.md", "task.toml",
    "tests/README.md", "tests/run_check.py", "tests/verifier/check.py",
    "tests/verifier/lean/Challenge.lean", "tests/verifier/lean/lean-toolchain",
    "tests/verifier/problem.yaml", "tests/verifier/statement.md",
)


def request(url):
    return Request(url, headers={"User-Agent": "PC-705-local-mathematical-review/1"})


def public(url):
    with urlopen(request(url), timeout=45) as response:
        data = response.read()
        print(f"GET {response.status} {url} bytes={len(data)} sha256={sha256(data).hexdigest()}")
        return data


def main():
    public(SITE + "join.txt")
    catalogue = json.loads(public(SITE + "data/commons_founding.json"))
    row, = (p for p in catalogue["problems"] if p["id"] == "PC-000705")
    print("catalog", row["title"], row["checked"], row["status"], row["verification"], row["checker"])
    print("catalog statement UTF-8 sha256=" + sha256(row["statement"].encode()).hexdigest())
    pr = json.loads(public("https://api.github.com/repos/MColbrook/AIM/pulls/218"))
    print("PR 218 created", pr["created_at"], "state", pr["state"], "merged", pr["merged"],
          "head", pr["head"]["sha"])
    tree = json.loads(public(f"https://huggingface.co/api/datasets/{DATASET}/tree/"
                             f"{REV}/{FOLDER}?recursive=true"))
    blobs = {entry["path"]: entry["oid"] for entry in tree if entry["type"] == "file"}
    statuses = []
    for name in FILES:
        path = f"{FOLDER}/{name}"
        url = f"https://huggingface.co/datasets/{DATASET}/resolve/{REV}/{path}"
        try:
            with urlopen(request(url), timeout=45) as response:
                status, code = response.status, "public-response-closed-without-reading"
        except HTTPError as error:
            with error:
                status, code = error.code, error.headers.get("X-Error-Code")
            if status not in (401, 403):
                raise
        statuses.append(status)
        print(f"anonymous GET {status} {name} code={code} git_blob={blobs[path]}")
    print("official access statuses", statuses)
    print("Official checker not run; whole-theorem Lean verdict, milestone and score unavailable.")


if __name__ == "__main__":
    main()
