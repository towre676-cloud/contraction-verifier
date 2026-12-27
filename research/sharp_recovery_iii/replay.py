"""From the extracted directory run python replay.py and python formal.py."""

from pathlib import Path
import json, os
from copy import deepcopy
from checker import verify, need
from contact import replay
from cusp import verify_cusp
from scalar import extract
from emit import generate

os.chdir(Path(__file__).resolve().parent)
files = sorted(Path("proofs").glob("*.json*"))
need(len(files) == 18)
for f in files:
    import gzip

    r, c = json.loads(
        gzip.decompress(f.read_bytes()) if f.suffix == ".gz" else f.read_text()
    )
    changed = deepcopy(c)
    if f.stem.startswith("contact"):
        fn = replay
        changed["A"] = "0"
    elif f.stem.startswith("cusp"):
        fn = verify_cusp
        changed["scale"] = "0"
    else:
        fn = verify
        if c["kind"] == "collision":
            changed["states"][1] = changed["states"][0]
        else:
            changed["proofs"][0][1] = {}
    a = fn(r, c)
    need(a != "unresolved")
    print(f.stem, a)
    try:
        fn(r, changed)
    except ValueError:
        continue
    raise RuntimeError("accepted altered proof " + str(f))
tests = [
    ([0, 0, 0, 1, 0, "-1/4"], -1, 1, 3, "1"),
    ([0, 0, 0, 0, 1], 0, 1, 4, "1/8"),
    ([0, 3, 0, -4, 0, "12/5"], -1, 1, 3, "1/8"),
    ([0, 2, 0, -1, 0, 1], -1, 1, 1, "20/31"),
    ([0, 0, 0, -2], -1, 1, 3, "1/2"),
    ([0, 0, 1], -1, 1, None, None),
]
for f, a, b, k, v in tests:
    answer = extract(f, a, b)
    need(answer.get("degree") == k and answer.get("constant_power") == v)
    need(answer["status"] == ("sharp" if k else "collision"))
need(generate() == Path("Supports.v").read_text())
print("18 public records replayed, 18 mutations rejected, 6 scalar regressions passed")
