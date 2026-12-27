from cusp import discover
from pathlib import Path
import json

for d, k, l, a, b, h, e in [
    (3, 3, 4, 1, 2, 3, 5),
    (5, 3, 5, 2, 1, 2, 3),
    (7, 4, 9, 7, 5, 1, 2),
]:
    r = dict(
        box=[[0, 1], ["-1/2", "1/2"]],
        states=2,
        mode="fixed",
        F=[{f"{l},1": e}, {f"0,{d}": b, f"{k},1": -h}, {"1,0": a}],
    )
    c = discover(r)
    print(c)
    Path("proofs/cusp" + str(d) + ".json").write_text(json.dumps([r, c]))
