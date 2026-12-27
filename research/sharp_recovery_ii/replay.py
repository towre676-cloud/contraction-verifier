"""No discovery backend is imported."""

import json
from pathlib import Path
from check import verify, sharp
from families import cusp, replay_envelope
from model import require
from copy import deepcopy


def replay(row):
    name, r, q, c = row
    if name == "arc":
        return sharp(r, q, c, 20000)
    if q == "cusp":
        return cusp(r, c)
    if q == "joint":
        return replay_envelope(r, c)
    return verify(r, q, c)


if __name__ == "__main__":
    cases = json.loads(Path(__file__).with_name("evidence.json").read_text())
    for row in cases:
        out = replay(row)
        print(row[0], out, flush=True)
        require(out != "unresolved")
    for i, path, value in [
        (1, ["values", 0, "index"], 1),
        (4, ["values", 0], "1/2"),
        (5, ["values", 2], "1/4"),
        (7, ["values", 2], "1"),
        (18, ["q"], 10),
        (19, ["B"], 1),
        (21, [0, 1], "0"),
        (22, [0, 0], "3/4"),
    ]:
        row = deepcopy(cases[i])
        a = row[-1]
        for key in path[:-1]:
            a = a[key]
        a[path[-1]] = value
        try:
            replay(row)
        except ValueError:
            continue
        raise RuntimeError("accepted mutation")
    for row in cases[-4:]:
        bad = deepcopy(row)
        bad[3]["arc"]["values"] = ["0"] * len(bad[3]["arc"]["values"])
        try:
            replay(bad)
        except ValueError:
            continue
        raise RuntimeError("accepted zero arc")
    print(len(cases), "replays and 12 rejection tests passed")
