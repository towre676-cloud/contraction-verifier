from pathlib import Path
import json, time
from checker import verify
from extract import build


def path(n, d=3):
    rows = [{str(i): 1, str(n): 1, **({str(i - 1): -1} if i else {})} for i in range(n)]
    return dict(
        degree=[d] * n,
        latent=1,
        gain=[1] * n,
        slope=[{} for _ in range(n)],
        mode="blind",
        matrix=rows + [{str(n): 1}],
    )


def specs():
    for n in [8, 32, 128, 256]:
        yield "path" + str(n), path(n)
    r = path(8, 5)
    yield "known", dict(r, mode="fixed")
    yield "no_reference", dict(r, matrix=r["matrix"][:-1])
    yield "common_gain", dict(r, gain=[3] * 8, slope=[{"0": 2}] * 8)
    yield "linear_gain", dict(path(1, 1), gain=[2], slope=[{"0": 1}])
    yield "invisible_gain", dict(path(1), gain=[2], slope=[{"0": 1}], matrix=[{"0": 1}])
    yield "mixed", dict(
        degree=[3, 5, 3],
        latent=2,
        gain=[3, 4, 3],
        slope=[{"0": 1}, {"0": 1, "1": "-1/2"}, {"1": 2}],
        mode="blind",
        matrix=[
            {"0": 1, "1": 1, "3": 1},
            {"1": 1, "2": -1, "4": 1},
            {"0": 2, "2": 1, "3": -1},
            {"3": 1, "4": -1},
            {"4": 1},
            {"1": 2, "4": 1},
            {"0": 1, "2": -1},
        ],
    )
    yield "redundant", dict(
        path(2),
        latent=2,
        slope=[{"0": "1/4", "1": "1/4"}, {}],
        matrix=[{"0": 1, "2": 1, "3": 1}, {"1": 1, "0": -1}, {"2": 1, "3": 1}],
    )


if __name__ == "__main__":
    root = Path("proofs")
    root.mkdir(exist_ok=True)
    for name, r in specs():
        t = time.perf_counter()
        c = build(r)
        print(name, verify(r, c), round(time.perf_counter() - t, 3), flush=True)
        from gzip import compress

        data = (json.dumps([r, c], separators=(",", ":")) + "\n").encode()
        if name in ("path128", "path256"):
            (root / (name + ".json.gz")).write_bytes(compress(data, mtime=0))
        else:
            (root / (name + ".json")).write_bytes(data)
