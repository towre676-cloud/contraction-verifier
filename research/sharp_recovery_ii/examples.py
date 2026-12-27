"""Make the public examples. Run replay.py separately."""

import json
from search import decide
from families import envelope


def case(name, f, box=None, u=None, e=None, mode="fixed", radius=0, bound=None):
    r = dict(box=box or [[-1, 1]], F=f)
    if u is not None:
        r["uncertainty"] = u
    if e is not None:
        r["noise"] = e
    q = dict(mode=mode, radius=radius) if not bound else dict(mode=mode, **bound)
    proof = decide(r, q)
    print(name, proof, flush=True)
    return [name, r, q, proof]


B = [[-1, 1]] * 2
D = [{"1,0": 1, "0,1": 1}, {"1,0": 1, "0,1": -1}]
A = [{"2,0": 1}, {"3,0": 1, "1,0": "-1/2"}, {"0,1": 1}]
C = [{"3": 1}]
U = [{"1": "1/4"}]
L = [{"1": 1}]
T = [{"0": "1/4"}]
if __name__ == "__main__":
    cases = [
        case("mixed linear", D, B),
        case("irrational crossing", A, B),
        case("rank loss", C),
        case("sharp cube", C, bound=dict(p=1, q=3, C=4)),
        case("false cube constant", C, bound=dict(p=1, q=3, C=3)),
        case("structural fold", C, u=U),
        case("fixed offset", L, u=T),
        case("blind offset", L, u=T, mode="blind"),
        case("blind upper", L, u=T, e=["1/8"], mode="blind", radius="3/8"),
        case("blind lower", L, u=T, e=["1/8"], mode="blind", radius="37/100"),
        case("mixed robust", D, B, [{"1,0": "1/4"}, {"0,1": "1/4"}]),
        case("mixed blind", D, B, [{"1,0": "1/4"}, {"0,1": "1/4"}], mode="blind"),
        case("mixed singular", [{"2,0": 1, "0,1": 1}, {"1,0": 1, "0,1": 1}], B),
        case("coupled shear", [{"1,0": 1}, {"2,0": 1, "0,3": 1}], B),
        case("stable gain", C, u=[{"3": "1/2"}]),
        case("dead gain", C, u=[{"3": 1}]),
        case("zero map", [{}]),
        case(
            "fractional test",
            [{"1,0": 1}, {"0,3": 1, "3,1": -1}, {"4,1": 1}],
            [[0, 1], ["-1/2", "1/2"]],
        ),
    ]
    box = [[0, 1], ["-1/2", "1/2"]]
    for d, k, l, p, q, b in [
        (3, 3, 4, 3, 11, 48),
        (3, 2, 5, 1, 6, 896),
        (5, 3, 5, 3, 23, 1792),
    ]:
        r = dict(box=box, F=[{"1,0": 1}, {f"0,{d}": 1, f"{k},1": -1}, {f"{l},1": 1}])
        cases.append(["cusp", r, "cusp", dict(d=d, k=k, l=l, p=p, q=q, B=b)])
    for r in [
        dict(box=[[-1, 1]], F=C, uncertainty=U),
        dict(box=[[-1, 1]], F=C, uncertainty=[{"1": "1/8"}], noise=["1/16"]),
        dict(
            box=B,
            F=[{"3,0": 1}, {"0,3": 1, "1,0": -1}],
            uncertainty=[{"1,0": "1/64"}, {}],
        ),
        dict(
            box=B,
            F=[{"3,0": 1}, {"0,3": 1, "1,0": -1}],
            uncertainty=[{"1,0": "1/40"}, {"0,1": "1/32"}],
            noise=["1/1000", "1/100"],
        ),
        dict(
            box=B,
            F=[{"3,0": 1}, {"0,3": 1, "1,0": -1}],
            uncertainty=[{}, {"0,1": 1}],
            noise=["1/512", 0],
        ),
    ]:
        cases.append(["joint", r, "joint", envelope(r)])
    from arcs import propose

    for f, box, u, C0, d in [
        (C, [[-1, 1]], [{}], 4, 3),
        (C, [[-1, 1]], [{"3": "1/2"}], 8, 3),
        (D, B, [{}, {}], 1, 1),
        ([{"2,0": 1}, {"3,0": 1}, {"0,1": 1}], B, [{}, {}, {}], 4, 3),
    ]:
        r = dict(box=box, F=f, uncertainty=u)
        q = dict(mode="fixed", p=1, q=d, C=C0)
        a = propose(r, q, d, 15000)
        if "arc" not in a:
            raise RuntimeError("sharp proof unavailable")
        cases.append(["arc", r, q, a])
    with open("evidence.json", "w") as out:
        json.dump(cases, out, indent=2)
