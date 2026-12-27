"""Shared wire format only. No solver dependencies."""

import re
from fractions import Fraction as Q
from math import prod


def require(test):
    if not test:
        raise ValueError("invalid request or evidence")


def rat(v):
    require(
        type(v) is int
        or (type(v) is str and re.fullmatch(r"-?(0|[1-9][0-9]*)(/[1-9][0-9]*)?", v))
    )
    return Q(v)


def parse(r):
    require(
        type(r) is dict
        and {"F", "box"} <= r.keys() <= {"F", "box", "noise", "uncertainty"}
    )
    require(type(r["box"]) is list and r["box"])
    box = []
    for b in r["box"]:
        require(type(b) is list and len(b) == 2)
        a, h = map(rat, b)
        require(a < h)
        box.append((a, h))

    def poly(raw):
        require(type(raw) is dict)
        p = {}
        for key, v in raw.items():
            require(
                type(key) is str
                and re.fullmatch(r"(0|[1-9][0-9]*)(,(0|[1-9][0-9]*))*", key)
            )
            e = tuple(map(int, key.split(",")))
            require(len(e) == len(box))
            if rat(v):
                p[e] = rat(v)
        return p

    require(type(r["F"]) is list and r["F"])
    f = list(map(poly, r["F"]))
    u = r.get("uncertainty", [{}] * len(f))
    n = r.get("noise", [0] * len(f))
    require(type(u) is list and type(n) is list and len(n) == len(u) == len(f))
    rad = list(map(poly, u))
    eps = list(map(rat, n))
    require(min(eps) >= 0 and all(a >= 0 for p in rad for a in p.values()))
    return box, f, rad, eps


def task(q):
    require(type(q) is dict and q.get("mode") in ("fixed", "blind"))
    if q.keys() == {"mode", "radius"}:
        require(rat(q["radius"]) >= 0)
        return "radius"
    require(
        q.keys() == {"mode", "p", "q", "C"}
        and all(type(q[k]) is int and q[k] > 0 for k in ("p", "q"))
        and rat(q["C"]) > 0
    )
    return "bound"
