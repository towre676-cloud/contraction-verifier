"""Existential real search with explicit nuisance coefficients."""

import z3 as z
from math import prod
from model import parse, task, rat


def encode(a):
    if z.is_rational_value(a):
        return str(a.as_fraction())
    return {"poly": [int(str(c)) for c in a.poly()], "index": a.index()}


def decide(r, q, ms=5000):
    box, f, u, eps = parse(r)
    kind = task(q)
    s = z.SolverFor("QF_NRA")
    s.set(timeout=ms)
    variables = []

    def var(lo, hi):
        v = z.Real("v" + str(len(variables)))
        variables.append(v)
        s.add(v >= z.RealVal(str(lo)), v <= z.RealVal(str(hi)))
        return v

    x, y = ([var(*b) for b in box] for _ in range(2))

    def value(p, v):
        return sum(
            (a * prod(t**i for t, i in zip(v, e) if i) for e, a in p.items()),
            z.RealVal(0),
        )

    def largest(vals):
        top = z.RealVal(0)
        for v in vals:
            av = z.If(v >= 0, v, -v)
            top = z.If(av > top, av, top)
        return top

    gaps = []
    for p, h in zip(f, u):
        a = {e: var(-h[e], h[e]) for e in sorted(h)}
        b = a if q["mode"] == "fixed" else {e: var(-h[e], h[e]) for e in sorted(h)}
        base = {e: z.RealVal(str(v)) for e, v in p.items()}
        gaps.append(value(base, x) - value(base, y) + value(a, x) - value(b, y))
    dx = largest([a - b for a, b in zip(x, y)])
    if kind == "radius":
        for d, e in zip(gaps, eps):
            s.add(d <= z.RealVal(str(2 * e)), d >= z.RealVal(str(-2 * e)))
        s.add(dx > z.RealVal(str(2 * rat(q["radius"]))))
    else:
        s.add(dx ** q["q"] > z.RealVal(str(rat(q["C"]))) * largest(gaps) ** q["p"])
    result = s.check()
    if result == z.unknown:
        return {"status": "unresolved"}
    if result == z.unsat:
        return {"status": "holds"}
    m = s.model()
    return {
        "status": "witness",
        "values": [encode(m.eval(v, model_completion=True)) for v in variables],
    }
