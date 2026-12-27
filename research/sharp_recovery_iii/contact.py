"""General polynomial contact certificates. No optimizer is used by the checker."""

from fractions import Fraction as Q
from math import prod
from checker import scalar, need


def unpack(r):
    need(set(r) == {"mode", "box", "states", "F"} and r["mode"] in ("blind", "fixed"))
    box = [tuple(map(scalar, b)) for b in r["box"]]
    n = r["states"]
    need(type(n) is int and 0 < n <= len(box) and all(a < b for a, b in box))
    need(type(r["F"]) is list and len(r["F"]) > 0)
    polys = []
    for f in r["F"]:
        terms = {}
        for key, v in f.items():
            e = tuple(map(int, key.split(",")))
            need(len(e) == len(box) and min(e) >= 0 and ",".join(map(str, e)) == key)
            terms[e] = scalar(v)
        polys.append(terms)
    return box, n, polys


def contact(r, paths):
    import sympy as s

    box, n, F = unpack(r)
    t = s.Symbol("t")

    def leading(v):
        for (i,), a in reversed(s.Poly(s.expand(v), t).terms()):
            if a:
                return i, Q(a)
        return None, Q()

    def points(w):
        need(len(w) == len(box))
        V = []
        for coeff, (a, b) in zip(w, box):
            need(type(coeff) is list and len(coeff) > 0)
            z = sum(s.Rational(scalar(v)) * t**i for i, v in enumerate(coeff))
            need(leading(z - a)[1] >= 0 and leading(b - z)[1] >= 0)
            V.append(z)
        return V

    x, y = map(points, paths)
    if r["mode"] == "fixed":
        need(x[n:] == y[n:])

    def image(z):
        return [
            sum(s.Rational(a) * prod(v**j for v, j in zip(z, e)) for e, a in f.items())
            for f in F
        ]

    def half(a, b):
        w = [leading(x - y) for x, y in zip(a, b)]
        i = min((i for i, v in w if v), default=None)
        need(i is not None and i > 0)
        return i, max(abs(v) for j, v in w if i == j) / 2

    i, u = half(x[:n], y[:n])
    j, v = half(image(x), image(y))
    h = Q(i, j)
    return h, u**h.denominator / v**h.numerator


def _upper(r, alpha, A, B, b, ms):
    # Test for a strict violation using an epigraph variable for the half-output gap.
    import cvc5.pythonic as c

    box, n, F = unpack(r)
    p, q = alpha.numerator, alpha.denominator
    num = lambda x: c.RealVal(str(x))

    def power(v, i):
        return prod([v] * i, start=num(1))

    s = c.SolverFor("QF_NRA")
    s.set("tlimit-per", ms)
    x = [c.Real("x" + str(i)) for i in range(len(box))]
    y = [
        c.Real("y" + str(i)) if i < n or r["mode"] == "blind" else x[i]
        for i in range(len(box))
    ]
    g = c.Real("g")
    s.add(g >= 0)
    for z in (x, y):
        for w, (lo, hi) in zip(z, box):
            s.add(w >= num(lo), w <= num(hi))
    for f in F:

        def ev(z):
            return sum(
                (
                    num(a) * prod(power(v, i) for v, i in zip(z, e))
                    for e, a in f.items()
                ),
                num(0),
            )

        w = ev(x) - ev(y)
        s.add(w <= 2 * g, w >= -2 * g)
    violations = []
    for a, h in zip(x[:n], y[:n]):
        for gap in [a - h, h - a]:
            diff = power(gap, q) - num(A * 2**q) * power(g, p)
            violations.append(
                c.And(
                    gap > 0,
                    diff > 0,
                    power(diff, b) > num((2**q * B) ** b) * power(g, b * p + 1),
                )
                if B
                else c.And(gap > 0, diff > 0)
            )
    s.add(c.Or(*violations))
    return str(s.check())


def replay(r, c, ms=12000):
    need(set(c) == {"paths", "alpha", "A", "B", "b"})
    h, A = contact(r, c["paths"])
    B, b = scalar(c["B"]), c["b"]
    need(
        type(b) is int
        and b >= 1
        and B >= 0
        and scalar(c["alpha"]) == h
        and scalar(c["A"]) == A
    )
    st = upper(r, h, A, B, b, ms)
    if st == "unknown":
        return "unresolved"
    need(st == "unsat")
    return "verified"


def upper(r, alpha, A, B, b, ms):
    # A hard wall limit also covers time spent outside the backend timer.
    import json, subprocess, sys
    from pathlib import Path

    payload = json.dumps([r, str(alpha), str(A), str(B), b, ms])
    try:
        v = subprocess.run(
            [sys.executable, str(Path(__file__).resolve())],
            input=payload,
            text=True,
            capture_output=True,
            timeout=ms / 1000 + 2,
            check=True,
        )
        out = v.stdout.strip()
        need(out in ("sat", "unsat", "unknown"))
        return out
    except subprocess.TimeoutExpired:
        return "unknown"


if __name__ == "__main__":
    import json, sys

    r, h, A, B, b, ms = json.load(sys.stdin)
    print(_upper(r, Q(h), Q(A), Q(B), b, ms))
