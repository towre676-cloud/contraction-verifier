"""Replay without importing the search module or Z3."""

from model import parse, rat, task, require
from math import prod


def reader(vals):
    import sympy as S

    def read(lo, hi):
        a = next(vals)
        if type(a) is dict:
            require(
                a.keys() == {"poly", "index"}
                and type(a["poly"]) is list
                and all(type(i) is int for i in a["poly"])
                and a["poly"][-1] != 0
                and type(a["index"]) is int
                and a["index"] > 0
            )
            T = S.Symbol("T")
            p = S.Poly.from_list(a["poly"][::-1], T)
            v = S.CRootOf(p, a["index"] - 1)
            require(v.is_real is True)
        else:
            v = S.Rational(rat(a))
        if lo is not None:
            require(not positive(lo - v) and not positive(v - hi))
        return v

    return read


def witness(r, q, values):
    import sympy as S

    box, F, U, E = parse(r)
    kind = task(q)
    require(type(values) is list)
    vals = iter(values)
    read = reader(vals)
    x = [read(*b) for b in box]
    y = [read(*b) for b in box]
    gaps = []
    for f, u in zip(F, U):

        def draw():
            return {e: read(-d, d) for e, d in sorted(u.items())}

        a = draw()
        b = a if q["mode"] == "fixed" else draw()

        def obs(v, c):
            return sum(
                (S.Rational(f.get(e, 0)) + c.get(e, 0))
                * prod(t**i for t, i in zip(v, e))
                for e in f.keys() | c.keys()
            )

        gaps.append(S.Abs(obs(x, a) - obs(y, b)))
    require(
        next(vals, None) is None
        and len(values)
        == 2 * len(box) + (1 if q["mode"] == "fixed" else 2) * sum(map(len, U))
    )
    ds = [abs(a - b) for a, b in zip(x, y)]
    if kind == "radius":
        require(any(positive(t - 2 * rat(q["radius"])) for t in ds))
        require(all(not positive(g - 2 * e) for g, e in zip(gaps, E)))
    else:
        require(
            any(
                all(positive(t ** q["q"] - rat(q["C"]) * g ** q["p"]) for g in gaps)
                for t in ds
            )
        )


def universal(r, q, ms):
    import cvc5.pythonic as c

    box, F, U, E = parse(r)
    kind = task(q)
    s = c.SolverFor("QF_NRA")
    s.set("tlimit-per", ms)
    num = lambda a: c.RealVal(str(a))

    def absolute(v):
        return c.If(v < 0, -v, v)

    def power(v, n):
        return prod([v] * n, start=num(1))

    x, y = ([c.Real(k + str(i)) for i in range(len(box))] for k in "xy")
    for v in (x, y):
        for t, (a, b) in zip(v, box):
            s.add(t >= num(a), t <= num(b))

    def mono(e, v):
        return prod([power(t, j) for t, j in zip(v, e)], start=num(1))

    lower = []
    for p, u in zip(F, U):
        d = sum((num(a) * (mono(e, x) - mono(e, y)) for e, a in p.items()), num(0))
        h = num(0)
        for e, a in u.items():
            m, n = mono(e, x), mono(e, y)
            h += num(a) * (
                absolute(m - n) if q["mode"] == "fixed" else absolute(m) + absolute(n)
            )
        g = absolute(d) - h
        lower.append(c.If(g > 0, g, num(0)))
    if kind == "radius":
        for g, e in zip(lower, E):
            s.add(g <= num(2 * e))
        s.add(
            c.Or(*[absolute(a - b) > num(2 * rat(q["radius"])) for a, b in zip(x, y)])
        )
    else:
        s.add(
            c.Or(
                *[
                    c.And(
                        *[
                            power(absolute(a - b), q["q"])
                            > num(rat(q["C"])) * power(g, q["p"])
                            for g in lower
                        ]
                    )
                    for a, b in zip(x, y)
                ]
            )
        )
    return str(s.check())


def verify(r, q, proof, ms=6000):
    require(type(proof) is dict)
    if proof == {"status": "holds"}:
        v = universal(r, q, ms)
        if v == "unknown":
            return "unresolved"
        require(v == "unsat")
        return "verified"
    if proof == {"status": "unresolved"}:
        parse(r)
        task(q)
        return "unresolved"
    require(proof.keys() == {"status", "values"} and proof["status"] == "witness")
    witness(r, q, proof["values"])
    return "verified"


def sharp(r, q, proof, ms=6000):
    """Exact polynomial orders, no series truncation in this checker."""
    import sympy as S

    require(
        task(q) == "bound"
        and proof.keys() == {"upper", "arc"}
        and proof["upper"] == {"status": "holds"}
    )
    arc = proof["arc"]
    require(
        arc.keys() == {"degree", "values"}
        and type(arc["degree"]) is int
        and arc["degree"] >= 1
        and type(arc["values"]) is list
    )
    L = arc["degree"]
    vals = iter(arc["values"])
    read = reader(vals)
    t = S.Symbol("t")
    box, F, U, E = parse(r)

    def first(expr):
        for (i,), a in reversed(S.Poly(S.expand(expr), t, extension=True).terms()):
            a = S.simplify(a)
            if a.is_zero is True:
                continue
            require(a.is_zero is False)
            return i, a
        return S.oo, S.Integer(0)

    def curve(lo, hi):
        v = sum(read(None, None) * t**i for i in range(L + 1))
        for h in [v - lo, hi - v]:
            require(first(h)[1].is_nonnegative is True)
        return v

    x, y = ([curve(*b) for b in box] for _ in range(2))
    outputs = []
    for f, u in zip(F, U):

        def draw():
            return {e: curve(-d, d) for e, d in sorted(u.items())}

        a = draw()
        b = a if q["mode"] == "fixed" else draw()

        def evaluate(v, w):
            return sum(
                (S.Rational(f.get(e, 0)) + w.get(e, 0))
                * prod(h**i for h, i in zip(v, e))
                for e in f.keys() | w.keys()
            )

        outputs.append(evaluate(x, a) - evaluate(y, b))
    require(not list(vals))
    i = min(first(a - b)[0] for a, b in zip(x, y))
    j = min(first(d)[0] for d in outputs)
    require(0 < i <= L and 0 < j <= L and i * q["q"] == j * q["p"])
    return verify(r, q, proof["upper"], ms)


def positive(a):
    import sympy as S

    a = S.simplify(a)
    if a.is_positive is not None:
        return bool(a.is_positive)
    b = S.to_number_field(a).to_root(radicals=False)
    require(b.is_positive is not None)
    return bool(b.is_positive)


def bracket_check(r, mode, proof, ms=6000):
    box, *_ = parse(r)
    require(mode in ("fixed", "blind") and proof.keys() == {"radius", "evidence"})
    lo, hi = map(rat, proof["radius"])
    cap = max(b - a for a, b in box) / 2
    require(0 <= lo <= hi <= cap and len(proof["evidence"]) == 2)
    for v, default, kind, ev in zip(
        [lo, hi], [0, cap], ["witness", "holds"], proof["evidence"]
    ):
        if ev is None:
            require(v == default)
        else:
            require(
                ev["status"] == kind
                and verify(r, dict(mode=mode, radius=str(v)), ev, ms) == "verified"
            )
    return lo, hi
