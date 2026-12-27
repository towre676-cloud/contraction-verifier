"""Synthesize polynomial germs with real algebraic coefficients."""

from model import require, parse, task, rat
from search import encode, decide
import z3 as z


def discover(r, q, L, ms=5000):
    require(task(q) == "bound" and type(L) is int and L >= 1)
    box, F, U, E = parse(r)
    s = z.SolverFor("QF_NRA")
    s.set(timeout=ms)
    variables = []

    def arc(lo, hi):
        a = [z.Real("a" + str(len(variables) + j)) for j in range(L + 1)]
        variables.extend(a)
        for sign, b in [(1, lo), (-1, hi)]:
            tail = z.BoolVal(True)
            for j in reversed(range(L + 1)):
                v = sign * (a[j] - (z.RealVal(str(b)) if j == 0 else 0))
                tail = z.Or(v > 0, z.And(v == 0, tail))
            s.add(tail)
        return a

    x, y = ([arc(*b) for b in box] for _ in range(2))
    rows = []
    for u in U:

        def draw():
            return {e: arc(-v, v) for e, v in sorted(u.items())}

        a = draw()
        rows.append((a, a if q["mode"] == "fixed" else draw()))

    def mul(a, b):
        return [sum(a[j] * b[i - j] for j in range(i + 1)) for i in range(L + 1)]

    def obs(f, v, w):
        o = [z.RealVal(0)] * (L + 1)
        for e in sorted(f.keys() | w.keys()):
            term = w.get(e, [0] * (L + 1)).copy()
            term[0] += z.RealVal(str(f.get(e, 0)))
            for j, d in enumerate(e):
                for _ in range(d):
                    term = mul(term, v[j])
            o = [a + b for a, b in zip(o, term)]
        return o

    def diff(a, b):
        return [i - j for i, j in zip(a, b)]

    dx = [diff(i, j) for i, j in zip(x, y)]
    dy = [diff(obs(f, x, a), obs(f, y, b)) for f, (a, b) in zip(F, rows)]

    def order(v, k):
        return z.And(
            *(
                [a[i] == 0 for a in v for i in range(k)]
                + [z.Or(*[a[k] != 0 for a in v])]
            )
        )

    choices = [
        z.And(order(dx, h * q["p"]), order(dy, h * q["q"]))
        for h in range(1, L // max(q["p"], q["q"]) + 1)
    ]
    if not choices:
        return None
    s.add(z.Or(*choices))
    if s.check() != z.sat:
        return None
    m = s.model()
    return {
        "degree": L,
        "values": [encode(m.eval(a, model_completion=True)) for a in variables],
    }


def propose(r, q, L, ms=5000):
    proof = decide(r, q, ms)
    if proof["status"] != "holds":
        return proof
    arc = discover(r, q, L, ms)
    if arc is None:
        return proof
    return {"upper": proof, "arc": arc}
