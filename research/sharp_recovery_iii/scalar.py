"""Exact small-noise leading coefficient for any monotone rational polynomial on an interval."""

import sympy as S
from checker import need, scalar

x = S.Symbol("x")


def extract(coefficients, lo, hi):
    a, b = map(lambda v: S.Rational(scalar(v)), (lo, hi))
    need(a < b)
    f = S.Poly.from_list([S.Rational(scalar(v)) for v in reversed(coefficients)], x)
    if f.degree() <= 0:
        return dict(status="collision")
    h = f.diff()
    roots = [(z, m) for z, m in h.real_roots(multiple=False) if a <= z <= b]
    if any(m % 2 and a < z < b for z, m in roots):
        return dict(status="collision")
    if roots:
        d = 1 + max(m for _, m in roots)
        sites = [z for z, m in roots if m == d - 1]
    else:
        d = 1
        sites = [a, b]
        if h.degree() > 1:
            sites += [z for z in h.diff().real_roots() if a < z < b]
    jet = f.diff((x, d))

    def ratio(z):
        coef = S.Abs(jet.eval(z)) / S.factorial(d)
        return S.simplify((S.Integer(2) ** (1 - d) if z in (a, b) else 1) / coef)

    pairs = [(ratio(z), z) for z in sites]
    best = max(v for v, _ in pairs)
    return dict(
        status="sharp",
        degree=int(d),
        constant_power=str(best),
        sites=[str(z) for v, z in pairs if S.simplify(best - v) == 0],
    )
