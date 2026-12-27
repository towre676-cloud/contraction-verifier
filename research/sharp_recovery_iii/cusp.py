"""Automatic weighted cusp recognition with an independent initial-form check."""

from checker import need, scalar, Q
from contact import unpack


def discover(r):
    box, n, F = unpack(r)
    need(n == 2 and box == [(0, 1), (-Q(1, 2), Q(1, 2))] and len(F) == 3)
    # Identify each channel by support, in arbitrary output order.
    (a,) = [f[(1, 0)] for f in F if set(f) == {(1, 0)}]
    (g,) = [f for f in F if len(f) == 2]
    ((i, j),) = [next(iter(f)) for f in F if len(f) == 1 and (1, 0) not in f]
    l = i
    (e,) = [abs(f[(l, 1)]) for f in F if len(f) == 1 and (l, 1) in f]
    (d,) = [v for u, v in g if u == 0]
    (k,) = [u for u, v in g if v == 1]
    b, c = g[0, d], -g[k, 1]
    N = k + (d - 1) * l
    answer = dict(
        d=d, k=k, l=l, N=N, scale=str((c / b) ** l / e**k), alpha=str(Q(k, N))
    )
    verify_cusp(r, answer)
    return answer


def verify_cusp(r, c):
    import sympy as S

    box, n, F = unpack(r)
    need(
        set(c) == {"d", "k", "l", "N", "alpha", "scale"}
        and n == 2
        and box == [(0, 1), (-Q(1, 2), Q(1, 2))]
        and len(F) == 3
    )
    d, k, l, N = [c[t] for t in ("d", "k", "l", "N")]
    need(
        all(type(v) is int for v in [d, k, l, N])
        and d >= 3
        and d % 2 == 1
        and 0 < k < l
    )
    need(N == k + (d - 1) * l and Q(k, N) == scalar(c["alpha"]))
    rows = {frozenset(f): f for f in F}
    a = rows[frozenset([(1, 0)])][1, 0]
    g = rows[frozenset([(0, d), (k, 1)])]
    b, h = g[0, d], g[k, 1]
    e = rows[frozenset([(l, 1)])][l, 1]
    need(a and e and b * h < 0)
    # u^k = -b/h. At x=u t^(d-1), y=±t^k the middle output cancels.
    u, t = S.symbols("u t")

    def diff(f):
        return S.expand(
            sum(
                S.Rational(v) * u**i * t ** ((d - 1) * i + k * j) * (1 - (-1) ** j) / 2
                for (i, j), v in f.items()
            )
        )

    relation = u**k + S.Rational(b / h)
    need(S.rem(diff(g), relation, u) == 0)
    leading = diff({(l, 1): abs(e)}).coeff(t, N)
    need(S.rem(leading**k * S.Rational(scalar(c["scale"])) - 1, relation, u) == 0)
    return "verified"
