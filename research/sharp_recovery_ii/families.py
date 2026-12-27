"""Exact theorem checkers. These depend on neither nonlinear solver."""

from model import parse, require, rat, Q
from math import gcd


def cusp(r, cert):
    """Verify exponent p/q and constant B in distance^(q/p) <= B*output gap."""
    import sympy as S

    box, f, u, _ = parse(r)
    require(box == [(0, 1), (-Q(1, 2), Q(1, 2))] and not any(u))
    require(type(cert) is dict and all(type(v) is int for v in cert.values()))
    k, l, d = cert["k"], cert["l"], cert["d"]
    require(d >= 3 and d % 2 == 1 and l > k >= 1)
    require(f == [{(1, 0): 1}, {(0, d): 1, (k, 1): -1}, {(l, 1): 1}])
    P = k
    N = k + (d - 1) * l
    m = gcd(P, N)
    # Above the split x^k >= h^(d-1)/2^d use the third channel.
    B = max((2 + k) * 2 ** (d - 1), (2 + l) * 2 ** ((d * l + k - 1) // k - 1))
    require(cert == dict(d=d, k=k, l=l, p=P // m, q=N // m, B=B))
    t = S.Symbol("t")

    def obs(sign):
        return [
            sum(
                S.Rational(a) * t ** ((d - 1) * i) * (sign * t**k) ** j
                for (i, j), a in poly.items()
            )
            for poly in f
        ]

    diff = [S.expand(a - b) for a, b in zip(obs(1), obs(-1))]
    require(diff == [0, 0, 2 * t**N])
    return Q(P, N)


def shape(r):
    box, f, u, e = parse(r)
    n = len(box)
    require(len(f) == n and all(b == (-1, 1) for b in box))
    unit = [tuple(int(i == j) for j in range(n)) for i in range(n)]
    rows = []
    for i, p in enumerate(f):
        own = unit[i]
        require(set(u[i]) <= {own})
        w = [-p.get(t, 0) for t in unit[:i]]
        require(all(a >= 0 for a in w) and sum(w) <= 1)
        expect = {tuple(3 * b for b in own): 1}
        expect.update({t: -a for t, a in zip(unit, w) if a})
        require({t: a for t, a in p.items() if any(t)} == expect)
        rows.append((w, u[i].get(own, 0), e[i]))
    return rows


def envelope(r, bits=48):
    """Dyadic outer interval for every exact joint radius."""
    require(type(bits) is int and bits > 0)
    bounds = []

    def isolate(rho, b):
        if rho + b >= 1:
            return Q(1), Q(1)
        if b == rho == 0:
            return Q(0), Q(0)
        lo, hi = Q(0), Q(1)
        for _ in range(bits):
            t = (lo + hi) / 2
            s = t**3 - rho * t - b
            if not s:
                return t, t
            if s < 0:
                lo = t
            else:
                hi = t
        return lo, hi

    for w, rho, eps in shape(r):
        bounds.append(
            [
                isolate(rho, eps + sum(a * b[j] for a, b in zip(w, bounds)))[j]
                for j in (0, 1)
            ]
        )
    return [[str(a), str(b)] for a, b in bounds]


def replay_envelope(r, cert):
    """Recompute inequalities at endpoints only. No bisection."""
    rows = shape(r)
    require(type(cert) is list and len(cert) == len(rows))
    out = []
    for (w, rho, eps), pair in zip(rows, cert):
        require(type(pair) is list and len(pair) == 2)
        l, h = map(rat, pair)
        require(0 <= l <= h <= 1)
        require(l**3 - rho * l <= eps + sum(a * b[0] for a, b in zip(w, out)))
        require(
            h == 1
            or (
                h * h >= rho
                and h**3 - rho * h >= eps + sum(a * b[1] for a, b in zip(w, out))
            )
        )
        out.append((l, h))
    return tuple(max(c) for c in zip(*out))
