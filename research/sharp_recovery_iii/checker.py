"""Independent rational replay for the mixed-channel model. Standard library only."""

from fractions import Fraction as Q


def need(b):
    if not b:
        raise ValueError("invalid specification or certificate")


def scalar(a):
    need(type(a) in (str, int))
    return Q(a)


def vector(v, n):
    need(
        type(v) is dict
        and all(type(j) is str and str(int(j)) == j and 0 <= int(j) < n for j in v)
    )
    return {int(k): scalar(a) for k, a in v.items() if scalar(a)}


def dot(row, v):
    return sum((a * v.get(j, 0) for j, a in row.items()), Q())


def read(r):
    need(
        type(r) is dict
        and set(r) == {"degree", "gain", "slope", "latent", "matrix", "mode"}
    )
    d = r["degree"]
    need(type(d) is list and d and all(type(i) is int and i > 0 and i % 2 for i in d))
    n, k = len(d), r["latent"]
    need(type(k) is int and k >= 0 and r["mode"] in ("fixed", "blind"))
    need(all(type(r[a]) is list and len(r[a]) == n for a in ["gain", "slope"]))
    g = list(map(scalar, r["gain"]))
    H = [vector(h, k) for h in r["slope"]]
    mu = [a - sum(map(abs, h.values())) for a, h in zip(g, H)]
    need(min(mu) > 0 and type(r["matrix"]) is list and r["matrix"])
    M = [vector(row, n + k) for row in r["matrix"]]
    return d, n, k, g, H, mu, M


def collision(r, c):
    d, n, k, g, H, mu, M = read(r)
    need(
        set(c) == {"kind", "states"}
        and type(c["states"]) is list
        and len(c["states"]) == 2
    )
    points = [vector(v, n + k) for v in c["states"]]

    def unpack(v):
        a = {j - n: x for j, x in v.items() if j >= n}
        w = [v.get(i, 0) / (g[i] + dot(H[i], a)) for i in range(n)]
        need(all(abs(x) <= 1 for x in list(a.values()) + w))
        return a, w

    a, x = unpack(points[0])
    b, y = unpack(points[1])
    need((r["mode"] == "blind" or a == b) and x != y)
    need(all(dot(row, points[0]) == dot(row, points[1]) for row in M))
    return {
        "status": "collision",
        "powered_states": [[str(t) for t in v] for v in [x, y]],
    }


def verify(r, c):
    need(type(c) is dict)
    if c.get("kind") == "collision":
        return collision(r, c)
    d, n, k, g, H, mu, M = read(r)
    blind = r["mode"] == "blind"
    N = n + k if blind else n
    need(
        set(c) == {"kind", "proofs"}
        and c["kind"] == "support"
        and type(c["proofs"]) is list
    )
    it = iter(c["proofs"])

    def support(t):
        item = next(it)
        need(type(item) is list and len(item) == 2)
        v = vector(item[0], N)
        w = vector(item[1], len(M))
        need(all(abs(dot(row, v)) <= 1 for row in M))
        diff = dict(t)
        for i, b in w.items():
            for j, a in M[i].items():
                if j < N:
                    diff[j] = diff.get(j, 0) - a * b
        need(not any(diff.values()))
        h = sum(map(abs, w.values()), Q())
        need(dot(t, v) == h)
        return h

    ratios = []
    for i in range(n):
        s = {j + n: a for j, a in H[i].items()} if blind else {}
        t = {i: Q(1)}
        if s and d[i] == 1:
            h = max(support({**t, **{j: b * a for j, a in s.items()}}) for b in [-1, 1])
        else:
            h = support(t)
            if s:
                support(s)
        need(h > 0)
        ratios.append(h / mu[i])
    need(list(it) == [])
    D = max(d)
    a = max(v for v, j in zip(ratios, d) if j == D)
    return {
        "status": "sharp",
        "exponent": str(Q(1, D)),
        "constant_power": str(a),
        "degree": D,
        "critical": [i for i, j in enumerate(d) if j == D and ratios[i] == a],
    }


if __name__ == "__main__":
    import sys, json

    import gzip

    with (gzip.open if sys.argv[1].endswith(".gz") else open)(sys.argv[1]) as f:
        r, c = json.load(f)
    print(json.dumps(verify(r, c)))
