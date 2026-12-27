"""Numerical LP proposals, followed by mandatory exact rational validation."""

from fractions import Fraction as Q
import numpy as np
from scipy.sparse import csr_matrix, vstack
from scipy.optimize import linprog
from checker import read, verify


def wire(v):
    return {str(i): str(x) for i, x in v.items() if x}


def rationalize(x):
    return wire(
        {
            i: Q(float(v)).limit_denominator(10**7)
            for i, v in enumerate(x)
            if abs(v) > 1e-12
        }
    )


def kernel(M, N, n, g, H, target):
    import sympy as S

    A = S.SparseMatrix(
        len(M),
        N,
        {(i, j): a for i, row in enumerate(M) for j, a in row.items() if j < N},
    )
    v = next(v for v in A.nullspace() if sum(v[j] * a for j, a in target.items()))
    v = [Q(t) for t in v]
    # Shrink a rational null segment into the interior of the physical box.
    margin = min([Q(1)] + [a - sum(map(abs, h.values())) for a, h in zip(g, H)])
    scale = margin / (2 * max(map(abs, v)))
    base = {}
    if not any(v[:n]):
        i = next(i for i, h in enumerate(H) if sum(a * v[n + j] for j, a in h.items()))
        base[i] = margin / 2
    tip = {j: base.get(j, 0) + scale * b for j, b in enumerate(v)}
    return {"kind": "collision", "states": [wire(base), wire(tip)]}


def build(r):
    d, n, k, g, H, _, M = read(r)
    N = n + k if r["mode"] == "blind" else n
    rows, cols, data = [], [], []
    for i, row in enumerate(M):
        for j, a in row.items():
            if j < N:
                rows.append(i)
                cols.append(j)
                data.append(float(a))
    A = csr_matrix((data, (rows, cols)), shape=(len(M), N))
    B = vstack([A, -A]).tocsr()
    goals = []
    for i, degree in enumerate(d):
        h = {n + j: a for j, a in H[i].items()} if N > n else {}
        if degree == 1 and h:
            for sign in (-1, 1):
                goals.append({i: 1, **{j: sign * a for j, a in h.items()}})
        else:
            goals.append({i: 1})
            if h:
                goals.append(h)
    proofs = []
    for goal in goals:
        cost = np.zeros(N)
        for j, a in goal.items():
            cost[j] = -float(a)
        s = linprog(
            cost, A_ub=B, b_ub=np.ones(B.shape[0]), bounds=(None, None), method="highs"
        )
        if s.status == 3:
            result = kernel(M, N, n, g, H, goal)
            verify(r, result)
            return result
        if not s.success:
            raise ArithmeticError("inconclusive LP search")
        w = s.ineqlin.marginals
        proofs.append([rationalize(s.x), rationalize(w[len(M) :] - w[: len(M)])])
    result = {"kind": "support", "proofs": proofs}
    verify(r, result)
    return result
