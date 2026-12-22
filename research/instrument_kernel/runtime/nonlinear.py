"""Global inverse witnesses for polynomial maps with optional scalar instruments."""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, prod
import re

from sympy import Matrix, zeros

_SCHEMA = "nonlinear/1"


def _require(condition, message="invalid nonlinear certificate"):
    if not condition:
        raise ValueError(message)


def _rational(x):
    if type(x) is int:
        return Q(x)
    _require(type(x) is str and re.fullmatch(r"-?(0|[1-9][0-9]*)(/[1-9][0-9]*)?", x),
             "integer or rational string required")
    return Q(x)


def _array(x, length=None):
    _require(type(x) is list and (length is None or len(x) == length), "bad array shape")
    return x


def _poly(raw, n):
    _require(type(raw) is dict, "polynomial object required")
    result = {}
    for key, value in raw.items():
        _require(type(key) is str and re.fullmatch(r"(0|[1-9][0-9]?)(,(0|[1-9][0-9]?))*", key),
                 "bad multi-index")
        exp = tuple(map(int, key.split(",")))
        _require(len(exp) == n and max(exp) <= 24, "bad dimension or degree above 24")
        coeff = _rational(value)
        if coeff:
            result[exp] = coeff
    return result


def _evaluate(poly, x):
    return sum((a * prod(t**e for t, e in zip(x, exp)) for exp, a in poly.items()), Q(0))


def _degrees(polys, n):
    return tuple(max((exp[j] for p in polys for exp in p), default=0) for j in range(n))


@dataclass
class _Problem:
    box: tuple
    maps: list
    base: int
    names: list
    costs: list
    pairs: list
    radii: list
    noise: list
    depth: int


def _parse(request):
    optional = {"candidates", "collisions", "uncertainty", "noise", "max_depth"}
    _require(type(request) is dict and {"box", "F"} <= request.keys() <= optional | {"box", "F"},
             "expected box and F with supported optional fields")
    box = tuple(tuple(map(_rational, _array(b, 2))) for b in _array(request["box"]))
    n = len(box)
    _require(1 <= n <= 5 and all(l < h for l, h in box), "expected 1 to 5 positive-width intervals")
    maps = [_poly(p, n) for p in _array(request["F"])]
    m = len(maps)
    _require(1 <= m <= 12, "expected 1 to 12 base outputs")
    names, costs = [], []
    candidates = _array(request.get("candidates", []))
    _require(len(candidates) <= 6, "at most 6 scalar instruments")
    for c in candidates:
        _require(type(c) is dict and c.keys() == {"name", "cost", "polynomial"}, "bad instrument")
        name, cost = c["name"], _rational(c["cost"])
        _require(type(name) is str and name.strip() and name not in names and cost > 0,
                 "unique nonempty names and positive costs required")
        names.append(name)
        costs.append(cost)
        maps.append(_poly(c["polynomial"], n))
    count = len(maps)
    radii = [_poly(p, n) for p in _array(request.get("uncertainty", [{}] * count), count)]
    noise = list(map(_rational, _array(request.get("noise", [0] * count), count)))
    _require(all(a >= 0 for p in radii for a in p.values()) and min(noise) >= 0,
             "radii must be nonnegative")
    depth = request.get("max_depth", 6)
    _require(type(depth) is int and 0 <= depth <= 10, "max_depth must be an integer from 0 to 10")
    _require(prod(d + 1 for d in _degrees(maps, n)) <= 2048, "Bernstein tensor exceeds 2048 entries")
    pairs = []
    for pair in _array(request.get("collisions", [])):
        x, y = [tuple(map(_rational, _array(z, n))) for z in _array(pair, 2)]
        _require(x != y and all(l <= t <= h for z in (x, y) for t, (l, h) in zip(z, box)),
                 "collision must use distinct points in the box")
        _require(all(_evaluate(p, x) == _evaluate(p, y) for p in maps[:m]), "false base collision")
        pairs.append((x, y))
    return _Problem(box, maps, m, names, costs, pairs, radii, noise, depth)


def _subsets(problem):
    indices = range(len(problem.names))
    return sorted((sum((problem.costs[i] for i in s), Q(0)), s)
                  for k in range(len(indices) + 1) for s in combinations(indices, k))


def _outputs(problem, subset):
    return [*range(problem.base), *(problem.base + i for i in subset)]


def _survives(problem, subset):
    for k, (x, y) in enumerate(problem.pairs):
        if all(_evaluate(problem.maps[problem.base + i], x) ==
               _evaluate(problem.maps[problem.base + i], y) for i in subset):
            return k
    return None


def _preconditioners(maps, box):
    """Only the untrusted proposal step uses symbolic linear algebra."""
    center = [(a + b) / 2 for a, b in box]
    n, m = len(box), len(maps)
    if m < n:
        return
    J = zeros(m, n)
    for r, p in enumerate(maps):
        for e, a in p.items():
            for j, degree in enumerate(e):
                if degree:
                    J[r, j] += a * degree * prod(x**(k - (i == j))
                                                 for i, (k, x) in enumerate(zip(e, center)))
    if J.rank() < n:
        return

    # Try an exact polynomial identity A F = id + constant before local proposals.
    unit = [tuple(int(i == j) for i in range(n)) for j in range(n)]
    powers = sorted(set(unit).union(*(set(p) for p in maps)) - {(0,) * n})
    C = Matrix([[p.get(e, 0) for p in maps] for e in powers])
    targets = Matrix([[int(e == u) for u in unit] for e in powers])
    reduced, pivots = C.row_join(targets).rref()
    if all(k < m for k in pivots):
        A = zeros(n, m)
        for r, k in enumerate(pivots):
            A[:, k] = reduced[r, m:].T
        yield A
    yield (J.T * J).inv() * J.T
    found = 0
    for rows in combinations(range(m), n):
        minor = J.extract(rows, range(n))
        if not minor.det():
            continue
        inv = minor.inv()
        A = zeros(n, m)
        for j, k in enumerate(rows):
            A[:, k] = inv[:, j]
        yield A
        found += 1
        if found == 16:
            break


def _expand(l, h, d, i, p):
    """Power-to-Bernstein coefficient using a shift to the unit interval."""
    return sum((Q(comb(p, k) * comb(i, k), comb(d, k)) * l**(p-k) * (h-l)**k
                for k in range(min(i, p) + 1)), Q(0))


def _blossom(l, h, d, i, p):
    """Independent evaluation via polarized powers at d-i low and i high endpoints."""
    return sum((comb(i, k) * comb(d-i, p-k) * h**k * l**(p-k)
                for k in range(p + 1)), Q(0)) / comb(d, p)


def _norm(matrix):
    return max(sum(map(abs, row), Q(0)) for row in matrix)


def _residual(maps, A):
    """Take the derivative after forming x - A F(x)."""
    n = len(A)
    residual = []
    for i, row in enumerate(A):
        poly = {tuple(int(i == j) for j in range(n)): Q(1)}
        for a, f in zip(row, maps):
            for e, v in f.items():
                poly[e] = poly.get(e, Q(0)) - a * v
        residual.append([{tuple(k - (t == j) for t, k in enumerate(e)): v * e[j]
                          for e, v in poly.items() if v and e[j]} for j in range(n)])
    return residual


def _bound(maps, A, box, degrees, check=False):
    n = len(box)
    basis = _blossom if check else _expand
    tables = [[[basis(l, h, d, i, p) for p in range(d + 1)] for i in range(d + 1)]
              for (l, h), d in zip(box, degrees)]
    residual = None if check else _residual(maps, A)
    worst = Q(0)
    for idx in product(*(range(d + 1) for d in degrees)):
        def coeff(e):
            return prod(tables[j][idx[j]][p] for j, p in enumerate(e))
        if check:
            # Differentiate observations first, then project the coefficient matrix.
            J = [[sum((a * e[j] * coeff(tuple(v - (k == j) for k, v in enumerate(e)))
                       for e, a in poly.items() if e[j]), Q(0)) for j in range(n)] for poly in maps]
            matrix = [[Q(i == j) - sum(a * r[j] for a, r in zip(row, J))
                       for j in range(n)] for i, row in enumerate(A)]
        else:
            matrix = [[sum((v * coeff(e) for e, v in poly.items()), Q(0))
                       for poly in row] for row in residual]
        worst = max(worst, _norm(matrix))
    return worst


def _children(box, degrees, depth):
    active = [i for i, d in enumerate(degrees) if d]
    j = active[depth % len(active)]
    l, h = box[j]
    mid = (l + h) / 2
    for span in ((l, mid), (mid, h)):
        yield box[:j] + (span,) + box[j+1:]


def _errors(problem, outputs, A):
    M = [max(abs(l), abs(h)) for l, h in problem.box]
    values, derivatives = [], []
    for k in outputs:
        p = problem.radii[k]
        values.append(_evaluate(p, M))
        derivatives.append(sum((a * degree * prod(x**(v - (j == i))
                                for j, (v, x) in enumerate(zip(e, M)))
                                for e, a in p.items() for i, degree in enumerate(e) if degree), Q(0)))

    def envelope(weights):
        return max(sum(abs(a) * w for a, w in zip(row, weights)) for row in A)
    return envelope(derivatives), envelope(values), envelope([problem.noise[k] for k in outputs])


def _cover(maps, box, A, margin, depth):
    degrees = _degrees(maps, len(box))
    leaves = {}

    def descend(region, path):
        q = _bound(maps, A, region, degrees)
        if q < margin:
            leaves[path] = q
            return True
        if len(path) == depth:
            return False
        return all(descend(child, path + bit) for bit, child in
                   zip("01", _children(region, degrees, len(path))))

    if margin > 0 and descend(box, ""):
        return leaves
    return None


def _replay_errors(problem, outputs, A):
    """Project absolute coefficient radii first, then evaluate their radial derivatives."""
    M = [max(abs(l), abs(h)) for l, h in problem.box]
    bounds = []
    for row in A:
        coefficients = {}
        noise = Q(0)
        for a, index in zip(row, outputs):
            noise += abs(a) * problem.noise[index]
            for e, c in problem.radii[index].items():
                coefficients[e] = coefficients.get(e, Q(0)) + abs(a) * c
        value = derivative = Q(0)
        for e, c in coefficients.items():
            term = c * prod(x**k for x, k in zip(M, e))
            value += term
            # Every coordinate has a positive maximum absolute value by positive width.
            derivative += term * sum(k / x for x, k in zip(M, e))
        bounds.append((derivative, value, noise))
    return tuple(map(max, zip(*bounds)))


def _proof(problem, cost, subset, A, leaves, replay=False):
    outputs = _outputs(problem, subset)
    dq, model, noise = (_replay_errors if replay else _errors)(problem, outputs, A)
    q = max(leaves.values())
    robust = q + dq
    _require(robust < 1)
    ruled_out = []
    unresolved = []
    for price, s in _subsets(problem):
        if price >= cost:
            break
        k = _survives(problem, s)
        names = [problem.names[i] for i in s]
        if k is None:
            unresolved.append(names)
        else:
            ruled_out.append({"subset": names, "collision_index": k})
    return {
        "schema": _SCHEMA, "status": "injective", "selected": [problem.names[i] for i in subset],
        "cost": str(cost), "minimum_cost_proved": not unresolved,
        "cheaper_collisions": ruled_out, "cheaper_unresolved": unresolved,
        "A": [[str(v) for v in row] for row in A],
        "leaves": {path: str(v) for path, v in leaves.items()},
        "q": str(q), "q_robust": str(robust),
        "inverse_lipschitz_projected": str(1 / (1 - robust)),
        "inverse_lipschitz": str(_norm(A) / (1 - robust)),
        "projected_model_error": str(model), "projected_noise_error": str(noise),
        "nominal_error_if_root_exists": str((model + noise) / (1 - q)),
        "actual_error_if_root_exists": str(noise / (1 - robust)),
    }


def build(request: dict) -> dict:
    """Search by rational instrument cost. A failed search establishes no obstruction."""
    return _search(_parse(request))


def _search(p):
    collision = _survives(p, tuple(range(len(p.names))))
    if collision is not None:
        return {"schema": _SCHEMA, "status": "collision", "collision_index": collision}
    for cost, subset in _subsets(p):
        if _survives(p, subset) is not None:
            continue
        outputs = _outputs(p, subset)
        maps = [p.maps[k] for k in outputs]
        seen = set()
        for proposal in _preconditioners(maps, p.box):
            A = tuple(tuple(Q(v) for v in row) for row in proposal.tolist())
            if A in seen:
                continue
            seen.add(A)
            dq, _, _ = _errors(p, outputs, A)
            leaves = _cover(maps, p.box, A, 1 - dq, p.depth)
            if leaves:
                return _proof(p, cost, subset, A, leaves)
    return {"schema": _SCHEMA, "status": "inconclusive"}


def _same(result, expected):
    _require(type(result) is type(expected))
    if type(expected) is dict:
        _require(result.keys() == expected.keys() and all(type(k) is str for k in result))
        for k, v in expected.items():
            _same(result[k], v)
    elif type(expected) is list:
        for v, w in zip(_array(result, len(expected)), expected):
            _same(v, w)
    else:
        _require(result == expected)


def verify(request: dict, result: dict) -> None:
    """Replay positive witnesses independently of the search and subdivision heuristics."""
    p = _parse(request)
    _require(type(result) is dict and type(result.get("status")) is str)
    if result["status"] == "inconclusive":
        _same(result, _search(p))  # Procedural status only.
        return
    if result["status"] == "collision":
        k = _survives(p, tuple(range(len(p.names))))
        _require(k is not None)
        _same(result, {"schema": _SCHEMA, "status": "collision", "collision_index": k})
        return
    _require(result["status"] == "injective")
    selected = _array(result.get("selected"))
    subset = tuple(i for i, name in enumerate(p.names) if name in selected)
    _require(selected == [p.names[i] for i in subset])
    outputs = _outputs(p, subset)
    maps = [p.maps[k] for k in outputs]
    n = len(p.box)
    A = [list(map(_rational, _array(row, len(maps)))) for row in _array(result.get("A"), n)]
    stated = result.get("leaves")
    _require(type(stated) is dict and 1 <= len(stated) <= 2**p.depth)
    degrees = _degrees(maps, n)
    verified = {}

    def replay(box, path):
        if path in stated:
            verified[path] = _bound(maps, A, box, degrees, check=True)
            return
        _require(len(path) < p.depth and any(degrees), "missing leaf")
        for bit, child in zip("01", _children(box, degrees, len(path))):
            replay(child, path + bit)

    replay(p.box, "")
    cost = sum((p.costs[i] for i in subset), Q(0))
    _same(result, _proof(p, cost, subset, A, verified, replay=True))


def examples() -> dict:
    """Small requests including a regular immersion with a transverse self-intersection."""
    immersion = {"box": [[-1, 1]], "F": [{"2": 1}, {"3": 1, "1": -1}],
                 "collisions": [[[-1], [1]]]}
    return {
        "nonlinear-collision": immersion,
        "nonlinear-repair": {**immersion, "candidates": [
            {"name": "even", "cost": 1, "polynomial": {"4": 1}},
            {"name": "oblique", "cost": 2, "polynomial": {"1": 1, "2": 1}}]},
        "nonlinear-adaptive": {"box": [[-1, 1]], "F": [{"1": 1, "3": "1/2", "5": "-3/10"}]},
        "nonlinear-robust": {"box": [[-1, 1], [-1, 1]],
                             "F": [{"1,0": 1, "1,1": "1/4"}, {"0,1": 1, "2,0": "1/8"}],
                             "uncertainty": [{"1,1": "1/16"}, {}], "noise": ["1/100", "1/80"]},
        "nonlinear-inconclusive": {"box": [[-1, 1]], "F": [{"3": 1}]},
    }
