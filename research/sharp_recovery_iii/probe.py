"""Discovery by rational directional contacts. Candidate ranking never authorizes a proof."""

from itertools import product
from contact import unpack, contact, upper


def discover(r, ms=2000):
    box, n, F = unpack(r)
    # Small boxes only. Rows encode affine germs in ascending coefficient order.
    candidates = {}
    for base in product(*[(l, (l + h) / 2, h) for l, h in box]):
        for direction in product((-2, -1, 0, 1, 2), repeat=len(box)):
            if not any(direction[:n]):
                continue
            if r["mode"] == "fixed" and any(direction[n:]):
                continue
            a = []
            b = []
            for (lo, hi), v, w in zip(box, base, direction):
                sign = 1 if v == lo else -1 if v == hi else 0
                a.append([str(v), w + abs(w) * sign])
                b.append([str(v), -w + abs(w) * sign])
            try:
                alpha, A = contact(r, [a, b])
            except ValueError:
                continue
            candidates[alpha, A] = [a, b]
    if not candidates:
        return None
    alpha, A = min(candidates, key=lambda e: (e[0], -e[1]))
    for B, b in [(0, 1), (1, 1), (4, 1), (1, 2), (4, 3), (32, 3)]:
        if upper(r, alpha, A, B, b, ms) == "unsat":
            return dict(
                paths=candidates[alpha, A], alpha=str(alpha), A=str(A), B=B, b=b
            )
    return None


if __name__ == "__main__":
    import json

    tests = [
        dict(box=[[-1, 1]], states=1, mode="fixed", F=[{"2": 1}, {"3": 2}]),
        dict(box=[[0, 1]], states=1, mode="fixed", F=[{"2": 3}]),
        dict(
            box=[[-1, 1], [-1, 1]],
            states=1,
            mode="blind",
            F=[{"1,0": 1, "0,1": 1}, {"0,1": 1}],
        ),
        dict(
            box=[[-1, 1], [-1, 1]],
            states=1,
            mode="fixed",
            F=[{"1,0": 1, "0,1": 1}, {"0,1": 1}],
        ),
    ]
    for i, r in enumerate(tests):
        c = discover(r)
        print(i, c, flush=True)
        if c:
            with open("proofs/contact" + str(i) + ".json", "w") as f:
                json.dump([r, c], f)
