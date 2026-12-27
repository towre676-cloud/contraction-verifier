"""Emit real linear arithmetic statements for the public mixed-channel instance."""

from checker import *
import json
from pathlib import Path


def generate():
    r, c = json.loads(Path("proofs/mixed.json").read_text())
    d, n, k, g, H, mu, M = read(r)
    need(r["mode"] == "blind" and all(i > 1 for i in d))
    u = ["u" + str(j) for j in range(n + k)]

    def lin(t, v):
        return (
            "("
            + " + ".join("(" + str(a) + ")*(" + str(v[j]) + ")" for j, a in t.items())
            + ")"
        )

    def feasible(v):
        return " /\\\n ".join("(-1 <= " + lin(row, v) + " <= 1)" for row in M)

    code = [
        "From Coq Require Import Reals Lra.",
        "Open Scope R_scope.",
        "Definition feasible (" + " ".join(u) + ":R) :=\n " + feasible(u) + ".",
    ]
    goals = []
    for i, h in enumerate(H):
        goals.append({i: 1})
        if h:
            goals.append({n + j: a for j, a in h.items()})
    need(len(goals) == len(c["proofs"]))
    for i, (t, proof) in enumerate(zip(goals, c["proofs"])):
        x = vector(proof[0], n + k)
        v = [x.get(j, 0) for j in range(n + k)]
        h = dot(t, x)
        code += [
            f"Theorem support_{i} : (forall "
            + " ".join(u)
            + ", feasible "
            + " ".join(u)
            + " ->",
            f"  {lin(t,u)} <= ({h})) /\\",
            "  (exists " + " ".join(u) + ", feasible " + " ".join(u) + " /\\",
            f"  {lin(t,u)} = ({h})).",
            "Proof. split.",
            " - unfold feasible. intros. lra.",
            " - exists "
            + ",".join("(" + str(a) + ")" for a in v)
            + ". unfold feasible. repeat split; lra.",
            "Qed.",
        ]
    return "\n".join(code) + "\n"


if __name__ == "__main__":
    print(generate(), end="")
