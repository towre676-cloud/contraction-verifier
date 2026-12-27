"""Unified calls. A discovery result is accepted only after replay."""

from math import gcd
from search import decide
from arcs import propose
from check import verify, sharp
from families import shape, envelope, replay_envelope
from model import parse, require, rat


def query(request, claim, ms=6000):
    evidence = decide(request, claim, ms)
    status = verify(request, claim, evidence, ms)
    return evidence if status == "verified" else {"status": "unresolved"}


def joint(request, bits=48):
    evidence = envelope(request, bits)
    lo, hi = replay_envelope(request, evidence)
    return dict(
        status="exact" if lo == hi else "enclosed",
        radius=[str(lo), str(hi)],
        evidence=evidence,
    )


def rate(request, mode="fixed", rounds=3, ms=1000):
    """Fair finite prefix of the enumeration in the paper. Uses zero noise."""
    parse(request)
    require(type(rounds) is int and rounds >= 1 and mode in ("fixed", "blind"))
    r = {k: v for k, v in request.items() if k != "noise"}
    claim = dict(mode=mode, radius=0)
    answer = query(r, claim, ms * rounds)
    if answer["status"] == "witness":
        return dict(
            status="collision" if mode == "fixed" else "ambiguity",
            claim=claim,
            evidence=answer,
        )
    if answer["status"] != "holds":
        return dict(status="unresolved")
    for L in range(1, rounds + 1):
        for q in range(1, L + 1):
            for p in range(1, q + 1):
                if gcd(p, q) != 1:
                    continue
                test = dict(mode=mode, p=p, q=q, C=2**L)
                proof = propose(r, test, L, ms * L)
                if "arc" in proof and sharp(r, test, proof, ms * L) == "verified":
                    return dict(status="sharp", claim=test, evidence=proof)
    return dict(status="separated", claim=claim, evidence=answer)


def bracket(request, mode="blind", steps=12, ms=6000):
    """Retain only the last verified proof at each end of a radius enclosure."""
    box, *_ = parse(request)
    require(type(steps) is int and steps >= 1 and mode in ("blind", "fixed"))
    lo = rat(0)
    hi = max(b - a for a, b in box) / 2
    ends = [None, None]
    for _ in range(steps):
        mid = (lo + hi) / 2
        claim = dict(mode=mode, radius=str(mid))
        result = query(request, claim, ms)
        if result["status"] == "holds":
            hi = mid
            ends[1] = result
        elif result["status"] == "witness":
            lo = mid
            ends[0] = result
        else:
            break
    return dict(radius=[str(lo), str(hi)], evidence=ends)


def extend(request, legacy, mode="fixed", rounds=3, ms=1000):
    """Compatibility with Sharp Recovery I build/verify or nonlinear/1."""
    if request.keys() - {"F", "box", "noise", "uncertainty"}:
        proof = legacy.build(request)
        legacy.verify(request, proof)
        return {"legacy": proof}
    proof = legacy.build(request)
    legacy.verify(request, proof)
    result = {"legacy": proof, "zero_noise": rate(request, mode, rounds, ms)}
    try:
        shape(request)
    except ValueError:
        result["finite_noise"] = bracket(request, mode, steps=8, ms=ms)
    else:
        result["finite_noise"] = joint(request)
    return result
