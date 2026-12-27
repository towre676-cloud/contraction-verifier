# Sharp Recovery III

[Paper](Sharp_Recovery_III.pdf) · [Text](Monograph.txt) · [Portable archive](Sharp_Recovery_III.zip) · [Sharp Recovery II](https://github.com/towre676-cloud/contraction-verifier/pull/2)

For a chain of n differences of odd powers with one shared offset and one noisy reference, the exact maximum-norm minimax error is **min(1, (2nε)^(1/d))**. The 256-state cubic example has leading constant 8. Delete the reference and exact collisions appear. This release also extracts leading constants for mixed channels with shared latent gains, scalar stationary points and weighted fractional-order families.

## Replay

Extract the archive and run these commands from its root. Tested on Linux with CPython 3.12 and Coq 8.20.1.

    python -m pip install -r requirements.txt
    python replay.py

This checks 18 records, rejects 18 mutations and runs six scalar regressions. A single large mixed-channel certificate can be verified with the Python standard library alone.

    python -S checker.py proofs/path256.json.gz

For formal replay, install Coq 8.20.1 with the standard library and place coqc and coqchk on PATH. No Python packages are needed for this step.

    python formal.py

This checks that the six linear programs in Supports.v correspond to proofs/mixed.json, compiles all three Coq files in a new directory and invokes coqchk on them together. The equivalent manual commands are

    coqc Sharp.v
    coqc Remainder.v
    coqc Supports.v
    coqchk Sharp Remainder Supports

**Proof scope.** Sharp.v formalizes the odd-power inequality, the chain's maximum powered half-gap for arbitrary positive n below saturation, the 4,096-coordinate specialization and a blind shared-gain limit. Remainder.v proves a sharp quintic limit and failure of the corresponding global constant. Supports.v proves six exact lift-space optima. Standard classical assumptions for Coq real analysis appear via Print Assumptions. The minimax reduction, general existence theorem, mixed-channel conversion and fractional-family upper bound are mathematical proofs in the paper. The generic contact tests trust cvc5.

## Use the extractor

```python
from campaign import path
from extract import build
from checker import verify
from scalar import extract

r = path(32)
proof = build(r)
print(verify(r, proof))  # degree 3, K cubed = 64, critical index 31
r["matrix"].pop()         # remove the shared reference
print(verify(r, build(r)))  # distinct powered states with the same reading
print(extract([0,0,0,1,0,"-1/4"], -1, 1))
```

For mixed systems, use the schema illustrated by proofs/mixed.json. It encodes the pair [request, certificate]. The states and latent variables lie in centered unit cubes. The latent count is k. Entry i of gain is the intercept for the positive gain on state i. Each slope row is a sparse map from latent indices to signed rational coefficients. Coordinate i is raised to the positive odd power degree[i] and multiplied by that gain. The sparse matrix acts on these n lifted coordinates followed by the k latent coordinates. All sparse indices start at zero, with string keys. Exact values use integers or rational strings. Set mode to fixed for a known calibration and blind for a hidden calibration. The same latent variable can contribute to many gains and many measurement channels. The checker reports K raised to the largest degree, together with that degree. A collision is encoded in lifted and latent coordinates. The returned powered states are the values before odd-root inversion.

The general polynomial format uses box, states, mode and F. Each polynomial is a map from comma-separated exponent vectors to rational coefficients. The leading variables are the states, and any remaining variables are latent parameters. A fixed parameter must have the same path on both sides. Contact path coefficients are in ascending order. For exponent p/q in lowest terms, A denotes K raised to q. In the cusp format scale denotes K raised to N, which need not be the reduced denominator.

## Discovery and boundaries

Run campaign.py, fractional.py and probe.py in a working copy to regenerate records. The numerical LP engine proposes rational witnesses. Only exact primal and dual checks authorize the result. If a new LP basis changes the witnesses, regenerate Supports.v with python emit.py and rerun formal.py. A changed snapshot will have different hashes. For the distributed snapshot run sha256sum -c SHA256SUMS.

The general contact search samples affine directions with small integer coefficients. Its checker accepts higher polynomial curves as well. No result, a timeout or a failed reconstruction leaves the claim unverified. Do not interpret a failed search as a collision. A failed probe does not delete old evidence, so use a fresh output directory for discovery. For arbitrary finite-noise queries the earlier verifier remains separately available. This release is a standalone companion and does not replace that implementation.
