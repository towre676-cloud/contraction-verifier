# Sharp Recovery II
**[Read the seven-page paper](Sharp_Recovery_II.pdf)** · [Text edition](Monograph.txt) · [Public evidence](evidence.json)

When can two states explain the same reading? This verifier decides individual polynomial separation, error-radius and inverse Hölder claims over rational boxes. It searches for matching lower-bound curves to establish optimality. In the family below the sharp exponent is 3/11 and the minimax error is asymptotic to ε raised to that power.

    F(x,y) = (x, y³ − x³y, x⁴y),    0 ≤ x ≤ 1, |y| ≤ 1/2

At (t², ±t³) the first two readings agree and the third differs by 2t¹¹. Theorem 4 supplies the global upper bound and matching leading constant. Theorem 3 explains why polynomial curves suffice to witness optimal exponents throughout the separated class. Theorem 5 gives an exact joint uncertainty law for coupled cubic sensors.

## Reproduce

Run inside this directory in a fresh Python environment. Tested on CPython 3.12 on Linux.

    python -m pip install -r requirements.txt
    python replay.py

The public replay checks 30 results and rejects 12 altered certificates. It needs SymPy and cvc5, and does not import Z3. To run discovery again, use `python examples.py` in a working copy. That command replaces evidence.json. Equivalent witnesses can differ. The checksums describe the distributed snapshot.

## Use

```python
from verifier import query, rate, joint, bracket
from check import verify, sharp, bracket_check
from families import replay_envelope

r = {"box":[[-1,1],[-1,1]],
     "F":[{"2,0":1},{"3,0":1,"1,0":"-1/2"},{"0,1":1}]}
q = {"mode":"fixed","radius":0}
proof = query(r,q)
print(proof, verify(r,q,proof))  # algebraic collision

r = {"box":[[-1,1]], "F":[{"3":1}]}
a = rate(r, rounds=3, ms=5000)
if a["status"] == "sharp":
    print(a["claim"], sharp(r,a["claim"],a["evidence"],20000))

r = {"box":[[-1,1],[-1,1]], "F":[{"3,0":1},{"0,3":1,"1,0":-1}],
     "uncertainty":[{"1,0":"1/64"},{}]}
print(replay_envelope(r,joint(r)["evidence"]))  # (1/2,1/2)

r = {"box":[[-1,1]], "F":[{"1":1}], "noise":["1/8"],
     "uncertainty":[{"0":"1/4"}]}
print(bracket_check(r,"blind",bracket(r,steps=10)))
```

Each polynomial maps comma-separated nonnegative exponent vectors to integer or rational-string coefficients. Uncertainty entries give independent symmetric coefficient radii including terms absent from the nominal map. Noise entries bound absolute measurement errors. Omitted arrays default to zero. This uses the base observation format of the original nonlinear verifier. The optional `extend(request, legacy)` accepts a module implementing its build and verify functions. It retains the original result and delegates requests with instruments or other legacy fields entirely to that module. The standalone verifier needs no earlier source.

## Meaning of evidence

- A radius query asks whether the risk is at most the stated threshold. A zero threshold with zero noise tests injectivity in fixed mode and cross-calibration identifiability in blind mode. With noise a witness can be an indistinguishable pair with distinct outputs.
- A bound query uses keys mode, p, q, C and tests D^q ≤ C G^p globally, independent of noise. C is the powered constant. A witness refutes the proposed bound only. A sharp certificate additionally verifies polynomial curves with matching orders. The search for a rate removes measurement noise from the request before making a zero-threshold claim. Replay that claim on the same zero-noise request.
- Witness values list both states followed by the coefficient deviations in row order and sorted exponent order. Blind mode gives both deviation vectors within each row. An algebraic value stores ascending polynomial coefficients and a one-based real-root index. Arc values use the same variable order with degree + 1 coefficients per variable, constant first.
- A joint certificate lists intervals for each coordinate. The checker validates outer containment. A loose interval can be valid. Only equal endpoints certify an exact value. For cusp evidence use families.cusp with the exact domain and map of Theorem 4.
- Z3 searches with explicit parameters. cvc5 independently decides universal claims after coefficient elimination. This trusts both the shared parser and the replay backend. It is not a proof-assistant kernel. A replay exception must be treated as rejection or failed verification. Timeouts give no certificate. Finite rate searches may certify separation without finding the optimal rate. Run untrusted inputs with external resource limits.
