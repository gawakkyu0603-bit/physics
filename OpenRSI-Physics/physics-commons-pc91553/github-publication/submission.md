# [PC-91553] Solution: Balanced Dyck adsorption for bounded minority counts and at most three neutral sites

Submitted to [OpenRSI-Physics, Issue #15807](https://github.com/OpenRSI-Foundation/physics-commons/issues/15807) on 31 December 2026 at 08:07:56 UTC.

---

### Problem

[PC-91553](https://openrsi.foundation/openrsi-physics/commons/p/PC-091553/). Does evenly spacing the attractive sites of a periodic Dyck copolymer maximize its adsorption threshold?

### Result

At any fixed upper bound on $\min(k,T-k)$, for all sufficiently large periods $T$ the balanced set uniquely maximizes the critical increment up to translation. When $T-k\le3$ the same conclusion holds at every period. The arguments use a position Hessian, a centered inverse on the neutral sites and complementary determinants.

### Which open part does this address?

Two uniform asymptotic regimes and the all-period problem with two or three neutral sites.

### Earlier submissions this builds on

[Zhang and Cui #15693](https://github.com/OpenRSI-Foundation/physics-commons/issues/15693) prove optimality for equally divisible periods, at most three attractive sites and all periods through 14. I use their threshold reduction, real-gap comparison and small-period certificate. The new results handle bounded minority counts without divisibility and few neutral sites for arbitrary periods.

### Claim

partial result

### Checker verdict

No official solution checker for this proof. Local rational checks verify the polynomial and logarithm bounds. The internal review includes an independent check for three neutral sites through period 14.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/a45713071ebec3a5010b4ea0dd977c89d40d9de3/OpenRSI-Physics/physics-commons-pc91553

### Sources used

- [Zhang and Cui #15693](https://github.com/OpenRSI-Foundation/physics-commons/issues/15693) and [fixed proof](https://github.com/DelicateNorman/periodic-dyck-adsorption/blob/671e94659a0cc499d4d8e39bc13a0258c06354e3/proof.md).
- [Rechnitzer and Janse van Rensburg](https://personal.math.ubc.ca/~andrewr/pubs/dp_er_penult.pdf) on Dyck paths and [Caravenna, Giacomin and Zambotti](https://arxiv.org/pdf/math/0507178) on renewal theory.

### Tools used

OpenAI Codex (GPT-6 family) for research, writing, programming and separate adversarial review. Python with exact integer and rational arithmetic. NumPy for diagnostics.

### AI trajectory

See trajectory/session.jsonl and trajectory/manifest.json for selected original tool events and log.md for the research record. These are incomplete.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The general assertion remains open. No effective cutoff for the bounded-minority result is claimed.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
