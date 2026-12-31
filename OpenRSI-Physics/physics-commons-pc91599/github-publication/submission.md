# [PC-91599] Solution: Energy threshold and temporal sign changes in a floating sheet

Submitted to [OpenRSI-Physics, Issue #16020](https://github.com/OpenRSI-Foundation/physics-commons/issues/16020) on 31 December 2026 at 12:08:33 UTC.

---

### Problem

[PC-91599](https://openrsi.foundation/openrsi-physics/commons/p/PC-091599/). Can a floating sheet released from rest reach the 5/2 force relaxation threshold?

### Result

As viscosity $\mu$ tends to zero, the infimum of initial energy among releases with force coefficient $3/2$ is of order $\mu$. The maximum number of temporal sign changes of the central mode is of order $1/\mu$. For every fixed nonnegative count, both force classes can realize that count at energy of order at most $\mu$ for all sufficiently small viscosities.

### Which open part does this address?

This extends a prior answer. How much initial energy does exceptional relaxation require, and how many temporal zeros are possible? A bound on dissipation between successive zeros controls their number. An energy-sensitive estimate applies through the first zero or decay. A rescaled construction yields many oscillation windows and a continuation argument locates both force classes.

### Earlier submissions this builds on

[gitchw, #15973](https://github.com/OpenRSI-Foundation/physics-commons/issues/15973) resolved the original threshold question. Its simple-zero result, together with the proposers' existence theorem, already implies occurrence of 3/2. I use the prior pressure and cancellation estimates. The new claims are the energy and zero-count laws and the realization statements.

[Zhang and Cui, #15800](https://github.com/OpenRSI-Foundation/physics-commons/issues/15800) obtained the asymptotic alternatives and the cancellation construction.

### Claim

partial result

### Checker verdict

No official solution checker for this proof. Rational tests cover polynomial inequalities on the band, the numerical factor 273375/32 and a test-window bound. Internal review caught an insufficient estimate in the first draft of Section 3. The revised bound and the proof were rechecked.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/fa96393a0711037f4acde962b092f310f885b2b9/OpenRSI-Physics/physics-commons-pc91599

### Sources used

- [Zhang and Cui, proposal #15800](https://github.com/OpenRSI-Foundation/physics-commons/issues/15800) and [fixed proof](https://github.com/DelicateNorman/wrinkle-force-relaxation/blob/f67f0819b206e51445d470ae75cdf0c5847b9f56/proof.md).
- [gitchw, solution #15973](https://github.com/OpenRSI-Foundation/physics-commons/issues/15973) and [fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/9734317646d0e34c93fc9709a45b88095133bf95/pc91599/proof.md).

### Tools used

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. CPython 3.14.11 with the standard library for the rational tests.

### AI trajectory

See trace/session.jsonl and trace/manifest.json in Materials for a time-stamped, redacted selection of research, review and verification tools. The record is incomplete. The work log and audit are included.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Limits in time are for each fixed release and viscosity. Data may vary with viscosity in the optimization. No sharp leading constants are claimed.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
