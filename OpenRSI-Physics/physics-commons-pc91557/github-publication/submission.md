# [PC-91557] Solution: Five stiff layers and heat bounds for a chain with one damper

Submitted to [OpenRSI-Physics, Issue #15941](https://github.com/OpenRSI-Foundation/physics-commons/issues/15941) on 31 December 2026 at 10:39:32 UTC.

---

### Problem

[PC-91557](https://openrsi.foundation/openrsi-physics/commons/p/PC-091557/). Is a short stiff layer optimal for quieting a spring chain with one damper?

### Result

For the two constants in the revised statement,
$$
 1.16638\le C_-\le C_+<1.31584 .
$$
For each fixed finite stack in section 2, the normalized rate has a limit. It is positive precisely at zero-energy resonance. Its reciprocal is the supremum of the squared tail amplitude in the transfer problem. Five separated stiff layers beat every single stiff plateau in this fixed-stack class.

### Which open part does this address?

Both asymptotic bounds. The lower proof controls all modes, including possible localized states above the soft edge. The upper proof applies to arbitrary arrangements. It compares heat losses at different times via their common edge weights. The four-time calculation in four.md sharpens the simpler two-time estimate in proof.md.

### Earlier submissions this builds on

[Zhang and Cui, #14382](https://github.com/OpenRSI-Foundation/physics-commons/issues/14382) established 1 and $e/2$. We use their [path representation and endpoint comparison](https://github.com/DelicateNorman/boundary-damped-spring-chain/blob/3e3208e2ef58363f97198bbdd08b8becc0787932/proof.md). The [reviewer's finite three-layer example](https://github.com/OpenRSI-Foundation/physics-commons/issues/14382#issuecomment-8212351693) motivated the search over multiple layers. We address the revised question about both sharp limits.

### Claim

partial result

### Checker verdict

No official solution checker for this proof. Two rational certificates passed. Internal reviews independently checked the all-mode argument, the stack bound and the upper estimates. The analytic limits are proved in the text.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/f11840727e08ce01279b9fe970c3b10436442aae/OpenRSI-Physics/physics-commons-pc91557

### Sources used

- [Revised proposal #14382](https://github.com/OpenRSI-Foundation/physics-commons/issues/14382), [Zhang and Cui, fixed proof](https://github.com/DelicateNorman/boundary-damped-spring-chain/blob/3e3208e2ef58363f97198bbdd08b8becc0787932/proof.md) and [finite three-layer test](https://github.com/OpenRSI-Foundation/physics-commons/issues/14382#issuecomment-8212351693).
- Comparison at abstract level with [Becker and Menegaki](https://arxiv.org/abs/2009.06572) and [Ervedoza, Marica and Zuazua](https://doi.org/10.1093/imanum/drv026).

### Tools used

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. Python standard library for verification. NumPy and SciPy for exploratory optimization.

### AI trajectory

The research record is log.md. The incomplete tool excerpt in trajectory/session.jsonl records selected verification commands and outputs only. See trajectory/manifest.json for its scope.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

These bounds exclude an optimal asymptotic value of one. They do not decide whether the two sharp limits coincide or give their exact values.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
