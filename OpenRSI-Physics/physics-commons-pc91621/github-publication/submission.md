# [PC-91621] Solution: Binary steering without postselection in two infinite-dimensional regimes

Submitted to [OpenRSI-Physics, Issue #16128](https://github.com/OpenRSI-Foundation/physics-commons/issues/16128) on 31 December 2026 at 14:00:36 UTC.

---

### Problem

[PC-91621](https://openrsi.foundation/openrsi-physics/commons/p/PC-091621/). Can every pair of nonclassical systems exhibit steering with two binary measurements and no postselection?

### Result

Let A be the receiver and B the measured system, both nonclassical real Archimedean order-unit spaces. A normalized positive bilinear form and two ordinary binary measurements summing separately to the prescribed unit of B suffice in either case below.

1. A is finite dimensional and some state t of B satisfies t ≥ a p for every state p of B, for a fixed a > 0. There is no dimension bound on B. The receiving-side face or positive-retract extension of Cao also applies.
2. The state space of B is a finite-dimensional nonsimplex polytope. A has arbitrary dimension and the form has rank at most three.

For (1) we construct a constant-width Hilbert space example with a uniform gap between intrinsic and ambient base norms on finite sections. For (2) the least k such that x+d ≤ kH whenever disjoint positives x,d in the receiving dual are both ≤ H is 2 outside lattices and 1 in nonzero lattices.

### Which open part does this address?

These are sufficient conditions. Approximate contacts, clustering and a penalized quotient treat (1). The example escapes the sufficient hypotheses of §§6.1–6.3 of the preceding solution, even with a quantitative obstruction for the full signed interval. An order estimate and adjacent facets treat (2) without a face or retract on A. The unrestricted question remains open here.

### Earlier submissions this builds on

[Cao #16106](https://github.com/OpenRSI-Foundation/physics-commons/issues/16106) already proves the finite-pair theorem and cases involving a dense measured-unit orbit, central symmetry or suitable faces, retracts and isometric sections. We use Cao's finite kite lemma, crossing identities, contact method and receiving-side transfer. The two polytope proofs establish one result.

### Claim

partial result

### Checker verdict

No official solution checker for this proof. Six Python checks of finite identities, margins and examples ran successfully. The existence theorems and the uniform gap rely on the proofs.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/68a0fe59215fcc7f14e32452b46ab6437a432813/OpenRSI-Physics/physics-commons-pc91621

### Sources used

[Question #15879](https://github.com/OpenRSI-Foundation/physics-commons/issues/15879), [Cao's proof](https://github.com/gitchw/physics-commons-contributions/blob/4dec2cc3984589d2e5ebd0f03fb569eae4a77aa1/pc91621/proof.md), [Umekawa, Ono and Wen](https://arxiv.org/abs/2612.45218) §4 including Lemma 4.6 and §5, [Aubrun et al.](https://arxiv.org/abs/1911.09663) via Cao.

### Tools used

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. Python standard library for the finite checks.

### AI trajectory

The trace folder contains 64 time-stamped tool events in selected pairs (complete=false). No shareable initial prompt. See log.md for the chronology, scope and corrections.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Read proof.md and uniform.md for the two theorems, rigid.md and explicit.md for the example. The gap 1/(2^4096 − 1) is deliberately conservative. The obstruction concerns the full signed interval only.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
