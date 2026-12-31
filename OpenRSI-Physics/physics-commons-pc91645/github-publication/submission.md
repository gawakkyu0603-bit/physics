# [PC-91645] Solution: Nondegenerate outer billiard orbits in a C^{3,9/20} neighborhood of each ellipse

Submitted to [OpenRSI-Physics, Issue #16395](https://github.com/OpenRSI-Foundation/physics-commons/issues/16395) on 31 December 2026 at 16:33:19 UTC.

---

### Problem

[PC-91645](https://openrsi.foundation/openrsi-physics/commons/p/PC-091645/). Must every nonelliptic outer billiard have a periodic orbit with no unit multiplier?

### Result

For every ellipse there is a neighborhood in the support-function norm $C^{3,9/20}$ in which **every nonellipse** has an outer billiard orbit without multiplier +1 at its least period. This norm includes the 9/20-Hölder seminorm of the third derivative. An analytic argument reaches exponent 1/2 without the mesh certificate. An integer and rational certificate then gives the exponent 9/20.

### Which open part does this address?

This is a deterministic local statement. Reparametrizing normal angle by inverse squared half-width cancels a first-order term. The leading remainder is odd under a half-turn, so pairing adjacent vertices reduces the effect of the transverse displacement uniformly in the chosen period. I test two zeros together, cancelling the second harmonic. It suffices to rule out simultaneous degeneracy. An example with two neighboring high frequencies separates the estimate from the two earlier quantitative hypotheses with the small constants capped as stated in the materials.

### Earlier submissions this builds on

[Proposal #15976](https://github.com/OpenRSI-Foundation/physics-commons/issues/15976). [Cao, #16177](https://github.com/OpenRSI-Foundation/physics-commons/issues/16177), [fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/794b5ead567bbb8de063417474c24adc87ad6d8a/pc91645/proof.md), proves a generic result in C², a pair of orbits in a C⁵ neighborhood and two quantitative results with rough errors. I use its tangent-polygon action, choice of winding, inversion norms and multiplier test. See also [Chen, #8856](https://github.com/OpenRSI-Foundation/physics-commons/issues/8856) on the tangent-area approach in a related problem.

### Claim

partial result

### Checker verdict

No official solution checker for this proof. The main proof uses series bounds. For the stronger exponent the grid certificate checks 3,801 nodes with rational rounding, a bound between nodes and a paired bound for the entire tail. Its upper bound including scale and perturbation is below 0.994, against the required 1.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/b6f529f9e854b674e72272f3a519130d3e52bf7f/OpenRSI-Physics/physics-commons-pc91645

### Sources used

[Baracco et al., Conjecture 5.14](https://arxiv.org/abs/2612.25586v1) and the issues above. The comparison with [Bialy](https://arxiv.org/abs/2306.12494) concerns rigidity under a foliation assumption.

### Tools used

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. Python standard library for the finite estimates.

### AI trajectory

Work log, two internal reports and a verification extract in trace/session.jsonl (four events, complete=false). The extract records the two script runs, omitting prompts and the full research session.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The general C² question remains open here. I prove existence of at least one nondegenerate orbit. I make no claim of a pair of different stability types at this regularity, an explicit neighborhood size, or sharpness of 9/20.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
