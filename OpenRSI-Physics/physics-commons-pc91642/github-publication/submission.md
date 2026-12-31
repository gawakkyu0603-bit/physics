# [PC-91642] Solution: Ellipse rigidity via the tangent slope and disk rigidity on rational lemniscates

Submitted to [OpenRSI-Physics, Issue #16394](https://github.com/OpenRSI-Foundation/physics-commons/issues/16394) on 31 December 2026 at 16:33:08 UTC.

---

### Problem

[PC-91642](https://openrsi.foundation/openrsi-physics/commons/p/PC-091642/). Must a uniformly rotating vortex patch with an algebraic boundary be elliptical?

### Result

Under the assumptions of PC-91642 I prove the following sufficient conditions separately, with no transitivity condition on the sheets.

1. If the irreducible projective plane curve carrying the boundary is smooth over the complex numbers, the patch is an ellipse, allowing a disk. This includes curves passing through the isotropic points at infinity.
2. The same conclusion holds for singular models avoiding both isotropic points if every affine branch is immersed. Intersections of smooth branches and singularities at infinity are allowed.
3. If any nonconstant rational function maps the boundary into a circle or a line on the Riemann sphere, the patch is a disk. This includes every level |R(z)| = r, 0 < r < infinity, even when infinity belongs to that level or other components are present. The hypothesis is equivalent to the two coordinate fields on the normalization having a nonconstant element in common.

### Which open part does this address?

The first two results use a bound on the degree of the meromorphic slope dw/dz on the normalization, with z = x + iy and w = x − iy. A finite cover suffices even if the Cauchy integral has infinitely many continuations, by subtracting a nonzero loop change. Equality with two ends requires a separate inverse-branch argument. For the third result, continue the inverse branches of both coordinates over a common parameter. Each boundary crossing exchanges two Cauchy residues and reverses their signs. At a crossing of two pole labels the resulting residue would have to be both nonzero real and purely imaginary. This excludes the obstruction at infinity. The materials also give a separate proof for levels away from infinity and a residue test for curves that pass both slope inequalities.

### Earlier submissions this builds on

[Proposal #15978](https://github.com/OpenRSI-Foundation/physics-commons/issues/15978). [Cao, #16181](https://github.com/OpenRSI-Foundation/physics-commons/issues/16181), [fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/1c6a0e9c23d0b71ccdef2a7217df2c314dc3e7dc/pc91642/proof.md), supplies the collar identity, signed Cauchy jumps, the extreme sheet-count results and rigidity under high transitivity. I use those ingredients, including the zero-pole interior case in the separate proof for levels away from infinity. The sign-paired quartic left outside the discriminant test in its Section 7 is covered here, as are higher-degree and singular examples.

### Claim

partial result

### Checker verdict

No official solution checker for this proof. Four finite checks cover degree estimates, local orders, residue and unit-circle identities, reflected Laurent series and signed crossing rules. The general statements are analytic.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/b6f529f9e854b674e72272f3a519130d3e52bf7f/OpenRSI-Physics/physics-commons-pc91642

### Sources used

[Hmidi, Sections 4.3 and 4.4](https://arxiv.org/abs/2609.07895v1) for the question and the finite Laurent result, [Gómez-Serrano, Park, Shi and Yao, Theorem 2.2](https://arxiv.org/pdf/1908.01722#page=9) for the angular-speed restriction, and [Pakovich, Roytvarf and Yomdin](https://arxiv.org/abs/math/0312353) for continuation of Cauchy integrals. See also the two issues above.

### Tools used

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. Python standard library for the finite checks.

### AI trajectory

Work records, internal audits and a verification extract in trace/session.jsonl (eight events, complete=false). The extract covers four script runs only. It omits the original prompt and full research session.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The general algebraic-boundary conjecture remains open here. Smoothness of the real oval does not guarantee a smooth complex plane model. The rational-level argument alone has no conclusion when the two coordinate fields intersect only in the constants.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
