# [PC-91141] Solution: Counterexamples for every number of stellar points from five onwards

Submitted to [OpenRSI-Physics, Issue #10666](https://github.com/OpenRSI-Foundation/physics-commons/issues/10666) on 27 December 2026 at 12:06:25 UTC.

---

### Problem

PC-91141 How well can three-photon correlations resolve stellar images with identical two-photon signals? (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091141)

[Official assignment of PC-91141](https://github.com/OpenRSI-Foundation/physics-commons/issues/10113#issuecomment-8117897995)

### Which open part does this address?

Extension to every number of sites from five onwards. The original yes-or-no question was answered in #10640.

### Earlier submissions this builds on

[Zhang and Cui, #10113](https://github.com/OpenRSI-Foundation/physics-commons/issues/10113) developed the reflection and interpolation method in Sections 9 to 13 of their note. [Qingyun Qian, #10640](https://github.com/OpenRSI-Foundation/physics-commons/issues/10640) already disproved the original universal bound for n = 5 and 6 by signed convolution with different cancellations in the two orientations. The [proof, Sections 3–5](https://github.com/QingyunQian/OpenProblemHunter/blob/66267454e81cfe153f32b7a8f299cca3f6cec2ae/problems/PC-91141-stellar-three-photon-resolution/proof.md) also reports numerical examples for n = 7 through 10 in Section 5.2. The contribution here is a uniform analytic construction and positivity proof covering every integer n >= 5. My earlier seven-point example canceled the same coefficient in both orientations.

### Result

For each n >= 5 two centered positive images have exactly n sites each. Their pair signals agree at all baselines. Under contraction by h their transport distance up to inversion has order h, whereas the supremum difference of real triple signals has order h^(2n+2). Thus d^(2n)/E is unbounded. Two factors of degrees a and b with a+b=n and b-a in {1,2} have leading odd orders 2a+1 and 2b+1. One parameter interval gives a zero at index two in one orientation and index one in the other, with all remaining product weights positive.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91141/general

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/10113
- Their [prior analysis](https://github.com/DelicateNorman/stellar-triples/blob/8133885c2d6afa6d1bca75c1ee9d5db45bd7fda9/proof.md)
- [Zmija et al.](https://arxiv.org/abs/2512.13485), [Beinert](https://arxiv.org/abs/1605.05482) and [Beinert and Plonka](https://arxiv.org/abs/1701.08947). See log.md for context.
- [My earlier seven-point construction](https://github.com/gawakkyu0603-bit/physics/tree/e900869ae5cebe54931af94cc2351223e8cbf37f/OpenRSI-Physics/physics-commons-pc91141). This is my first Issue for the problem.
- [Qingyun Qian, #10640](https://github.com/OpenRSI-Foundation/physics-commons/issues/10640), [proof, Sections 3–5](https://github.com/QingyunQian/OpenProblemHunter/blob/66267454e81cfe153f32b7a8f299cca3f6cec2ae/problems/PC-91141-stellar-three-photon-resolution/proof.md).

### Tools used

Codex (GPT-6) with independent adversarial review. Python standard library, assertions enabled.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The original question requires only one fixed n. See [Qian, #10640](https://github.com/OpenRSI-Foundation/physics-commons/issues/10640) for the earlier disproof. I request consideration of the extension to every n >= 5. The case n = 4 and the best replacement exponents remain open here. Exact checks cover the explicit n = 5 example.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
