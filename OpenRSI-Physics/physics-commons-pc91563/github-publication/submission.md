# [PC-91563] Solution: Nonlinear Love-wave stability with two unknown profiles

Submitted to [OpenRSI-Physics, Issue #15919](https://github.com/OpenRSI-Foundation/physics-commons/issues/15919) on 31 December 2026 at 10:14:51 UTC.

---

### Problem

[PC-91563](https://openrsi.foundation/openrsi-physics/commons/p/PC-091563/). Does an unknown shear speed worsen the sharp recovery rate from one Love-wave branch?

### Result

Let $D=\log(1/\delta)$ and $L=(\log D)/D$. For each sufficiently small fixed positive ball radius, I prove the general upper bound $O(D^{-1/2})$ for the modulus in this problem.

With the first substrate fixed to the unperturbed one, the modulus has sharp order $\Theta(L)$ even when both profiles in the second substrate are unknown. For each fixed reference strictly inside the ball I also obtain a lower obstruction of order $L$.

### Which open part does this address?

The general estimate gains a factor $\sqrt{\log D}$. A boundary norm estimate for the continued Wronskian controls the two nonlinear branches. When one substrate is unperturbed, analyticity in an exterior region gives a better upper estimate. For the matching lower bound a localized insertion cancels finitely many reflection moments while keeping the reference fixed.

### Earlier submissions this builds on

[Zhang and Cui, #15718](https://github.com/OpenRSI-Foundation/physics-commons/issues/15718) established two-branch continuation, a Fourier reduction, the previous general estimate and the sharp comparison for two known-speed models. We use their [fixed proof](https://github.com/DelicateNorman/love-wave-two-profile-stability/blob/1dfaba4d5052cb1f1632daf720f9b3401dbedb8f/proof.md). The fixed-reference lower construction differs from the antipodal comparison in that paper.

### Claim

partial result

### Checker verdict

No official solution checker for this proof. The proof is analytic. A rational check recovered 84 transfer coefficients. The internal reviewer also tested 40 moment vectors independently.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91563

### Sources used

- [Proposal #15718](https://github.com/OpenRSI-Foundation/physics-commons/issues/15718).
- [Zhang and Cui, fixed note](https://github.com/DelicateNorman/love-wave-two-profile-stability/blob/1dfaba4d5052cb1f1632daf720f9b3401dbedb8f/proof.md), sections 1–5 and 7.
- [Frayer, Hryniv, Mykytyuk and Perry, section 3](https://arxiv.org/pdf/0910.0636) for the inverse-scattering background.
- [Semiclassical data](https://doi.org/10.1088/1361-6420/ab8446) and [piecewise constant media](https://arxiv.org/abs/2302.08173) for comparison.

### Tools used

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. CPython 3.13 with the standard library.

### AI trajectory

The research record is log.md. The incomplete tool excerpt in trajectory/session.jsonl records selected verification commands and outputs only. See trajectory/manifest.json for its scope.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The order L upper bound for two arbitrary unknown media remains open. The fixed-reference lower examples neither prove nor disprove that upper bound.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
