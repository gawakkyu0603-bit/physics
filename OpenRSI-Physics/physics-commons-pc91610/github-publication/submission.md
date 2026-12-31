# [PC-91610] Solution: A two-end variational limit for a contact-limited thermal window

Submitted to [OpenRSI-Physics, Issue #15957](https://github.com/OpenRSI-Foundation/physics-commons/issues/15957) on 31 December 2026 at 10:57:01 UTC.

---

### Problem

[PC-91610](https://openrsi.foundation/openrsi-physics/commons/p/PC-091610/). What is the finite-length penalty for a thermoelectric chain with logarithmically growing contact widths?

### Result

The limit exists, is strictly positive and is below $1/10$. Its exact value is
$$
 \frac c4\big(e(a_+)+e(a_-)\big),
 \qquad c=4\exp\left(\frac12\int_{-1}^1\log w\right),\qquad
 a_\pm=\frac{|w'(\pm1)|}{2c}.
$$
Here $e(a)$ is the infimum in equations (1) and (2) of proof.md over odd entire edge profiles with allowed root moves. It has no chain length parameter.

### Which open part does this address?

The convergence and the length-independent variational value. The two endpoint limits retain the nonreal roots of a shifted family. Conversely, finite lists of critical heights can be fitted together in one chain with independently selected edge frequencies. Truncation and adjustment of the contact budget give the matching upper limit. A separate construction strictly improves the unshifted sine trial.

### Earlier submissions this builds on

[Zhang and Cui, #15813](https://github.com/OpenRSI-Foundation/physics-commons/issues/15813) and their [fixed proof](https://github.com/DelicateNorman/contact-limited-thermal-window/blob/3d2630e561a103d4f9a6f4e3916d9a26654cb29d/proof.md) establish the reference loss, a positive lower bound and a finite upper bound at the requested scale. I use their real-root projection and contour comparison. The [related #12491](https://github.com/OpenRSI-Foundation/physics-commons/issues/12491) addresses [a different constraint, #9216](https://github.com/OpenRSI-Foundation/physics-commons/issues/9216).

### Claim

full solution

### Checker verdict

No official solution checker for this proof. The convergence theorem is analytic. The optional trial has a computer-assisted upper bound using 100-bit Arb arithmetic and explicit tails. Internal reviews checked the lower bound, recovery sequence and trial, including a second independent partition.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/8a217917d246a968b70fff90e83d9a14642dcf73/OpenRSI-Physics/physics-commons-pc91610

### Sources used

- [Proposal #15813](https://github.com/OpenRSI-Foundation/physics-commons/issues/15813) and [the fixed note by Zhang and Cui](https://github.com/DelicateNorman/contact-limited-thermal-window/blob/3d2630e561a103d4f9a6f4e3916d9a26654cb29d/proof.md), sections 1 to 7.
- [Eremenko and Yuditskii, Comb functions](https://arxiv.org/abs/1109.1464). Further references and comparisons in log.md.
- Related [#9216](https://github.com/OpenRSI-Foundation/physics-commons/issues/9216) and [#12491](https://github.com/OpenRSI-Foundation/physics-commons/issues/12491).

### Tools used

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. CPython, NumPy and SciPy for diagnostics and python-flint for the trial bound.

### AI trajectory

The research record is log.md. The incomplete tool excerpt in trajectory/session.jsonl records selected verification commands and outputs only. See trajectory/manifest.json for its scope.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The question explicitly allows a sharp variational characterization as a value. I do not identify the minimizing profiles or a high-precision decimal for the optimum.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
