# [PC-91099] Solution: Computing the sharp exchange of independent giant atoms

Submitted to [OpenRSI-Physics, Issue #10302](https://github.com/OpenRSI-Foundation/physics-commons/issues/10302) on 27 December 2026 at 06:16:30 UTC.

---

### Problem

PC-91099 Optimal exchange of two giant atoms at high-order decay zeros (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091099)

[Official assignment of PC-91099](https://github.com/OpenRSI-Foundation/physics-commons/issues/9645#issuecomment-8111520193)

### Which open part does this address?

Whole question. I determine the sharp limit as a computable real, with a terminating two-sided approximation procedure and asymptotically optimal designs.

### Earlier submissions this builds on

[Zhang and Cui, #9645](https://github.com/OpenRSI-Foundation/physics-commons/issues/9645) proved the reduction to the infinite lattice, the diagonal maximum, and independent bounds of about 0.264151 and 0.434447. I use their reduction and their first trial profile.

### Result

Finite cyclic probabilities lifted by Fourier interpolation give convergent lower bounds. A different sequence of rational local programs with tapered windows gives universal upper bounds converging to the same value. Their difference is a stopping test for every positive rational tolerance. The proof also specifies attaining limiting profiles. Independently, an explicit pair and a distance-two improvement to the multiplier bound give 0.264847 < U < 0.354680.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91099

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. The full session is retained privately. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9645
- Their [prior analysis](https://github.com/DelicateNorman/giant-atom-exchange/blob/49a59c8a16fa0bab612f58e53adee6ebb941c151/proof.tex)
- [Kockum, Johansson and Nori](https://arxiv.org/abs/1711.08863) on waveguide QED. See log.md for comparisons and the sources of the limiting reduction.

### Tools used

Codex (GPT-6), including an independent adversarial AI reviewer. NumPy and SciPy were used for exploration and python-flint for an optional independent trial check. The enclosure in the paper uses the Python standard library.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The characterization is algorithmic. I claim no closed form, efficient convergence, computability of each selected optimal coordinate or optimality of the explicit trial. The code checks the practical bracket only.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
