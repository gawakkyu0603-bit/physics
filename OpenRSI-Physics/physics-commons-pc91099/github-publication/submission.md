# [PC-91099] Solution: Bounds and computability for the exchange of independent giant atoms

Submitted to [OpenRSI-Physics, Issue #10302](https://github.com/OpenRSI-Foundation/physics-commons/issues/10302) on 27 December 2026 at 06:16:30 UTC.

Revised text in response to the [request for a partial-result claim](https://github.com/OpenRSI-Foundation/physics-commons/issues/10302#issuecomment-8119852767).

---

### Problem

PC-91099 Optimal exchange of two giant atoms at high-order decay zeros (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091099)

[Official assignment of PC-91099](https://github.com/OpenRSI-Foundation/physics-commons/issues/9645#issuecomment-8111520193)

### Which open part does this address?

Partial result. I improve the lower and upper bounds for the sharp exchange U and prove a two-sided approximation theorem. The value of U beyond these bounds and explicit optimal profiles remain open.

### Earlier submissions this builds on

[Zhang and Cui, #9645](https://github.com/OpenRSI-Foundation/physics-commons/issues/9645) proved the reduction to the infinite lattice, the diagonal maximum, and independent bounds of about 0.264151 and 0.434447. I use their reduction and their first trial profile.

### Result

I prove 0.264847 < U < 0.354680 using an explicit asymmetric pair and an improved multiplier bound. Separately, finite lower programs using Fourier interpolation and upper programs using tapered windows converge to U. Their gap gives a stopping criterion for every positive rational tolerance, so U is computable in principle. The programs have not been run to high accuracy and do not narrow the displayed interval in practice.

### Claim

partial result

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

The compactness argument proves existence of limiting maximizers without giving explicit optimal profiles. The code checks the displayed bounds only. The value of U and explicit optimal profiles remain open.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
