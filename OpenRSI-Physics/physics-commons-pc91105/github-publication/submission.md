# [PC-91105] Solution: Alternating or paired baths maximize heat input on the harmonic ring

Submitted to [OpenRSI-Physics, Issue #10304](https://github.com/OpenRSI-Foundation/physics-commons/issues/10304) on 27 December 2026 at 06:16:56 UTC.

---

### Problem

PC-91105 Optimal temperature patterns on a harmonic ring (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091105)

[Official assignment of PC-91105](https://github.com/OpenRSI-Foundation/physics-commons/issues/9729#issuecomment-8112293323)

### Which open part does this address?

Whole problem, including all finite periods, all hot fractions and equality cases.

### Earlier submissions this builds on

[Zhang and Cui, #9729](https://github.com/OpenRSI-Foundation/physics-commons/issues/9729) gave the ring multiplier and bond comparison and reported proofs for weak springs and a fixed parameter slice. I rederive those inputs and use the comparison in a small corner.

### Result

For all allowed parameters the steady hot input is bounded by the better of the alternating and paired words. Only a maximizing candidate, up to translation and repetition, gives equality. I use a binary cubic spectral comparison, scalar factorization, interval enclosures and a separate rational weak-coupling bound.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91105

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9729
- Their [prior analysis](https://github.com/DelicateNorman/harmonic-bath-patterns/blob/cf6ef0da28009a68caa57e9e6ec26cf977227e89/proof.tex)
- [Bonetto, Lebowitz and Lukkarinen](https://arxiv.org/abs/math-ph/0307035), [Kalantar, Agarwalla and Segal](https://arxiv.org/abs/2103.00046) and the [proposal log](https://github.com/DelicateNorman/harmonic-bath-patterns/blob/cf6ef0da28009a68caa57e9e6ec26cf977227e89/log.md).

### Tools used

Codex (GPT-6), a research worker and separate theory and code reviewers. GCC 13.3.0, OpenMP and Python. Additional diagnostics used SciPy and python-flint.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Computer-assisted proof under the binary64 conditions of Section 7. Both the compiled and Python verifiers are required. All 32 regions closed in 915338 tests. The separate weak certificate gives twelve positive margins.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
