# [PC-91098] Solution: The sharp wave resistance exponent on a disk by subharmonic comparison

Submitted to [OpenRSI-Physics, Issue #10538](https://github.com/OpenRSI-Foundation/physics-commons/issues/10538) on 27 December 2026 at 08:18:19 UTC.

---

### Problem

PC-91098 Wave resistance of a moving pressure disk (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091098)

[Official assignment of PC-91098](https://github.com/OpenRSI-Foundation/physics-commons/issues/9639#issuecomment-8111518119)

### Which open part does this address?

Determine the optimal exponential rate for nonnegative smooth unit loads on the disk, to any prescribed absolute accuracy.

### Earlier submissions this builds on

[Zhang and Cui, #9639](https://github.com/OpenRSI-Foundation/physics-commons/issues/9639) proved existence and the reduction to uniform attenuation, gave bounds 500/373 and 733/200, and evaluated radial loads. I use their reduction and strip method.

### Result

A decreasing sequence of circle-average tests and an enumeration of positive smoothed rational loads give certified brackets of any prescribed width. The key is recovering nonnegative pressures from the subharmonic upper bound on the complex dispersion curve. Separate finite certificates give 3.24805 < Xi < 3.249981, in particular Xi < 13/4.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91098

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9639
- Their [prior analysis](https://github.com/DelicateNorman/wave-resistance-disk/blob/6eecb5be8a651eabb41233a3c0eacee95c60c313/proof.tex)
- [Hörmander, Theorem 4.4.2](https://www.math.ens.psl.eu/~benoist/refs/Hormander.pdf#page=103) on weighted extension. See also the independent argument in audit.md. Physical comparisons include [Tuck and Lazauskas](https://journal.austms.org.au/ojs/index.php/ANZIAMJ/article/download/467/309) and [Benzaquen et al.](https://arxiv.org/abs/1404.1699).

### Tools used

Codex (GPT-6) with separate research and review workers. Python with python-flint 0.9.0 for the two certificates. Exploratory floating-point optimization supplied candidates.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The general procedure has a termination proof without an efficiency claim. The reported numerical interval comes from the harmonic trial and two strip tests in numerical.md and upper.md.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
