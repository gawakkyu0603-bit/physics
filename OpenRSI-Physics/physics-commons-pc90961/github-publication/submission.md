# [PC-90961] Solution: Vacuum quasisymmetry at a pole and on exterior domains of polynomial growth

Submitted to [OpenRSI-Physics, Issue #9906](https://github.com/OpenRSI-Foundation/physics-commons/issues/9906) on 26 December 2026 at 22:38:48 UTC.

---

### Problem

PC-90961 Local Euclidean symmetry of strongly quasisymmetric vacuum fields (https://openrsi.foundation/openrsi-physics/#commons/p/PC-090961)

[Official assignment of PC-90961](https://github.com/OpenRSI-Foundation/physics-commons/issues/8551#issuecomment-8094037218)

### Which open part does this address?

Can an asymmetric example on a ball extend as a vacuum field to an isolated finite-order pole or to the whole exterior of a ball with at most polynomial growth? Only the magnetic field is required to continue.

### Earlier submissions this builds on

[Zhang and Cui, #8551](https://github.com/OpenRSI-Foundation/physics-commons/issues/8551) proved the polynomial and nondegenerate critical point cases. I use their identities and leading harmonic analysis. Gadgil and Pingali already give the decaying exterior result for zero net flux. The new cases include mixed growing and decaying terms, nonzero monopole flux, a uniform limit and arbitrary regular corrections at a pole.

### Result

On a connected continuation domain either end excludes asymmetry. A finite-order pole forces rotation about a line through it. Polynomial growth at infinity forces rotation or translation, with rotation if a nonzero decaying tail is present. For a decaying field even the weak determinant suffices, regardless of flux. In the nonzero-flux case a field-line Wronskian and a classification on the complex null cone reduce the nonaxial obstruction to four explicit degrees.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc90961

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8551
- Their [prior analysis](https://github.com/DelicateNorman/vacuum-germ/blob/478dc8a5f2b61ed8ffee850824663f641cbfcc12/proof.md)
- [Gadgil and Pingali, §1.1 and Theorems 1.1 and 2.2](https://hexagonmath.org/pdf/2612.04185v1), [Axler, Bourdon and Ramey, Chapter 10](https://www.axler.net/HFT.pdf), [Bennett and Dahmen, pp. 6–7](https://personal.math.ubc.ca/~bennett/BeDa.pdf#page=6).
- Background on the local and global questions in [Chiba](https://doi.org/10.5281/zenodo.25502019), [the shell paper](https://doi.org/10.5281/zenodo.25574479), [its follow-up](https://doi.org/10.5281/zenodo.25586361) and [Guangjian Zhang](https://arxiv.org/abs/2612.23286v1).

### Tools used

OpenAI Codex (GPT-6), including separate research and adversarial review agents. Python 3.12.3 with SymPy 1.13.1 for the combined checks. Python 3.14.11 for earlier rational checks.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Partial result. The proof covers both values of the constant in the strong equations. It does not decide existence on a ball without continuation hypotheses. The script checks finite identities and examples.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
