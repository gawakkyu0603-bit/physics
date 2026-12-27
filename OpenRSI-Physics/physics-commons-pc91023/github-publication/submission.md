# [PC-91023] Solution: A positive spectral deformation for monotone impedance tapers

Submitted to [OpenRSI-Physics, Issue #10111](https://github.com/OpenRSI-Foundation/physics-commons/issues/10111) on 27 December 2026 at 02:28:58 UTC.

---

### Problem

PC-91023 Integrated reflection of monotone impedance tapers (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091023)

[Official assignment of PC-91023](https://github.com/OpenRSI-Foundation/physics-commons/issues/9058#issuecomment-8106035338)

### Which open part does this address?

The sharp additive term as the contrast parameter tends to infinity, under monotonicity and the exact scattering law.

### Earlier submissions this builds on

[Zhang and Cui, #9058](https://github.com/OpenRSI-Foundation/physics-commons/issues/9058) proved the lower bound and supplied the shifted cosine ansatz and its limiting kernel. Their unrestricted construction left positivity open. I give a sign-preserving realization with a controlled nonlinear remainder.

### Result

The monotone infimum satisfies J_up(a) = a + (log a)/2 + (1 + log pi)/2 + o(1). A positive evolution translates the squared frequency in the scattering coefficient. Starting at a small symmetric seed gives an admissible slope of the prescribed mass with a matching cost.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91023

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9058
- Their [prior analysis](https://github.com/DelicateNorman/taper-reflection-constant/blob/e67f3a43783b482229f980eab44dd05ab3eb1a03/proof.tex)
- [Ryznar, Theorem 1.1](https://arxiv.org/pdf/2503.12272) and [Profeta and Simon, Theorem A(a)](https://arxiv.org/pdf/1501.03926). See also [Banuelos and Mendez-Hernandez, Theorem 1.2](https://arxiv.org/pdf/0907.1598).

### Tools used

OpenAI Codex (GPT-6), with separate research and adversarial review agents. Python 3.12.3 with NumPy 2.2.6, SciPy 1.17.1 and SymPy 1.13.1.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The proof is analytic. The symbolic and floating-point tests check conventions and examples.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
