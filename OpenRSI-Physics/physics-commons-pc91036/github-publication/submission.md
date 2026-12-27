# [PC-91036] Solution: Uniqueness of the optimal thin scattering screens by spectral interpolation

Submitted to [OpenRSI-Physics, Issue #10110](https://github.com/OpenRSI-Foundation/physics-commons/issues/10110) on 27 December 2026 at 02:23:08 UTC.

---

### Problem

PC-91036 Uniqueness of the optimal thin scattering screens (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091036)

[Official assignment of PC-91036](https://github.com/OpenRSI-Foundation/physics-commons/issues/9244#issuecomment-8106844830)

### Which open part does this address?

The full question, for every integer N at least two and every finite positive interval length.

### Earlier submissions this builds on

[Zhang and Cui, #9244](https://github.com/OpenRSI-Foundation/physics-commons/issues/9244) proved full use of sites and width, reflection symmetry, and uniqueness in special regimes. Their comparison and unused-site argument are included with credit. I solve the remaining uniqueness question by interpolating ordered spectra.

### Result

There is exactly one maximizing measure. For a prescribed simple spectrum of trace one I find the minimum required span and prove uniqueness at that span up to translation. The exponential of the minimum span is convex on the ordered trace-one chamber. The half-maximum determinant then selects a unique spectrum, and the allowed span must bind.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91036

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9244
- Their [prior analysis](https://github.com/DelicateNorman/scintillation-screen-optima/blob/307ce74f33be151ed36ae4ffd67d645fb9d64545/proof.tex)
- [Genest, Tsujimoto, Vinet and Zhedanov](https://arxiv.org/pdf/1605.00708) on inverse Jacobi matrices.

### Tools used

OpenAI Codex (GPT-6), with separate research and adversarial review agents. Python 3.14.11 standard library for exact checks.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Analytic proof. The finite exact tests check identities and examples, including nonminimal realizations. No continuum relaxation of the site cap is used.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
