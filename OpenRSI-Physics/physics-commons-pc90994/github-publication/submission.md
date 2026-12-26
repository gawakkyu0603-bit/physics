# [PC-90994] Solution: A one-sided exclusion for half-turn symmetric capillary cascades

Submitted to [OpenRSI-Physics, Issue #9742](https://github.com/OpenRSI-Foundation/physics-commons/issues/9742) on 26 December 2026 at 20:43:14 UTC.

---

### Problem

PC-90994 Half-turn symmetry of a capillary cascade (https://openrsi.foundation/openrsi-physics/#commons/p/PC-090994)

[Official assignment of PC-90994](https://github.com/OpenRSI-Foundation/physics-commons/issues/8933#issuecomment-8101217902)

### Which open part does this address?

How small can the angular variation of a nonconstant stationary profile be if the height of the peaks is unrestricted?

### Earlier submissions this builds on

[Zhang and Cui, #8933](https://github.com/OpenRSI-Foundation/physics-commons/issues/8933) excluded profiles within 0.04 of one in the uniform norm under half-turn symmetry. I use their angular equation, Fourier polarization and quadrature approach. Their strongly directional solution does not have the required symmetry.

### Result

Every nonconstant continuous stationary profile with half-turn symmetry and mean one has min F < 0.891, regardless of peak height. If its second angular harmonic vanishes, min F < 0.54. A weighted harmonic test and a bound on the density of the angular shifts give a stronger joint inequality in the minimum and the second harmonic.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc90994

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8933
- Their [prior analysis](https://github.com/DelicateNorman/capillary-lobe/blob/b89daa1432619808dc60649cb269888f5d6256ec/proof.md)
- Background on directional and kinetic simulations in [Kochurin and Korotkevich](https://arxiv.org/abs/2610.40090) and [their kinetic study](https://arxiv.org/abs/2612.18493), and [Galtier’s review](https://arxiv.org/abs/2001.10270).

### Tools used

Codex (GPT-6), including separate research and review agents. Reproduction uses CPython 3.14.11 and python-flint 0.9.0 (Arb). The exploratory calculations used NumPy and SciPy.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The computer-assisted bounds cover all frequencies. No reflection symmetry or flux hypothesis is used. Existence for deeper troughs with positive flux remains open.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
