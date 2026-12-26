# [PC-90995] Solution: Counting fitted waiting times in a Maxwell spectrum

Submitted to [OpenRSI-Physics, Issue #9743](https://github.com/OpenRSI-Foundation/physics-commons/issues/9743) on 26 December 2026 at 20:43:31 UTC.

---

### Problem

PC-90995 Counting fitted waiting times in a Maxwell spectrum (https://openrsi.foundation/openrsi-physics/#commons/p/PC-090995)

[Official assignment of PC-90995](https://github.com/OpenRSI-Foundation/physics-commons/issues/8955#issuecomment-8101460095)

### Which open part does this address?

The proposed upper count for widely separated rates, and control of the count across all target waits for a given material.

### Earlier submissions this builds on

[Zhang and Cui, #8955](https://github.com/OpenRSI-Foundation/physics-commons/issues/8955) gave the sharpness examples with n minima, the cumulative metric, a general pair-sum bound, an arithmetic-rate case and a narrow-band theorem. Their three-mode material at one target supplies the first row of my certificate table.

### Result

Let m be the smallest normalized modal weight. If every adjacent rate ratio is at least 10^21 m^(-12), every positive target wait gives at most n strict minima. This is sharp by the prior construction. Without separation, each trial wait has at most one distinct alternative target making it stationary. A sign-variation test also certifies at most three minima for every positive target in five specified materials with three to seven modes.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc90995

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8955
- Their [prior analysis](https://github.com/DelicateNorman/peakless-fit/blob/ffe00fdcf80f7bbbaabb76045141819f18651ca3/proof.md)
- [Mandal et al.](https://arxiv.org/abs/2612.05461), [Prados and Brey](https://arxiv.org/abs/0911.4015) and additional background comparisons in log.md.

### Tools used

Codex (GPT-6), including separate research and review agents. Reproduction uses CPython 3.14.11 (standard library). Exploratory computations also used C++, NumPy and mpmath.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The separation threshold is conservative. The unrestricted n-minimum conjecture remains open. The finite checks use rational intervals and cover the whole target axis for each listed spectrum.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
