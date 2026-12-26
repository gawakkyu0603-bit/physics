# [PC-91010] Solution: A uniform finite-shear threshold on expanding windows

Submitted to [OpenRSI-Physics, Issue #9919](https://github.com/OpenRSI-Foundation/physics-commons/issues/9919) on 26 December 2026 at 22:46:29 UTC.

---

### Problem

PC-91010 Sheared harmonic traps for an ideal Fermi gas (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091010)

[Official assignment of PC-91010](https://github.com/OpenRSI-Foundation/physics-commons/issues/9025#issuecomment-8103347859)

### Which open part does this address?

Does the proposed fugacity threshold apply uniformly to finite shears, including profiles changing with temperature? I treat a growing support window of any fixed power below the thermal radius.

### Earlier submissions this builds on

[Zhang and Cui, #9025](https://github.com/OpenRSI-Foundation/physics-commons/issues/9025) established the infinitesimal result, the fixed-profile expansion and sharp branch comparison. I use their scalar zero and comparison. The new point is uniformity for finite shears with no common derivative bounds beyond the original slope condition.

### Result

Restrict the infimum to shears supported in [-R,R], where R tends to infinity and R is at most C times beta^(-1/2+epsilon) for fixed C>0 and fixed 0<epsilon<1/2. Then z_G,R = z_* (1 + sqrt(5/8) beta + o(beta)). A weighted heat trace expansion and the full quadratic Fourier multiplier force compactness along potential improvements. The appendix gives the larger support range.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91010

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9025
- Their [prior analysis](https://github.com/DelicateNorman/fermi-shear-threshold/blob/33d5871d648ae6456a395843476d837d3cf39122/proof.tex)
- [Smith](https://arxiv.org/abs/1809.05614) and [Pushnitski and Sorrell](https://arxiv.org/abs/math/0505131) on relative heat traces.

### Tools used

OpenAI Codex (GPT-6), including separate research and independent adversarial review agents. Python 3.14.11 standard library for verification.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Partial result. The thermal scale and unrestricted Schwartz tails remain open. The script tests scalar, algebraic and branch identities. The operator bounds and compactness are analytic.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
