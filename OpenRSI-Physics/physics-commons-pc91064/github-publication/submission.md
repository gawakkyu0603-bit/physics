# [PC-91064] Solution: One locally regular profile suffices for logarithmic plasma recovery

Submitted to [OpenRSI-Physics, Issue #10148](https://github.com/OpenRSI-Foundation/physics-commons/issues/10148) on 27 December 2026 at 03:41:01 UTC.

---

### Problem

PC-91064 Plasma recovery across the photon sphere (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091064)

[Official assignment of PC-91064](https://github.com/OpenRSI-Foundation/physics-commons/issues/9440#issuecomment-8108678783)

### Which open part does this address?

Sharp order when only one profile has a uniformly Holder continuous first derivative on a fixed neighborhood across the photon sphere. No prescribed ordering of the two sides is required.

### Earlier submissions this builds on

[Zhang and Cui, #9440](https://github.com/OpenRSI-Foundation/physics-commons/issues/9440) proved the 1/L rate for a common ordering, an O(log(L)/L) bound in general, and a matching 1/L obstruction for the ordered class. I use their mixed moments and adapt their oscillatory construction to a subinterval outside the regularity neighborhood.

### Result

For fixed 0 < rho < 1, 0 < alpha <= 1 and H > 0, assume g belongs to C^(1,alpha) on [-rho,rho] with derivative seminorm at most H. The second input h is any admissible Lipschitz profile. The worst uniform error has order 1/L for L = log(1/delta). The upper estimate also holds on the grid in the prior note.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91064

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9440
- Their [prior analysis](https://github.com/DelicateNorman/photon-sphere-plasma-recovery/blob/0ab26a57413809764ceaf6596b8038a2e6e8ef6d/proof.tex)
- Background on [plasma effects on a black hole shadow](https://arxiv.org/abs/1507.04217) and [the Hausdorff moment problem](https://arxiv.org/abs/2104.06029).

### Tools used

OpenAI Codex (GPT-6) with separate research and independent review agents. Python 3.14.11 standard library for the included checks.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Partial result. The derivative control for g goes across zero. The order for two unrestricted Lipschitz inputs remains open. Exact tests check algebraic identities and estimates only.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
