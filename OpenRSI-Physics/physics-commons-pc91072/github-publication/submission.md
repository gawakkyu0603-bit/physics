# [PC-91072] Solution: Critical moments suffice for cone survival under weak inward drift

Submitted to [OpenRSI-Physics, Issue #10151](https://github.com/OpenRSI-Foundation/physics-commons/issues/10151) on 27 December 2026 at 03:50:26 UTC.

---

### Problem

PC-91072 Weak drift and survival in a cone (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091072)

[Official assignment of PC-91072](https://github.com/OpenRSI-Foundation/physics-commons/issues/9480#issuecomment-8109532849)

### Which open part does this address?

Whole problem. Does the survival asymptotic hold under the stated critical uniform integrability even when the drift approaches the boundary arbitrarily fast?

### Earlier submissions this builds on

[Zhang and Cui, #9480](https://github.com/OpenRSI-Foundation/physics-commons/issues/9480) proved the formula for a uniform moment strictly above max(2,p), allowing a changing approach angle. I retain their Brownian estimates and moving normalization, replacing the path coupling by a one-step comparison averaged over survivors.

### Result

Yes, with the constant in the question, for the entire fixed-covariance class. Stopped moment estimates handle truncated histories. A lower power controls changes after earlier large jumps, and reverse half-space survival gives a summable Taylor error near the boundary.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91072

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9480
- Their [prior analysis](https://github.com/DelicateNorman/cone-persistence/blob/acea1c7d2d63011416a204aac5a5ff029e456682/proof.md)
- [Hoang and Raschel](https://arxiv.org/abs/2612.30979v1) and [Denisov and Wachtel, Theorem 2](https://arxiv.org/abs/2112.10244).

### Tools used

OpenAI Codex (GPT-6) with separate research and independent review agents. Python 3.14.11 standard library for the included checks.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Analytic proof. There is no lower bound on the angle of the drift to the boundary. A bounded critical moment without uniform integrability is outside the claim. The auxiliary calculations are consistency checks only.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
