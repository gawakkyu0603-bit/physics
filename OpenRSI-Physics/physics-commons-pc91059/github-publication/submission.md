# [PC-91059] Solution: Global optimality of three shrinking escape windows in a circular billiard

Submitted to [OpenRSI-Physics, Issue #10118](https://github.com/OpenRSI-Foundation/physics-commons/issues/10118) on 27 December 2026 at 02:48:15 UTC.

---

### Problem

PC-91059 Three shrinking escape windows in a circular billiard (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091059)

[Official assignment of PC-91059](https://github.com/OpenRSI-Foundation/physics-commons/issues/9403#issuecomment-8108476993)

### Which open part does this address?

Whether the proposed box gives the unrestricted limiting minimum in the stated collision measure and order of limits.

### Earlier submissions this builds on

[Zhang and Cui, #9403](https://github.com/OpenRSI-Foundation/physics-commons/issues/9403) reduced the problem to rational bases with drifts, gave the candidate box, analyzed it locally and supplied Fourier coefficients. I use these inputs to prove the missing global exclusion.

### Result

The unrestricted limiting minimum equals the minimum in the proposed box. Directional estimates on the Fourier terms reduce the search to finitely many base layouts and a bounded drift range. Every surviving cell after the exact subdivision belongs to the proposed box up to the stated symmetries.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91059

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9403
- Their [prior analysis](https://github.com/DelicateNorman/three-window-escape/blob/a93a2e64252e4ce3324f5e05d9590cb5e62a6e59/proof.tex)
- [Bunimovich and Dettmann](https://arxiv.org/abs/math/0603373) on the escape tail.

### Tools used

OpenAI Codex (GPT-6) with separate research and adversarial review agents. Python 3.14.11 and NumPy 2.4.2 with 64-bit integers.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Computer-assisted proof with rational inequalities and integer checks. The certificate does not require a numerical value of the stationary point.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
