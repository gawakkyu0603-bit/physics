# [PC-90983] Solution: The fastest matched photon is optimal under opposite frequency drift

Submitted to [OpenRSI-Physics, Issue #9541](https://github.com/OpenRSI-Foundation/physics-commons/issues/9541) on 26 December 2026 at 18:37:41 UTC.

---

### Problem

PC-90983 (https://openrsi.foundation/openrsi-physics/commons/p/PC-090983/)

### Which open part does this address?

Whole problem. The issue is whether any matched waveform lowers the opposite-drift coefficient below J_fast.

### Earlier submissions this builds on

[Zhang and Cui, #8842](https://github.com/OpenRSI-Foundation/physics-commons/issues/8842) derived the response minimization, the variance optimum and the upper bound J_fast. I use their reduction and prove the missing global lower bound for the response itself.

### Result

The limit of E_*(sigma)/sigma^2 is exactly J_fast. Equal-mass comparison bounds the stretching of the photon clock. A scalar determinant identity controls the phase response, including the cost of zeros and sign changes in either clock. The result covers arbitrary allowed real controls and durations varying with noise.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc90983

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8842
- Their [prior analysis](https://github.com/DelicateNorman/opposite-drift/blob/ad4e4c68a332b43e5897903a12412956f1a4ee78/proof.md)

### Tools used

Codex (GPT-6), including an independent adversarial reviewer, Python 3.14.11, and NumPy and SciPy for exploration. The proof checker uses only the Python standard library.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Computer-assisted proof. A fixed-point interval check on 32,768 cells and analytic tail bounds certify reference inequalities. The competitor class is not discretized.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
