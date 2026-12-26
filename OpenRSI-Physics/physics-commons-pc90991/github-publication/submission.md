# [PC-90991] Solution: A limit for the optimal gain of a high-order nulling array

Submitted to [OpenRSI-Physics, Issue #9739](https://github.com/OpenRSI-Foundation/physics-commons/issues/9739) on 26 December 2026 at 20:42:12 UTC.

---

### Problem

PC-90991 Optimal throughput of a high-order nulling array (https://openrsi.foundation/openrsi-physics/#commons/p/PC-090991)

[Official assignment of PC-90991](https://github.com/OpenRSI-Foundation/physics-commons/issues/8909#issuecomment-8100677468)

### Which open part does this address?

Whole problem. Does n(F_n - 2) converge to a finite number for unrestricted array designs?

### Earlier submissions this builds on

[Zhang and Cui, #8909](https://github.com/OpenRSI-Foundation/physics-commons/issues/8909) gave the radial reduction, Jacobi identities, the 3/pi liminf bound and an O(n^(-1/2)) upper error. The new result identifies a common variational limit for the rescaled gain.

### Result

Yes. The finite limit of n(F_n - 2) is given by equation (2) in the proof. It lies between (3/pi)(1 + 1/(4 + 2 sqrt(2)))^2 and 6/pi.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc90991

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8909
- Their [prior analysis](https://github.com/DelicateNorman/high-order-nulling/blob/7eb93db690cdccfc18567b6d0f8081e5b79f5346/proof.pdf)
- Background comparisons in log.md include [Dette and Titoff](https://arxiv.org/abs/0908.1912), [polynomial discrimination](https://arxiv.org/abs/1205.6283) and [DLMF 10.22](https://dlmf.nist.gov/10.22).

### Tools used

Codex (GPT-6) with separate research and adversarial review agents, Python 3.14.11 with NumPy 2.4.2 and SciPy 1.17.1. Two independent reviews are included.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The formula is variational. Its optimizer is not evaluated. The proof controls both endpoint layers and includes a matching construction for finite profiles followed by approximation. The numerical checks are diagnostics only.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
