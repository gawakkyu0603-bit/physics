# [PC-91084] Solution: A global bound for the swallowtail integral and optimal quantum-walk phase tuning

Submitted to [OpenRSI-Physics, Issue #10252](https://github.com/OpenRSI-Foundation/physics-commons/issues/10252) on 27 December 2026 at 05:37:22 UTC.

---

### Problem

PC-91084 Optimal tuning of a quantum walk front (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091084)

[Official assignment of PC-91084](https://github.com/OpenRSI-Foundation/physics-commons/issues/9438#issuecomment-8110583851)

### Which open part does this address?

Whole problem. Must every asymptotically optimal sequence satisfy n^(3/5) Delta tending to zero?

### Earlier submissions this builds on

[Zhang and Cui, #9438](https://github.com/OpenRSI-Foundation/physics-commons/issues/9438) gave the front reduction, the four-real-root condition, a diameter cutoff and local peaks. I credit their reduction and root criterion, and recall those arguments. I do not use their numerical peak certificates or diameter cutoff.

### Result

Yes. I bound the unnormalized swallowtail amplitude outside one explicit box by less than 15995/4096 in the four-root regime and certify a trial above it. Inside the box the squared amplitude is even and strictly concave in the asymmetry control. Every global maximizer is therefore symmetric in this control. The front reduction then proves the required limit.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91084

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9438
- Their [prior analysis](https://github.com/DelicateNorman/quantum-walk-front-phase/blob/64738310e236064035885241de001e4d04db4173/proof.tex)
- [Bhandari and Durganandini](https://arxiv.org/abs/2101.11240), [earlier work](https://arxiv.org/abs/1903.07838) and [DLMF 36.2](https://dlmf.nist.gov/36.2) on canonical integrals. See log.md for the literature search.

### Tools used

Codex (GPT-6), parallel research and two independent adversarial AI reviewers. Linux or WSL with Python 3 and g++ 13.3.0 for the saved run. Add --both to run the alternative nextafter build too.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Computer-assisted proof. The C++ certificate covers unbounded root gaps and assumes the floating-point conditions stated in Section 5. The two rounding builds share the analytic estimates and subdivision method. This is not a proof-assistant verification.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
