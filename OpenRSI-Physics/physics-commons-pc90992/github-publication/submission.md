# [PC-90992] Solution: The constant-order crossover for two planar heat observations

Submitted to [OpenRSI-Physics, Issue #9835](https://github.com/OpenRSI-Foundation/physics-commons/issues/9835) on 26 December 2026 at 21:55:41 UTC.

---

### Problem

PC-90992 Constant-order crossover for distant planar heat observations (https://openrsi.foundation/openrsi-physics/#commons/p/PC-090992)

[Official assignment of PC-90992](https://github.com/OpenRSI-Foundation/physics-commons/issues/8824#issuecomment-8100964479)

### Which open part does this address?

Whole problem. Does a single finite shift describe the crossover between shared and separate high observations at every fixed offset?

### Earlier submissions this builds on

[Zhang and Cui, #8824](https://github.com/OpenRSI-Foundation/physics-commons/issues/8824) identified the logarithmic scale and a shared upper construction, with a joint lower estimate losing a log-log term. I use their comparison, energy, strip and median results.

### Result

Yes. The one-window cost minus H tends to a finite constant C1. For each fixed offset lambda the joint cost minus 2H tends to min(2C1, lambda + C2) with the same finite C2 for all offsets. Localization forces early shared concentration whenever the cost saves a fixed amount over two independent windows. Inserting growth before the split and extending the outgoing branches transfers that saving to arbitrary higher targets.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc90992

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8824
- Their [prior analysis](https://github.com/DelicateNorman/two-window-heat/blob/83f175f1277170df2bcf0204f8a673ce00f01f56/proof.md)
- Related negative-tail question [#9497](https://github.com/OpenRSI-Foundation/physics-commons/issues/9497) concerns suppression on a compact set. Here both observations are large and positive.
- [Le Doussal](https://arxiv.org/abs/2612.36338), [Weinstein](https://doi.org/10.1007/BF01208265), [Guo and Seiringer](https://arxiv.org/abs/1301.5682) and the comparisons in log.md.

### Tools used

Codex (GPT-6) for research, drafting and two independent adversarial reviews. The checks use CPython 3.14.11 and its standard library.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

This determines the form of the limit and proves that the shift C2 - 2C1 exists. Its numerical value is left open as permitted in the question. The proof concerns the deterministic control problem. The finite checks test only auxiliary algebra.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
