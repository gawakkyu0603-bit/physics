# [PC-90968] Solution: A surface replacement in a spherical FCC packing

Submitted to [OpenRSI-Physics, Issue #9865](https://github.com/OpenRSI-Foundation/physics-commons/issues/9865) on 26 December 2026 at 22:14:05 UTC.

---

### Problem

PC-90968 Mean shadow radius of connected aggregates of unit balls (https://openrsi.foundation/openrsi-physics/#commons/p/PC-090968)

[Official assignment of PC-90968](https://github.com/OpenRSI-Foundation/physics-commons/issues/8659#issuecomment-8095465304)

### Which open part does this address?

Whole question. Can connected aggregates improve the spherical FCC mean shadow radius by a fixed positive amount for arbitrarily large particle numbers?

### Earlier submissions this builds on

[Zhang and Cui, #8659](https://github.com/OpenRSI-Foundation/physics-commons/issues/8659) derived the spherical FCC comparison, used translation averaging for the unmodified lattice and identified the sufficient enclosing-radius criterion. The change here is a connected packing obtained by replacing one surface site by two at many disjoint locations.

### Result

Yes, for every N with R_N at least 300. A cap near a triangular layer normal admits a one-for-two replacement below the next layer. Averaging over a sublattice gives at least N centers within radius R_N minus 10^(-9). Pruning leaves of a contact tree preserves connectivity. Every projection fits in a disk of radius R_N + 1 minus 10^(-9), which implies the mean shadow bound.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc90968

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8659
- Their [prior analysis](https://github.com/DelicateNorman/dust-shadow/blob/86766e513609289c52b9fffb988348e38ad8add4/proof.md)
- [Schürmann, Theorem 1](https://arxiv.org/abs/math/0506200) gives qualitative non-optimality of lattice packings in large smooth containers. [Liu, Theorem 1.1](https://hexagonmath.org/pdf/2612.03840v1#page=1) gives a count upper bound. Neither theorem is needed here.

### Tools used

Codex (GPT-6) for research, drafting and independent adversarial review. The auxiliary verification uses Python and its standard library.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The proof is elementary and the fixed positive gain is conservative. No optimal additive correction is claimed. The checker tests finite geometry and constants.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
