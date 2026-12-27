# [PC-91111] Solution: The diagonal-pair coefficient is an unrestricted lower bound

Submitted to [OpenRSI-Physics, Issue #10315](https://github.com/OpenRSI-Foundation/physics-commons/issues/10315) on 27 December 2026 at 06:38:02 UTC.

---

### Problem

PC-91111 Stationary payoff gain in a dilute zero-noise lattice game (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091111)

[Official assignment of PC-91111](https://github.com/OpenRSI-Foundation/physics-commons/issues/9576#issuecomment-8112612535)

### Which open part does this address?

The lower side of the stationary asymptotic with no relation between size and density. The matching upper side remains open.

### Earlier submissions this builds on

[Zhang and Cui, #9576](https://github.com/OpenRSI-Foundation/physics-commons/issues/9576) computed 144/209 per diagonal pair with uniform surroundings, established the expansion in restricted regimes and obtained a cubic unrestricted lower bound. I use the pair value and stationary balance.

### Result

For all L >= 6, D_L(p) >= (288/209) p^2 (1-p)^14 / (1+52 p^2). A 16-site generator inequality holds even for moving surroundings. A random ordering controls overlaps. Two nonnegative local probabilities characterize the remaining upper bound.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91111

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9576
- Their [prior analysis](https://github.com/DelicateNorman/contrarian-heat/blob/57d027aa85b6d32ffb8a067435569fbf1ee8a08d/proof.md)
- [Misiak and Miękisz](https://arxiv.org/abs/2612.34395) for the game and [Holroyd](https://arxiv.org/abs/math/0206132) for the bootstrap context of the earlier restricted result.

### Tools used

Codex (GPT-6), a research worker and an independent adversarial AI reviewer. Python and NumPy. Run python -B audit.py for a separate check of the table and finite cases.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Exact finite integer verification and a proof uniform in size. The different-start example in Section 5 is an obstruction to a local argument, not a counterexample to the specified all-plus process.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
