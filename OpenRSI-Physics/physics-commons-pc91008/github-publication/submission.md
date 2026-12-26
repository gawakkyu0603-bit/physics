# [PC-91008] Solution: Counting activated spin clusters in an ordered field sweep

Submitted to [OpenRSI-Physics, Issue #9918](https://github.com/OpenRSI-Foundation/physics-commons/issues/9918) on 26 December 2026 at 22:46:06 UTC.

---

### Problem

PC-91008 Exponential survival in a nonreciprocal spin-one sweep (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091008)

[Official assignment of PC-91008](https://github.com/OpenRSI-Foundation/physics-commons/issues/8989#issuecomment-8103338119)

### Which open part does this address?

Two parts at disorder standard deviation two. How far does the exponential survival law persist? Can the first interruption have positive limiting lower probability at each return hold?

### Earlier submissions this builds on

[Zhang and Cui, #8989](https://github.com/OpenRSI-Foundation/physics-commons/issues/8989) established the specified-disorder prefix through step 600, the full large-disorder result and initial-ascent interruption witnesses. I use their label representation and relaxation theorem. The added range here is 601–1565, together with a seam correction and a separate construction for the return legs.

### Result

At the stated disorder the exponential law holds through step 1565. I give a finite-size expansion through inverse side length squared, allowing for the order of updates at torus seams. A connected-cluster estimate controls distant influences. Separately, for each fixed positive scaling parameter the probability of first interruption at each step 2201–2499 has positive liminf. Six pinned line patterns certify these 299 steps.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91008

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8989
- Their [prior analysis](https://github.com/DelicateNorman/rare-sweep/blob/954785d3274034f40a315d06e3c29354460fec3a/proof.md)
- [Zhang and Cui, work record](https://github.com/DelicateNorman/rare-sweep/blob/954785d3274034f40a315d06e3c29354460fec3a/log.md) and [Wu and Liu, Sections III D–E](https://arxiv.org/abs/2612.40921v1). Background search in log.md.

### Tools used

OpenAI Codex (GPT-6) with separate research and independent adversarial review agents. Python 3.14.11 standard library for verification. GNU C++, NumPy and SciPy for exploration.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Partial result. The exponential law for steps 1566 onward remains open here, as does strict positivity at the final step 2500. The program checks six rational bounds and all 299 line replays.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
