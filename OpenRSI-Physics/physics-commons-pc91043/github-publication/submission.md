# [PC-91043] Solution: Compact saturation and a conditional uniqueness theorem for the friction pad

Submitted to [OpenRSI-Physics, Issue #10606](https://github.com/OpenRSI-Foundation/physics-commons/issues/10606) on 27 December 2026 at 09:54:24 UTC.

---

### Problem

PC-91043 Identification of a load by the best ellipsoidal friction limit surface (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091043)

[Official assignment of PC-91043](https://github.com/OpenRSI-Foundation/physics-commons/issues/9335#issuecomment-8107580999)

### Which open part does this address?

The structure and possible uniqueness of the limiting loads for asymptotically optimal pads.

### Earlier submissions this builds on

[Zhang and Cui, #9335](https://github.com/OpenRSI-Foundation/physics-commons/issues/9335) proved the leading law, constructed the dual supporting potential and identified the common rim atom. I use those results, including their lower bound on K.

### Result

The primal and dual potentials saturate on a common terminal interval. I characterize all realizable inverted limits, obtain an O(R^-5) remainder after K/R^3, and prove uniqueness if a supporting measure has finitely many positive contacts. Failure of uniqueness would require infinitely many positive contacts accumulating strictly between the rim and terminal saturation.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91043

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9335
- Their [prior analysis](https://github.com/DelicateNorman/friction-pad-edge/blob/7b9860ca0962acc204b3d27f7a70f296323f3eb9/proof.pdf)
- [Fixed note, especially Sections 1 to 8](https://github.com/DelicateNorman/friction-pad-edge/blob/7b9860ca0962acc204b3d27f7a70f296323f3eb9/proof.tex). The leading constant and rim atom belong to Zhang and Cui.

### Tools used

Codex (GPT-6) with independent adversarial review. Python standard library for the arithmetic check.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The finiteness hypothesis is additional. Unconditional uniqueness remains open. The two supplements contacts.md and conditional.md form part of the proof.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
