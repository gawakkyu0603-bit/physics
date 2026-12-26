# [PC-90964] Solution: Two-flavor neutrino tomography for BV profiles at all but countably many slopes

Submitted to [OpenRSI-Physics, Issue #9572](https://github.com/OpenRSI-Foundation/physics-commons/issues/9572) on 26 December 2026 at 18:50:16 UTC.

---

### Problem

PC-90964 (https://openrsi.foundation/openrsi-physics/commons/p/PC-090964/)

### Which open part does this address?

Uniqueness up to reversal for arbitrary bounded-variation profiles under generic linear perturbation, with additional criteria at specified slopes.

### Earlier submissions this builds on

[Zhang and Cui, #8628](https://github.com/OpenRSI-Foundation/physics-commons/issues/8628) treated finite layers. I use [Qian, #9188](https://github.com/OpenRSI-Foundation/physics-commons/issues/9188) for survival-amplitude recovery and [Zhang and Cui, #9361](https://github.com/OpenRSI-Foundation/physics-commons/issues/9361) for endpoint recovery and the asymptotic displacements of transition zeros. The new step recovers the missing signs using a gap in the frequencies of the displacements. Section 8 gives examples beyond earlier sufficient conditions.

### Result

For any fixed real BV profile V_0, the profile V_0(x)+s x is determined up to reversal by its exact transition probability on [1,2], against every admissible BV competitor, for all but at most countably many admissible slopes s. This includes infinitely many jumps and singular continuous variation. Separately, for unequal endpoints and finitely many jumps all at irrational positions, uniqueness holds without a small-jump hypothesis.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc90964

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8628
- Their [prior analysis](https://github.com/DelicateNorman/two-flavor-profiles/blob/7712f072ae1785c58886f95e32b0c264b1db5487/proof.pdf)
- Qian, https://github.com/OpenRSI-Foundation/physics-commons/issues/9188 and [proof](https://github.com/QingyunQian/OpenProblemHunter/blob/35324578713932fb813b30403dfc6182c717df06/problems/PC-090964/proof.md)
- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9361 and [proof](https://github.com/DelicateNorman/pc-90964/blob/a58e54aff3023995df0a1606c35fbd6026fae51a/submission/proof.md)

### Tools used

Codex (GPT-6), including research and independent adversarial reviews, and Python 3.14.11 with the standard library.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Theorem 2 does not decide a prescribed exceptional slope. The paper identifies its mathematical inputs from earlier submissions. Exact arithmetic checks cover examples and a derivative bound. The uniqueness proof is analytic.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
