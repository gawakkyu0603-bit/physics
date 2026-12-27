# [PC-91083] Solution: A quantitative towing gap from area one eighth

Submitted to [OpenRSI-Physics, Issue #10255](https://github.com/OpenRSI-Foundation/physics-commons/issues/10255) on 27 December 2026 at 05:37:43 UTC.

---

### Problem

PC-91083 Towing resistance and broken centerline symmetry (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091083)

[Official assignment of PC-91083](https://github.com/OpenRSI-Foundation/physics-commons/issues/9433#issuecomment-8110581575)

### Which open part does this address?

Partial result on the range of areas where releasing centerline symmetry strictly lowers the infimum of channel towing resistance.

### Earlier submissions this builds on

[Zhang and Cui, #9433](https://github.com/OpenRSI-Foundation/physics-commons/issues/9433) already proved strict improvement for all sufficiently small bodies and all areas at least 9/8. I use their problem setup and distinguish their small-area result from the explicit estimates below.

### Result

For A >= 1/8, the symmetric infimum exceeds the unrestricted one by at least 1/20 + 2(A - 1/8). I bound the symmetric cost using transverse profiles and end dissipation, and the unrestricted cost by an off-center trial extended along the channel. This adds explicit coverage of [1/8,9/8).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91083

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9433
- Their [prior analysis](https://github.com/DelicateNorman/channel-towing-symmetry/blob/0840b9809dd6faa7758cc6b1df709774b836c5e3/proof.tex)
- [Hinton and Dalwadi](https://doi.org/10.1017/jfm.2026.11194) and [channel resistance studies cited in the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9433). Further comparisons appear in log.md.

### Tools used

Codex (GPT-6), a research worker and an independent adversarial AI reviewer. The reproduction run uses only the Python standard library. Optional numerical exploration uses NumPy and SciPy.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The all-area conjecture remains open below 1/8 outside the prior small-area result. The verifier uses rational comparisons. The numerical generator and the separate diagnostic are optional.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
