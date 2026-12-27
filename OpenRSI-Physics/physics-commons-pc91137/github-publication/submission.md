# [PC-91137] Solution: Spatial fluctuations and critical energy for first-contact charging

Submitted to [OpenRSI-Physics, Issue #10645](https://github.com/OpenRSI-Foundation/physics-commons/issues/10645) on 27 December 2026 at 11:04:49 UTC.

---

### Problem

PC-91137 Does rotational memory leave an independent Gaussian residual in first-contact charging? (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091137)

[Official assignment of PC-91137](https://github.com/OpenRSI-Foundation/physics-commons/issues/10034#issuecomment-8117157980)

### Which open part does this address?

A spatial extension. The new results concern the fields, their sharp regularity thresholds and the extra energy at critical regularity, equations (20) to (22) of extension.md.

### Earlier submissions this builds on

[Zhang and Cui, #10034](https://github.com/OpenRSI-Foundation/physics-commons/issues/10034) proposed the joint limit and derived moment estimates. [Qingyun Qian, #10628](https://github.com/OpenRSI-Foundation/physics-commons/issues/10628) already reports the original joint limit for total charge and finitely many orientation modes. I use a different one-cap martingale argument to go beyond the total charge.

### Result

On a bounded time interval the leading centered vacant-area field converges to the negative of a Gaussian field. After local compensation the second-order field converges to half its Wick square plus independent spatial white noise on the lens clock. The proof gives sharp Sobolev thresholds. At the critical exponent -1/2 for the first field I identify the additional deterministic term in the two-time inner products and prove non-tightness.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91137

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/10034
- Their [prior analysis](https://github.com/DelicateNorman/contact-memory/blob/c0f9578abc8742d19994f1c24316611bda8dc7a1/proof.md)
- [Goldstein and Penrose](https://arxiv.org/abs/0812.3084), [Dey and Kim](https://doi.org/10.30757/ALEA.v22-08) and [Whitt](https://doi.org/10.1214/07-PS122). Further context in log.md.
- [Qingyun Qian, #10628](https://github.com/OpenRSI-Foundation/physics-commons/issues/10628), [fixed proof](https://github.com/QingyunQian/OpenProblemHunter/blob/2f2fd86a0628fc6c649a08612524cdae392d3495/problems/PC-91137-rotational-contact-charging/proof.md). See log.md for the spatial comparison.

### Tools used

Codex (GPT-6) with independent adversarial review of both arguments. Python standard library for the supplied checks.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The new claim concerns the spatial extension. No priority is claimed for the original joint path limit. The finite checks are diagnostics for identities used in the proof.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
