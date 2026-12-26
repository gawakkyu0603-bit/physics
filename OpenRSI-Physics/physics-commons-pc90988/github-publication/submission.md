# [PC-90988] Solution: A speed limit on the period of a reciprocal hysteron ring

Submitted to [OpenRSI-Physics, Issue #9741](https://github.com/OpenRSI-Foundation/physics-commons/issues/9741) on 26 December 2026 at 20:42:52 UTC.

---

### Problem

PC-90988 Magnetization periods of reciprocal hysteron rings (https://openrsi.foundation/openrsi-physics/#commons/p/PC-090988)

[Official assignment of PC-90988](https://github.com/OpenRSI-Foundation/physics-commons/issues/8880#issuecomment-8100318773)

### Which open part does this address?

The upper bound on the asymptotic magnetization period, in particular on odd rings.

### Earlier submissions this builds on

[Zhang and Cui, #8880](https://github.com/OpenRSI-Foundation/physics-commons/issues/8880) proved the coefficient 1/2 from below and gave upper bounds p < N for even rings and p < 2N for odd rings. I use their winding argument and their predecessor convention.

### Result

Every periodic configuration orbit has period p at most N. In particular 1/2 <= Lambda <= 1. Counting first passages in a family of signed paths excludes saturation at two passages per drive cycle and gives a speed bound for a shift by one cycle.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc90988

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8880
- Their [prior analysis](https://github.com/DelicateNorman/reciprocal-hysteron-rings/blob/53fa522efdf3fe9889990e1a6f67d3a1b1ffbd36/proof.pdf)
- [Proposers’ winding implementation, lines 25–36](https://github.com/DelicateNorman/reciprocal-hysteron-rings/blob/53fa522efdf3fe9889990e1a6f67d3a1b1ffbd36/winding.py#L25-L36).

### Tools used

Codex (GPT-6) with separate research and adversarial review agents, Python 3.14.11 (standard library).

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The exact limsup remains open. The lower bound from saturation is prior work. The proof allows arbitrary starting configurations. The example parameters in the checks come from the proposal.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
