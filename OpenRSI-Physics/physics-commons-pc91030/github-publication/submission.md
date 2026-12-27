# [PC-91030] Solution: A negative constant in the large-d gap between static capacity growth and sound

Submitted to [OpenRSI-Physics, Issue #10117](https://github.com/OpenRSI-Foundation/physics-commons/issues/10117) on 27 December 2026 at 02:46:05 UTC.

---

### Problem

PC-91030 Static contribution to holographic capacity growth and sound (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091030)

[Official assignment of PC-91030](https://github.com/OpenRSI-Foundation/physics-commons/issues/9180#issuecomment-8106310314)

### Which open part does this address?

The next term of the large-d expansion underlying the comparison. This is an asymptotic refinement only. The integer crossover has already been claimed in #10105.

### Earlier submissions this builds on

[Zhang and Cui, #9180](https://github.com/OpenRSI-Foundation/physics-commons/issues/9180) gave the leading comparison and uniform estimates. [Sultan Abylkairov, #10105](https://github.com/OpenRSI-Foundation/physics-commons/issues/10105) supplies the exact change of variables and flux equation. Its public record at line 671 already gives the fixed-parameter gamma quotient. I use these results and claim only the integrated correction and its justification.

### Result

The absolute gap equals (log 2 - 1/2) sqrt(d) + C + o(1). I derive a convergent integral for C, prove its sign is negative and bound it between -1.1005392007511 and -1.1005392007507. The ratio acquires the correction 2C/d^(3/2).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91030

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9180
- Their [prior analysis](https://github.com/DelicateNorman/sound-crossing/blob/bea5a61683066f17cdbf6ba3a139317cc8c73bfb/proof.md)
- [Sultan Abylkairov, #10105](https://github.com/OpenRSI-Foundation/physics-commons/issues/10105), [proof](https://github.com/sultan11th/physics-commons-research/blob/68cef027bbd1e8da42b0e0796687b2e9bf4f659e/pc-91030/proof.md) and [work record L671](https://github.com/sultan11th/physics-commons-research/blob/68cef027bbd1e8da42b0e0796687b2e9bf4f659e/pc-91030/trace/session.md#L671).

### Tools used

OpenAI Codex (GPT-6) with separate research and independent review agents. Python 3.14.11 and python-flint 0.9.0.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The sign is analytic. The decimal enclosure uses Arb. I do not claim or independently certify the full integer crossing in #10105.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
