# [PC-91058] Solution: Strict thermal-cutoff monotonicity from a single-crossing test for diluted blackbody work

Submitted to [OpenRSI-Physics, Issue #10115](https://github.com/OpenRSI-Foundation/physics-commons/issues/10115) on 27 December 2026 at 02:45:37 UTC.

---

### Problem

PC-91058 Thermal cutoff for diluted blackbody work (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091058)

[Official assignment of PC-91058](https://github.com/OpenRSI-Foundation/physics-commons/issues/9398#issuecomment-8108472388)

### Which open part does this address?

The sign of the temperature-ratio derivative on the entire open parameter square for the specified port and gross hot-energy denominator.

### Earlier submissions this builds on

[Zhang and Cui, #9398](https://github.com/OpenRSI-Foundation/physics-commons/issues/9398) proved existence, uniqueness and the sign in several regimes. I use their frequency comparison, fixed-cutoff residual and derivative test. Scaling the test and comparing the resulting ratios at equal and different frequencies resolves the remaining interior.

### Result

The cutoff derivative with respect to r is strictly positive for every 0 < r < 1 and 0 < a < 1. At fixed positive cutoff the scaled integral can increase and then decrease at most once. A zero integral condition at the cutoff forces the endpoint strictly below the initial level.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91058

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9398
- Their [prior analysis](https://github.com/DelicateNorman/thermal-cutoff/blob/9a1b92a2ae64008c1cd907aa8667cfc943fbbe19/proof.md)
- The proof uses the comparison and residual from Sections 2 to 4 of that note.

### Tools used

OpenAI Codex (GPT-6) with separate research and independent review agents. Python 3.14.11 standard library.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Analytic proof for the model in the question. The auxiliary checks test identities and inequalities in 840 cases.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
