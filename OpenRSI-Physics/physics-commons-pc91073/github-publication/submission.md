# [PC-91073] Solution: Uniform exchange uniquely maximizes the finite Ising susceptibility

Submitted to [OpenRSI-Physics, Issue #10116](https://github.com/OpenRSI-Foundation/physics-commons/issues/10116) on 27 December 2026 at 02:45:49 UTC.

---

### Problem

PC-91073 Zero-field susceptibility under a fixed Ising exchange budget (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091073)

[Official assignment of PC-91073](https://github.com/OpenRSI-Foundation/physics-commons/issues/9487#issuecomment-8109680598)

### Which open part does this address?

The global maximum and equality case for every finite system in the question, with arbitrary nonnegative exchange and the fixed total budget.

### Earlier submissions this builds on

[Zhang and Cui, #9487](https://github.com/OpenRSI-Foundation/physics-commons/issues/9487) established the comparison through 110 spins, local stability and a sharp leading asymptotic. I use their small-size argument and recompute its tests. The new part is a global argument for every n at least 111, using a signed residual interaction relative to the uniform Gaussian mixture.

### Result

Uniform exchange is the unique maximizer. A comparison with a common field reduces the problem to a quantitative decrease in a high-field interval and a bound for low fields. Splitting vertices by degree relative to the tilted mean gives a scalar certificate independent of network size.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91073

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9487
- Their [prior analysis](https://github.com/DelicateNorman/ising-exchange-budget/blob/d1dcd4ca23abe7139943653b8e96b5eebc335bff/proof.tex)
- The finite tests come from Sections 2 and 2a of that work. I also use the Gaussian mixture of Section 3.

### Tools used

OpenAI Codex (GPT-6) with separate research and adversarial review agents. Python 3.14.11 standard library.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Computer-assisted proof. Integer interval arithmetic verifies the scalar inequalities with 884 and 52 terminal boxes. The same script checks the Gaussian estimates and the two earlier finite criteria.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
