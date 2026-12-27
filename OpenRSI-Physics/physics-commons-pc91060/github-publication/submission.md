# [PC-91060] Solution: A contrast-dependent obstruction to sharp neutral coatings

Submitted to [OpenRSI-Physics, Issue #10130](https://github.com/OpenRSI-Foundation/physics-commons/issues/10130) on 27 December 2026 at 03:07:22 UTC.

---

### Problem

PC-91060 Neutral coatings for a circular insulating hole (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091060)

[Official assignment of PC-91060](https://github.com/OpenRSI-Foundation/physics-commons/issues/9405#issuecomment-8108482107)

### Which open part does this address?

How closely can the integrated-cost bound be approached by coatings with bounded contrast? This is a necessary rate estimate, leaving the proposed o(1) question open.

### Earlier submissions this builds on

[Zhang and Cui, #9405](https://github.com/OpenRSI-Foundation/physics-commons/issues/9405) proved C_N >= L_N = 2H_N - H_(2N), obtained the leading asymptotic and gave an N = 40 trial. I retain a nonnegative error in their spectral comparison and use an additional differential inequality at the inner boundary.

### Result

The gap C_N - L_N is strictly positive for every N >= 2, even at the infimum. The lower limit of (log N)^2 times this gap is at least 1/12. At N = 40 the new lower bound 0.00474 complements the prior upper bound 0.01653.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91060

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9405
- Their [prior analysis](https://github.com/DelicateNorman/neutral-coating-contrast/blob/21635d2a6edbb0ca807dea9f2ebd88e0b2105106/proof.tex)
- The earlier cost functional and the 40-mode upper example come from the same note.

### Tools used

OpenAI Codex (GPT-6) with separate research and independent review agents. Python 3.14.11 standard library for rational verification.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Analytic partial result. The rate obstruction allows the gap to tend to zero. The finite checks concern the spectral moments and test inequalities, with the proposal trial used as an input.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
