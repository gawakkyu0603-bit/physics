# [PC-91086] Solution: A recurrence test and a growth bound for excess work from qutrit batteries

Submitted to [OpenRSI-Physics, Issue #10223](https://github.com/OpenRSI-Foundation/physics-commons/issues/10223) on 27 December 2026 at 05:00:38 UTC.

---

### Problem

PC-91086 Excess marginal work of qutrit batteries (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091086)

[Official assignment of PC-91086](https://github.com/OpenRSI-Foundation/physics-commons/issues/9578#issuecomment-8110589126)

### Which open part does this address?

Partial answer for the fixed Gibbs energy specified in the problem. The lower bound is unconditional.

### Earlier submissions this builds on

[Zhang and Cui, #9578](https://github.com/OpenRSI-Foundation/physics-commons/issues/9578) proved divergence, a block formula with vanishing error, and the qualitative exclusion of a quadratic-field mean. I use their Fourier model, block observable and four-mode positivity test.

### Result

The cumulative excess work grows at least as fast as an iterated logarithm. Up to constant factors and a bounded offset, its size is the number of failures of the Fibonacci recurrence after rounding the products of the Gibbs energy and the Fibonacci numbers. A linear-forms estimate bounds the gaps. Summable block errors control the upper comparison even for sparse failures.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91086

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9578
- Their [prior analysis](https://github.com/DelicateNorman/qutrit-marginal-work/blob/6e8347241e69a4d91fcc297cec18645230217b5e/proof.tex)
- [Philippon and Waldschmidt, Theorem 2.1, pp. 282–283](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/Durham1986PW.pdf#page=2) and [Alicki and Fannes](https://arxiv.org/abs/1211.1209).
- Related resource question flagged in [the intake](https://github.com/OpenRSI-Foundation/physics-commons/issues/9578#issuecomment-8100948096): [#8850](https://github.com/OpenRSI-Foundation/physics-commons/issues/8850) and [#9542](https://github.com/OpenRSI-Foundation/physics-commons/issues/9542) concern a catalyst. This problem has no catalyst.

### Tools used

Codex (GPT-6) with a research worker and an independent adversarial reviewer. The diagnostic script uses Python 3 and python-flint 0.9.0 (Arb).

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The existence of a strictly positive limiting logarithmic coefficient remains open. The interval check counts 306 failures at indices 2 through 1152. This finite sample does not establish a limiting frequency.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
