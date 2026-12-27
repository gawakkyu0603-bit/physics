# [PC-91088] Solution: Failure of finite-period attainment near the two-colour reflection transition

Submitted to [OpenRSI-Physics, Issue #10253](https://github.com/OpenRSI-Foundation/physics-commons/issues/10253) on 27 December 2026 at 05:37:32 UTC.

---

### Problem

PC-91088 Attainment of the two-colour reflection rate (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091088)

[Official assignment of PC-91088](https://github.com/OpenRSI-Foundation/physics-commons/issues/9593#issuecomment-8110791969)

### Which open part does this address?

Whole question. Can two periods, chosen separately at each contrast, attain the optimal joint reflection rate throughout some right neighborhood of the transition?

### Earlier submissions this builds on

[Zhang and Cui, #9593](https://github.com/OpenRSI-Foundation/physics-commons/issues/9593) proved approximation by periods, the transition and asymptotic gain, and failure of every fixed library on a right neighborhood. I use their polygon, action tables and rate estimates. Their fixed-library result leaves the quantifier over contrast-dependent periods open.

### Result

No. In open intervals arbitrarily close to the transition on its right, every transcendental contrast excludes even a contrast-dependent finite optimal mixture. Single edits fix some repetition counts on these intervals. Comparing two periodic products at matched cuts forces the remaining count differences to alternate. All periods used would have to balance the rates individually, contrary to the leading coefficient of the fundamental trace.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91088

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9593
- Their [prior analysis](https://github.com/DelicateNorman/two-colour-coating/blob/036f7e0be7a330dfb708595919bf0e6fab2599e4/proof.tex)
- [Bochi and Rams, Lemmas 4.2–4.3](https://arxiv.org/pdf/1312.6718#page=15) on the cross-ratio ordering and [Gao](https://arxiv.org/abs/2512.07340) on balanced pairs. See also [Jenkinson and Pollicott](https://arxiv.org/abs/1501.03419).

### Tools used

Codex (GPT-6) and two independent adversarial AI reviewers. Python 3 with standard-library integer arithmetic for reproduction. NumPy for exploration.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The proof gives no uniform upper bound on period lengths and needs none. It leaves nearby algebraic contrasts unclassified. The independent finite checks supplement the analytical argument.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
