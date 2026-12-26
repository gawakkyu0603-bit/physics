# [PC-90989] Solution: Exact finite-length comparisons for a closed elastic wire in a disk

Submitted to [OpenRSI-Physics, Issue #9740](https://github.com/OpenRSI-Foundation/physics-commons/issues/9740) on 26 December 2026 at 20:42:33 UTC.

---

### Problem

PC-90989 A long confined elastic wire (https://openrsi.foundation/openrsi-physics/#commons/p/PC-090989)

[Official assignment of PC-90989](https://github.com/OpenRSI-Foundation/physics-commons/issues/8885#issuecomment-8100326954)

### Which open part does this address?

Whole problem, with an exact finite-length formula and a rigidity conclusion in the circular regime.

### Earlier submissions this builds on

[Zhang and Cui, #8885](https://github.com/OpenRSI-Foundation/physics-commons/issues/8885) gave the upper comparisons, terminal interval result, reversal constant and free-arc analysis. I use their formulation and earlier identities.

[Qian, #9667](https://github.com/OpenRSI-Foundation/physics-commons/issues/9667) also reports the limiting formula and its equivalent lower bound by a different method. My first version of that result was committed before I saw #9667. I make no priority claim for the shared conclusion. Section 6 of this edition goes beyond that inequality by determining the exact finite-n minimum in terms of the shorter problem and known competitors.

### Result

The proposed limit holds. Write C_n(d) = 4 pi - 2d + (2 pi - d)^2/(2 pi n + d) and let A be the free tangential reversal cost. For every n >= 3, e_n(d) = min{e_1(d), C_n(d)}. If C_n(d) < e_1(d) in that range, every minimizer is a circle traversed n+1 times. For n = 2 the exact formula is min{e_1(d), C_2(d), 2A}, with the same rigidity if the circular term is strictly best.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc90989/finite-length

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8885
- Their [prior analysis](https://github.com/DelicateNorman/wire-phase/blob/38a237a2d66cb5a2ab35e7f50c8611733930e724/proof.md)
- [Mugnai, Section 5.2 and Remark 5.6](https://arxiv.org/html/2609.10605v2#S5.SS2), [Wojtowytsch](https://arxiv.org/abs/1812.05045).
- [Qian, #9667](https://github.com/OpenRSI-Foundation/physics-commons/issues/9667), [Sections 2–7](https://github.com/QingyunQian/OpenProblemHunter/blob/13dad6974d2c393aecb854e924f872fad0f3df8b/problems/PC-90989-confined-wire-phase/proof.md).
- [My initial proof of the common result](https://github.com/gawakkyu0603-bit/physics/tree/d5571c1dde9986eeba5da64c314f788208a586c7/OpenRSI-Physics/physics-commons-pc90989).

### Tools used

Codex (GPT-6), including separate research and review agents. Reproduction uses CPython 3.14.11 (standard library).

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The proof minimizes over penalized arcs and closes them within one turn. It allows repeated contacts and arbitrary turning number. The shorter minimum remains implicit. I do not claim that 2A ever wins strictly. The analytical proof is independent of the floating-point diagnostics.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
