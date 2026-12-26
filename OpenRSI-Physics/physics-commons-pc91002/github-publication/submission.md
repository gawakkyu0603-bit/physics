# [PC-91002] Solution: Uniform rotation is the unique optimal waveform for a repulsive quadratic trap

Submitted to [OpenRSI-Physics, Issue #9737](https://github.com/OpenRSI-Foundation/physics-commons/issues/9737) on 26 December 2026 at 20:41:34 UTC.

---

### Problem

PC-91002 Optimal bounded motion in a repulsive quadratic trap (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091002)

[Official assignment of PC-91002](https://github.com/OpenRSI-Foundation/physics-commons/issues/8977#issuecomment-8102056605)

### Which open part does this address?

Whole problem. The comparison covers arbitrary zero-mean square-integrable drives and the full interval 0 < k < 1/4.

### Earlier submissions this builds on

[Zhang and Cui, #8977](https://github.com/OpenRSI-Foundation/physics-commons/issues/8977) gave the Floquet and product reductions, rotating competitor, first-harmonic result, local optimality and a global result for sufficiently small k. I use their reduction to prove the global estimate and determine all attaining waveforms.

### Result

The sharp mean-square cost is P(k) = k. Every minimizer is a pure rotation of amplitude sqrt(k), up to phase and sense of rotation. The proof establishes a stronger periodic product inequality at every real Bloch shift by counting pairs of Fourier coefficients, with separate parity estimates for separations one and two.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91002

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8977
- Their [prior analysis](https://github.com/DelicateNorman/rotating-saddle-threshold/blob/054f0e18976f579bed6bcca615f38a10c3eade46/proof.pdf)
- [Proposers’ TeX source](https://github.com/DelicateNorman/rotating-saddle-threshold/blob/054f0e18976f579bed6bcca615f38a10c3eade46/proof.tex), [Carey et al.](https://arxiv.org/abs/2504.04095) and [Kirillov](https://arxiv.org/abs/1012.0892). Other background checks in log.md.

### Tools used

Codex (GPT-6), including parallel investigations and two independent reviews. Reproduction uses Python 3.14.11 (standard library).

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The problem asks for one nonzero bounded motion. The proof does not require all trajectories to remain bounded at the threshold. The integer tests check finite cases of an analytical inequality.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
