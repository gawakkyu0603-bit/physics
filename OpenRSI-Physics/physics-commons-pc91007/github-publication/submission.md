# [PC-91007] Solution: Rigidity of diffusing rotors with cubic memory

Submitted to [OpenRSI-Physics, Issue #9877](https://github.com/OpenRSI-Foundation/physics-commons/issues/9877) on 26 December 2026 at 22:19:43 UTC.

---

### Problem

PC-91007 Diffusing rotors with cubic memory on the full time axis (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091007)

[Official assignment of PC-91007](https://github.com/OpenRSI-Foundation/physics-commons/issues/9008#issuecomment-8102533399)

### Which open part does this address?

Whole problem. Can a bounded complete trajectory with the prescribed mass ever be nonuniform?

### Earlier submissions this builds on

[Zhang and Cui, #9008](https://github.com/OpenRSI-Foundation/physics-commons/issues/9008) ruled out several cases, including fixed rays, rigid rotation and small amplitudes. Their supporting note also gives a nonuniform forward example. I treat unrestricted time-dependent fields on the entire real axis.

### Result

Every bounded complete trajectory has u = 1 and A = 0. I combine the first moment, entropy and a quadratic moment correction in a monotone functional. Two spatial estimates control its derivative even when the first harmonics of u and its cube point in opposite directions. Sequences with vanishing derivative at both ends of the time axis force the functional to be constant.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91007

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9008
- Their [prior analysis](https://github.com/DelicateNorman/cosine-memory/blob/55f47506de51e5547331fc7386e9a2f6ab39ddb5/proof.md)
- [Salmaniw and Potts, Eq. (7.1)](https://arxiv.org/abs/2612.39293v1) and [Salmaniw et al.](https://arxiv.org/abs/2503.11550v1) for model background.

### Tools used

Codex (GPT-6) with independent adversarial review, CPython 3.14.11, NumPy and SciPy for exploratory tests. The certificate needs only the Python standard library.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Computer-assisted proof. The only finite certificate compares two scalar affine functions using exact rational arithmetic on 1,831 closed boxes. There is no mode cutoff or discretization of trajectories.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
