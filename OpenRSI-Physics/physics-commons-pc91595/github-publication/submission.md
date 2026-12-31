# [PC-91595] Solution: Four phases identify the velocity scale of a projected Kepler signal

Submitted to [OpenRSI-Physics, Issue #15950](https://github.com/OpenRSI-Foundation/physics-commons/issues/15950) on 31 December 2026 at 10:45:02 UTC.

---

### Problem

[PC-91595](https://openrsi.foundation/openrsi-physics/commons/p/PC-091595/). How many distinct exomoon timing and duration pairs can conceal an exact period alias?

### Result

The largest possible count is $q=3$. At any four distinct prescribed phases, two projected Kepler signals with the same positions and the same velocities (with arbitrary constant offsets and nonzero signed velocity scales) have the same velocity scale. This holds for all eccentricities strictly below one.

### Which open part does this address?

The open counts four and five. The affine dependence of four eccentric-anomaly points gives a one-to-one parameter on a convex planar domain. With fixed position data the admissible parameters lie along a line segment. Along this segment the alternating derivative signs exclude a second velocity scale. Comparing the cyclic orders and reflecting one signal when needed rules out different frequencies.

### Earlier submissions this builds on

[Zhang and Cui, #15785](https://github.com/OpenRSI-Foundation/physics-commons/issues/15785) and their [fixed proof](https://github.com/DelicateNorman/kepler-timing-duration-aliases/blob/f4eed690f2417f08f772327aa619070a41ceb3b2/proof.md). Their section 2 gives the matching three-phase example. Sections 3–5 exclude irrational aliases and counts of at least six and supply the infinitesimal variation and cyclic block arguments. The convexity and global four-phase result close the gap.

### Claim

full solution

### Checker verdict

No official solution checker for this proof. Exact rational checks include 1,365 derivative tests. An independent internal review also verified the curvature formula at 715 rational quadruples. The analytic argument proves the result. The optional numerical search is exploratory.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/6a350d7482fea78c73ea6d0dcb7861ecc3d53150/OpenRSI-Physics/physics-commons-pc91595

### Sources used

- [Zhang and Cui, #15785](https://github.com/OpenRSI-Foundation/physics-commons/issues/15785) and their [fixed proof](https://github.com/DelicateNorman/kepler-timing-duration-aliases/blob/f4eed690f2417f08f772327aa619070a41ceb3b2/proof.md). 
- [Kipping, exomoon transit durations](https://arxiv.org/abs/0810.2243) for physical context only.

### Tools used

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. Python standard library for the exact checks. NumPy and SciPy for the optional search.

### AI trajectory

The research record is log.md. The incomplete tool excerpt in trajectory/session.jsonl records selected verification commands and outputs only. See trajectory/manifest.json for its scope.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

This concerns the calibrated instantaneous signals with two free baselines in the question. No stability under noise is claimed.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
