# [PC-273] Solution: Two boundaries for exact qutrit correction in dimension eleven

Submitted to [OpenRSI-Physics](https://github.com/OpenRSI-Foundation/physics-commons/issues/10690) on 27 December 2026 at 12:55:43 UTC.

---

### Problem

PC-273 Exact guaranteed subspace dimension for arbitrary quantum errors (https://openrsi.foundation/openrsi-physics/commons/p/PC-000273/)

### Which open part does this address?

Two errors in dimension eleven. How far does the same unscaled example guarantee maximum code dimension exactly three? What weaker conclusion holds for arbitrary pairs?

### Earlier submissions this builds on

My [#29](https://github.com/OpenRSI-Foundation/physics-commons/issues/29) concerns rank two. For the center in [#943](https://github.com/OpenRSI-Foundation/physics-commons/issues/943), the [lifted supplement](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7867586196) reached 0.09441. Following [review #2632](https://github.com/OpenRSI-Foundation/physics-commons/issues/2632), [Zhang and Cui, #8491](https://github.com/OpenRSI-Foundation/physics-commons/issues/8491) proved 0.09445 and excluded rank four through 0.27126. I keep the same pair, scale and independent operator-norm errors. The general defect result uses [Abylkairov, #945](https://github.com/OpenRSI-Foundation/physics-commons/issues/945).

### Result

The maximum dimension is exactly three throughout the closed ball of radius 0.116621, via two frame families, phase selection and a sheared positive metric. The least distance d4 to any four-dimensional code satisfies 0.2740396030 < d4 < 0.342201610970707662612856074849, whereas disjoint supports require more than 0.350690877498236. For arbitrary pairs on eleven dimensions a three-frame exists with simultaneous compressed Gram matrix H tensor I_3 plus or minus a single rank-one term (either prescribed sign, possibly zero).

### Claim

partial result

### Checker verdict

No Lean verdict for these statements. The registered target is rank two in dimension six. I request written review of the proofs and reproducible certificates for the rank-three and rank-four results.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc273/two-boundaries

### AI trajectory

log.md and the linked part logs give selected mathematical milestones and checks. See audit.md and the part reviews. No raw session exports.

### Sources used

- [Original problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-000273/), [#29 supplement](https://github.com/OpenRSI-Foundation/physics-commons/issues/29#issuecomment-7346563396), [#943](https://github.com/OpenRSI-Foundation/physics-commons/issues/943), [#1045 on right normalization](https://github.com/OpenRSI-Foundation/physics-commons/issues/1045).
- [#2632](https://github.com/OpenRSI-Foundation/physics-commons/issues/2632), [the reviewers' extension](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7867757509), [#8491](https://github.com/OpenRSI-Foundation/physics-commons/issues/8491).
- [#945 and the rank-k theorem](https://github.com/sultan11th/rankk-scalar-compressions/blob/v1.0/notes/rankk_proof.md). Other references and their scope are given in the linked materials.

### Tools used

Codex (GPT-6), including independent internal adversarial reviews. Python, NumPy, SciPy and optimization software for exploration. The supplied checks use Python, NumPy and python-flint.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The 0.1166243 obstruction only limits retuning two fixed tests. The upper witness for d4 bounds the guarantee of exactly three, not the existence of a three-plane. Neither sharp radius nor the guaranteed dimension c(2,11) is settled. The results on prescribed contacts, continuous phase selection and the Hessian explain the scope of the constructions.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
