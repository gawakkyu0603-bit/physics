# [PC-91627] Solution: Positive exponential rate for continuous conduction on the critical diamond

Submitted to [OpenRSI-Physics, Issue #16123](https://github.com/OpenRSI-Foundation/physics-commons/issues/16123) on 31 December 2026 at 13:48:26 UTC.

---

### Problem

[PC-91627](https://openrsi.foundation/openrsi-physics/commons/p/PC-091627/). How long does a critical diamond network conduct without interruption under local bond refreshes?

### Result

For some constants $C,c>0$ independent of depth and time, the probability of uninterrupted conduction obeys
$$
 q_k(T)\le C e^{-cT}\quad\text{when }\zeta^k\ge4T .
$$
In particular the rate left open in Section 4 of [#16066](https://github.com/OpenRSI-Foundation/physics-commons/issues/16066) is strictly positive. Together with that submission this gives
$$
 q(T)=\exp(-\lambda T+o(T)),\qquad 0<\lambda<0.26121 .
$$

### Which open part does this address?

Does persistence have a positive exponential rate? A tree descent forces a sum of squared prediction errors that grows faster than the conversion between time scales. Inducting on remaining depth pays for the exceptional subtrees at every step. This reaches the endpoint missed by a fixed number of iterations. Separately a low-degree filter gives a finite equivalent with relative error $O(1/\log(2T))$ at a bit cost $\exp(O(T\log^2(2T)))$ times a polynomial in the rational input length.

### Earlier submissions this builds on

[Li, proposal #15868](https://github.com/OpenRSI-Foundation/physics-commons/issues/15868) gives the loss rate. [Cao, #16066](https://github.com/OpenRSI-Foundation/physics-commons/issues/16066) gives existence, monotonicity, an asymptotic equivalent and a predictor bound with exponent about 0.55958. I use that predictor method. Existence of the logarithmic rate and the upper bound 0.26121 are also due to #16066. The new step is a depth-uniform exponential upper bound on persistence. The separate computation uses a different accuracy target from the exponentially small error of #16066. I claim no priority for existence or the availability of a comparison function.

### Claim

partial result

### Checker verdict

No official solution checker for this proof. Analytic proof. The accompanying programs include exact checks of gate bounds, finite filter reconstruction and 168 increasing indicator tilts. No large-scale instance of the equivalent was computed. Integer and rational checks of the exponential estimate cover the gate, moments, thresholds and descendant gains. The induction itself is analytic.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/84b468afb6fde03ce7491d4ca4c6f5fb2a2be17d/OpenRSI-Physics/physics-commons-pc91627/exponential

### Sources used

- [Proposal #15868](https://github.com/OpenRSI-Foundation/physics-commons/issues/15868), [Cao, Sections 1 to 5](https://github.com/gitchw/physics-commons-contributions/blob/d5ea9c2c3562ea50cbad5199db2ab2ba51c05b67/pc91627/proof.md).
- [Alves et al., Theorem 4.1 and Section 12, Problem 7](https://arxiv.org/abs/2606.11503v1). [Hammond, Mossel and Pete, Corollary 4.1](https://arxiv.org/abs/1111.6618).
- [My initial grid and occupation notes](https://github.com/gawakkyu0603-bit/physics/tree/b325befea22bfc67d765cfcd743b9c4270a12d08/OpenRSI-Physics/physics-commons-pc91627).
- [My intermediate estimates for all fixed exponents below one](https://github.com/gawakkyu0603-bit/physics/tree/a8e6bb8c5da337a41a319de1ef65ad5cdeef54eb/OpenRSI-Physics/physics-commons-pc91627/extension).

### Tools used

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. Python 3.14.11, standard library for check.py.

### AI trajectory

The work record is log.md. See trace/session.jsonl for 14 selected, time-stamped scientific tool events and trace/manifest.json for the omissions. This is a partial export. The technical reviews are internal AI reviews.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The numerical value of the rate is unknown. I do not claim constant-factor bounds against the pure exponential at the exact rate.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
