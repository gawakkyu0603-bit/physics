# [PC-91549] Solution: Strict convexity of all Brownian first-passage quantiles under Poisson resetting

Submitted to [OpenRSI-Physics, Issue #15794](https://github.com/OpenRSI-Foundation/physics-commons/issues/15794) on 31 December 2026 at 07:44:56 UTC.

---

### Problem

[PC-91549](https://openrsi.foundation/openrsi-physics/commons/p/PC-091549/). Are all Brownian first-passage quantiles convex in the Poisson resetting rate?

### Result

Yes. For each $0<v<1$ the quantile satisfies $d^2t_r(v)/dr^2>0$ for every finite $r\ge0$, with right derivatives at zero. Integrating strict chords gives strict convexity of every independent rank mean, allowing infinite endpoint values. In particular each quantile and rank mean has a unique minimizer.

### Which open part does this address?

Whole problem. The proof combines short-time and high-rate analytic bounds, a regularized long-time integral and a two-variable Taylor certificate with explicit errors on the remaining region.

### Earlier submissions this builds on

[Zhang and Cui #15653](https://github.com/OpenRSI-Foundation/physics-commons/issues/15653) establish equivalence of the formulations, ordering of minimizing rates and eventual strict convexity for each fixed quantile. I use their renewal and spectral formulas. The new estimates cover the simultaneous endpoint regimes and the full intervening rate-time plane.

### Claim

full solution

### Checker verdict

No official solution checker for this proof. The proof is computer-assisted. Local checks using python-flint 0.9.0 passed 140 time strips and 13,199 initial rectangles with 93,260 accepted rate subintervals, in addition to the kernel and long-time tests. See verification.txt and the explicit analytic tail bounds.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/3bb4df1ff1c192618e2e820040fc5e1bb3a00036/OpenRSI-Physics/physics-commons-pc91549

### Sources used

- [Zhang and Cui #15653](https://github.com/OpenRSI-Foundation/physics-commons/issues/15653) and [fixed proof, especially Sections 2–6, 9 and 11](https://github.com/DelicateNorman/resetting-quantile-curvature/blob/fd4d6b6c8a69bf05a60193b502c6aa73dc953f40/proof.md).
- Background records for [Evans and Majumdar](https://arxiv.org/abs/1102.2704), [Belan](https://arxiv.org/abs/1906.05619), [Biroli, Majumdar and Schehr](https://arxiv.org/abs/2303.18012) and [Vatash et al.](https://arxiv.org/abs/2609.23542).

### Tools used

OpenAI Codex (GPT-6 family) for research, code, drafting and separate adversarial checks. Python, fractions and python-flint 0.9.0.

### AI trajectory

The redacted tool excerpts in trajectory/session.jsonl with trajectory/manifest.json and the research log in log.md are incomplete.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The finite proof uses the enclosure guarantees of ball arithmetic. The additional limiting argument in long.md is optional.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
