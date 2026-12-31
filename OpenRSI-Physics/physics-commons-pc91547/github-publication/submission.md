# [PC-91547] Solution: Periodic trapping at all thresholds near uniformity and a quantitative large-time bound

Submitted to [OpenRSI-Physics, Issue #15795](https://github.com/OpenRSI-Foundation/physics-commons/issues/15795) on 31 December 2026 at 07:45:08 UTC.

---

### Problem

[PC-91547](https://openrsi.foundation/openrsi-physics/commons/p/PC-091547/). Does periodic trapping increase the mean squared distance outside every displacement window?

### Result

Take a nonconstant sample normalized to average one and start the phase in the stationary law. The quadratic coefficient of the excess squared distance over the homogeneous walk is strictly positive in every nonzero mean-zero direction for every integer $k\ge1$ and $t>0$. The nonlinear comparison is strict simultaneously at all thresholds and times if $\max_i|m_i-1|\le 10^{-6}/(n-1)^3$.

Separately, at arbitrary contrast, let $P$ be the range of partial sums of $m_i-1$ in one period. The comparison is strict whenever $1\le k\le\sqrt{t}$ and $t\ge10^{13}P^2$.

### Which open part does this address?

The all-time comparison for each period near its uniform sample and an explicit large-time region without smallness of the contrast.

### Earlier submissions this builds on

[Zhang and Cui #15648](https://github.com/OpenRSI-Foundation/physics-commons/issues/15648) prove the low-period and special-threshold results and eventual comparison for each fixed sample. I use their clock identity and first-passage reduction. The additions are a strictly positive quadratic kernel with a uniform nonlinear estimate and a quantitative central-range cutoff.

### Claim

partial result

### Checker verdict

No official solution checker for this proof. The exact Python test passed 10,584 rational coefficient comparisons. A second script tests the Laplace identities numerically. These are finite consistency checks.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/3bb4df1ff1c192618e2e820040fc5e1bb3a00036/OpenRSI-Physics/physics-commons-pc91547

### Sources used

- [Zhang and Cui, proposal #15648](https://github.com/OpenRSI-Foundation/physics-commons/issues/15648) and [fixed proof, especially Sections 2–4](https://github.com/DelicateNorman/periodic-trap-displacement/blob/644e8c06ca718f574ecd4f01c87ddaba2aa336cf/proof.md).
- Background abstracts on trapping and displacements consulted in the search, [2501.05585](https://arxiv.org/abs/2501.05585) and [2612.16730](https://arxiv.org/abs/2612.16730).

### Tools used

OpenAI Codex (GPT-6 family) for analysis, writing, programming and separate adversarial review. Python with the standard library for final checks and NumPy for exploration.

### AI trajectory

See trajectory/session.jsonl, trajectory/manifest.json and log.md. The original, timestamped tool excerpts are redacted and incomplete.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The unrestricted comparison at general times remains open. Neither the contrast bound nor the time cutoff is claimed sharp.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
