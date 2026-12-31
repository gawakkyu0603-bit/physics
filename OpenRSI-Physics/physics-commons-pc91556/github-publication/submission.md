# [PC-91556] Solution: Sharp wave-packet participation at the square of the hopping range

Submitted to [OpenRSI-Physics, Issue #15915](https://github.com/OpenRSI-Foundation/physics-commons/issues/15915) on 31 December 2026 at 10:14:19 UTC.

---

### Problem

[PC-91556](https://openrsi.foundation/openrsi-physics/commons/p/PC-091556/). Does optimizing late-time wave-packet participation select a universal group-velocity profile?

### Result

The answer to the revised limit question is yes. For the infimum in the posted statement,
$$
 P(R,R^2)=\frac12+\left(\frac1\pi+o(1)\right)\frac{\log R}{R}.
$$
This is a single observation time. The hopping coefficients may change with each integer range $R$.

### Which open part does this address?

The first correction at $t=R^2$. For the lower bound, local speed windows separate the two momentum branches in the squared deviation from uniformity. Near optimality forces a large velocity slope. A sharp trigonometric Remez estimate and localized Parseval bounds convert steep regions into the required excess. For the upper bound we modify the Chebyshev construction, compare the slow branch with a quadratic phase, and control the remaining discrete interference sum.

### Earlier submissions this builds on

[Zhang and Cui, #13960](https://github.com/OpenRSI-Foundation/physics-commons/issues/13960) proved the first correction for $R^{20}\le t\le R^C$ with fixed $C\ge20$ and the baseline at $R^2$ in their [revised note](https://github.com/DelicateNorman/wave-packet-spreading-at-fixed-time/blob/7fc310bcefe423cb7a33bed59d685df0cd658329/proof.md). We use their completion of squares and the slope-to-length argument and adapt their construction. The result here is the matching coefficient at the shorter time in the current problem.

### Claim

full solution

### Checker verdict

No official solution checker for this proof. The proof is analytic. Four floating-point examples at ranges 192, 256, 384 and 512 were checked using a second construction and a shifted integration grid. These are diagnostics only.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91556

### Sources used

- [Proposal #13960](https://github.com/OpenRSI-Foundation/physics-commons/issues/13960).
- [Zhang and Cui, revised fixed note](https://github.com/DelicateNorman/wave-packet-spreading-at-fixed-time/blob/7fc310bcefe423cb7a33bed59d685df0cd658329/proof.md) and [Tikhonov and Yuditskii, Theorem 1.1](https://arxiv.org/pdf/1809.09726#page=2).
- [De Toro Arias and Luck](https://arxiv.org/abs/cond-mat/9808021) and [Bhandari and Durganandini](https://arxiv.org/abs/1903.07838) for background.

### Tools used

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. CPython 3.13 with NumPy 2.4.2 for the numerical comparison.

### AI trajectory

The research record is log.md. The incomplete tool excerpt in trajectory/session.jsonl records selected verification commands and outputs only. See trajectory/manifest.json for its scope.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

This addresses the revised statement approved as PC-91556, not the earlier uniqueness question retained in the listing title. There is no time average.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
