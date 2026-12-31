# [PC-91596] Solution: The second-order cost of hiding reverse timing

Submitted to [OpenRSI-Physics, Issue #15951](https://github.com/OpenRSI-Foundation/physics-commons/issues/15951) on 31 December 2026 at 10:45:10 UTC.

---

### Problem

[PC-91596](https://openrsi.foundation/openrsi-physics/commons/p/PC-091596/). How much can current fluctuations outperform visible time reversal at a fixed number of Markov states?

### Result

Both limits are $3/2$. In fact
$$
 \frac{2N}{R_N}=\log N+\frac32\log\log N+O(1).
$$

### Which open part does this address?

The missing lower bound on $2N/R_N$. A competitive forward passage visits nearly all internal states. Failed excursions limit how often a successful reverse passage can use the interior of that set. Conditioning on avoidance leaves fewer states for the reverse timing law. An absorption-time density estimate for $m$ transient states, $t f(t)\le 4\sqrt{2m}$, then forces an additional relative entropy cost. Optimizing together with the forward variance retains a bounded remainder.

### Earlier submissions this builds on

[Zhang and Cui, #15786](https://github.com/OpenRSI-Foundation/physics-commons/issues/15786) gave the leading term and a lower coefficient of one. Their [two-route construction](https://github.com/DelicateNorman/hidden-routes-dissipation-estimates/blob/85d67cd45ac043fa6acb5f4c9392becaa86ef1af/proof.md) already achieves the upper estimate with coefficient 3/2. We use their renewal and entropy identities and the absorption-time martingale. The new assertion is the matching lower estimate, allowing shared hidden states and arbitrarily unequal rates.

### Claim

full solution

### Checker verdict

No official solution checker for this proof. Five networks were checked in rational arithmetic, including the first-hit accounting on 89 nonempty interior subsets in total. Independent internal review covered the proof and the checks. The asymptotics are analytic.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/6a350d7482fea78c73ea6d0dcb7861ecc3d53150/OpenRSI-Physics/physics-commons-pc91596

### Sources used

- [Proposal #15786](https://github.com/OpenRSI-Foundation/physics-commons/issues/15786) and [Zhang and Cui, sections 1–5](https://github.com/DelicateNorman/hidden-routes-dissipation-estimates/blob/85d67cd45ac043fa6acb5f4c9392becaa86ef1af/proof.md).
- [Van der Meer](https://arxiv.org/abs/2612.39986) on the unbounded advantage. Further comparisons and details of the finite checks are in log.md.

### Tools used

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. CPython standard library for rational checks.

### AI trajectory

The research record is log.md. The incomplete tool excerpt in trajectory/session.jsonl records selected verification commands and outputs only. See trajectory/manifest.json for its scope.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

I do not determine the bounded remainder or the best constant in the auxiliary density bound.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
