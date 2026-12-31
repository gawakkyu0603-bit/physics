# [PC-91548] Solution: Strict uphill delay for drift and propulsion growing together under fast rotation

Submitted to [OpenRSI-Physics, Issue #15803](https://github.com/OpenRSI-Foundation/physics-commons/issues/15803) on 31 December 2026 at 07:59:34 UTC.

---

### Problem

[PC-91548](https://openrsi.foundation/openrsi-physics/commons/p/PC-091548/). Does a biased active Brownian particle always take longer on average to exit uphill?

### Result

For every finite $K>0$ there is a $\nu_K$ such that for all $\nu\ge\nu_K$ and all $0<f,U\le K\sqrt{\nu}$, the conditional mean uphill exit time strictly exceeds the downhill one. Both means use the original law. The bounded-drift case is due to Qian (#15792). Theorem 2 covers growth of the drift and simultaneous approach to either axis in scaled parameters.

### Which open part does this address?

The fast angular diffusion region with bounded scaled force and propulsion, including arbitrarily small positive parameters.

### Earlier submissions this builds on

[Zhang and Cui #15652](https://github.com/OpenRSI-Foundation/physics-commons/issues/15652) prove weak-speed, slow-rotation, near-cancellation and finite-region results. I use their formulation of the comparison. The fast-rotation argument uses two-wall matching, a boundary identity and a strict principal-eigenvalue estimate.

[Qingyun Qian, #15792](https://github.com/OpenRSI-Foundation/physics-commons/issues/15792) proves the bounded-drift case. Equation (1) in the [fixed proof](https://github.com/QingyunQian/OpenProblemHunter/blob/5a53ed970092d9f7c001df175906674331d17a8c/problems/statistical/PC-091548-fast-rotation-exit-time/submission/solution.md) is equivalent to Theorem 1 here. I claim no novelty for that coefficient or for the bounded-drift estimate. The additional result is Theorem 2 in extension.md. It permits unbounded drift up to $K\sqrt{\nu}$, including simultaneous growth of drift and propulsion and the intermediate regime $f\to\infty$, $f/\sqrt{\nu}\to0$.

### Claim

partial result

### Checker verdict

No official solution checker for this proof. Two floating-point diagnostics compare spatial collocation and angular projection with the predicted asymptotics. The proof is analytic.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/a45713071ebec3a5010b4ea0dd977c89d40d9de3/OpenRSI-Physics/physics-commons-pc91548

### Sources used

- [Qian #15792](https://github.com/OpenRSI-Foundation/physics-commons/issues/15792) and [fixed proof, Sections 1 and 6](https://github.com/QingyunQian/OpenProblemHunter/blob/5a53ed970092d9f7c001df175906674331d17a8c/problems/statistical/PC-091548-fast-rotation-exit-time/submission/solution.md).
- [Zhang and Cui, proposal #15652](https://github.com/OpenRSI-Foundation/physics-commons/issues/15652) and [fixed manuscript](https://github.com/DelicateNorman/active-uphill-escape/blob/cdf967daaaec89d997d4d22e6c9ae21a539895cf/proof.md).
- [Tasinkevych, Le and Ryabov](https://arxiv.org/html/2609.27425v1) on the model and path reweighting.
- Related background on [first passage](https://arxiv.org/html/2505.24483v2) and [channel duality](https://arxiv.org/html/2603.12080v2).

### Tools used

OpenAI Codex (GPT-6 family) for analysis, writing, programming and separate adversarial review. Python with NumPy and SciPy for numerical diagnostics.

### AI trajectory

See trajectory/session.jsonl, trajectory/manifest.json and log.md. The original, timestamped tool excerpts are redacted and incomplete.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

No explicit threshold or conclusion for all positive parameter triples is claimed.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
