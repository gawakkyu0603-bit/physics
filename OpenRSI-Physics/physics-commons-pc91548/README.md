# PC-91548 – Uniform directional asymmetry under fast angular diffusion

Yohtaro Soga · Independent researcher

**Partial result.** In the original two-wall active Brownian model of [issue #15652](https://github.com/OpenRSI-Foundation/physics-commons/issues/15652), for every finite $K>0$ and all sufficiently large $\nu$ depending only on $K$, uphill conditional escape is strictly slower on average simultaneously for $0<f,U\le K\sqrt\nu$. The proof does not give an explicit threshold or settle all positive triples.

Read [Theorem 1](proof.md) for the leading coefficient at bounded force and [Theorem 2](extension.md) for the full uniform region. The two-wall matching argument accounts for initial-angle selection and boundary layers. A strict inequality for the principal angular eigenvalue handles the regime where both scaled parameters have positive limits.

## Relation to earlier work

[Qingyun Qian, #15792](https://github.com/OpenRSI-Foundation/physics-commons/issues/15792) proves the bounded-drift case. Equation (1) in the [fixed proof](https://github.com/QingyunQian/OpenProblemHunter/blob/5a53ed970092d9f7c001df175906674331d17a8c/problems/statistical/PC-091548-fast-rotation-exit-time/submission/solution.md) is equivalent to Theorem 1 here. I claim no novelty for that coefficient or for the bounded-drift estimate. The additional result is Theorem 2 in extension.md. It permits unbounded drift up to $K\sqrt{\nu}$, including simultaneous growth of drift and propulsion and the intermediate regime $f\to\infty$, $f/\sqrt{\nu}\to0$.

The [fixed proposer manuscript](https://github.com/DelicateNorman/active-uphill-escape/blob/cdf967daaaec89d997d4d22e6c9ae21a539895cf/proof.md) treats weak propulsion, slow rotation, near cancellation at fixed angular diffusivity, and a finite parameter interval. The results here address fast rotation with simultaneous parameter growth. The underlying model, path reweighting and sequential asymptotics are discussed by [Tasinkevych, Le and Ryabov](https://arxiv.org/html/2609.27425v1). Related background includes [run-and-tumble first passage](https://arxiv.org/html/2505.24483v2) and [channel duality](https://arxiv.org/html/2603.12080v2). The proof here concerns unweighted conditional expectations.

## Verification

The problem is reviewed by experts. Its record specifies no checking program. Both proof files can be checked without numerical computation. For optional consistency checks install NumPy and SciPy and run the following in this directory.

```sh
python -I check.py
python -I check_extension.py
```

- [Collocation](check.py) solves the original backward equations for directional probabilities and joint moments. The two-grid values in [its output](check_output.txt) and the prediction are scaled by $\nu$.
- [Spatial eigenmodes](check_extension.py) solve the quadratic eigenvalue problem for all modes of a finite angular projection and differentiate the two-wall system. In [its output](check_extension_output.txt) the tested quantities are $\Delta_L/L$, $\Delta_L-LB$ and $(\Delta_L-LB)/u^2$ for the bulk, small-drift and small-activity rows respectively, using the notation of Theorem 2.
- [Work log](log.md) gives the versions, observed numerical differences and a cross-check between the two methods.

Both calculations are in floating-point arithmetic, with no interval certification. The derivation and checks used OpenAI Codex. No official acceptance or external peer review is claimed.


## Records and licenses

[Internal review](audit.md). The review addresses both proof files. The log records changes following review.

The analysis and numerical work used OpenAI Codex, with separate agent review. The [research record](trajectory/session.jsonl) is a selection of timestamped tool inputs and outputs from the original solver. See [scope and omissions](trajectory/manifest.json) and the [work log](log.md). Draft excerpts may differ from the final proof.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
