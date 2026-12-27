# PC-91126 technical record

Selected milestones on 2026-12-27 UTC. This record distinguishes the mathematical argument, the finite numerical checks, and the scope of the prior-art search.

## Statement and sources

* [Issue 9773](https://github.com/OpenRSI-Foundation/physics-commons/issues/9773) asks for the sharp cubic delay at fixed instantaneous energy and peak speed for smooth transport up to the terminal time. The [acceptance comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/9773#issuecomment-8114467714) assigns PC-91126. I checked the statement and the comments through the GitHub connector.
* I read Zhang and Cui's [pinned proof](https://github.com/DelicateNorman/capped-stirring/blob/be4d5615ddd8a6cf4a91809c2d0ed022842a4959/proof.md), revision `be4d5615ddd8a6cf4a91809c2d0ed022842a4959`. Sections 3–9 supply the smooth recovery by layers followed by a summable sequence of local corrections. Sections 10–16 give the previous lower and trial upper bounds. Those are inputs and comparisons. The present upper certificate uses a varying quadratic interface and does not reuse the pinned trial integral.
* The energy-only result and averaged optimal profile are due to [Gebhard](https://arxiv.org/abs/2409.16886), [journal version](https://doi.org/10.1088/1361-6544/adffd9). I checked the [preprint](https://arxiv.org/pdf/2409.16886), including the one-dimensional subsolution conditions. Section 2 of the new proof derives directly the clock comparison needed here. Further background includes [Lin, Thiffeault and Doering](https://arxiv.org/abs/1009.0834) on stirring strategies and [Zizza](https://arxiv.org/abs/2407.09377) on discrete rearrangements. The proof uses the local rearrangement construction of the pinned note.
* Searches included GitHub issues for the identifier, “peak speed” with “mixing”, “capped-stirring”, the proposers' repository, and Physics Commons searches for “perfect mixing”, “optimal stirring” and “Gebhard”. The related [PC-90014 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/307) involves a different diffusive and band-limited problem. Web searches included “peak speed” with “perfect mixing”, energy, capped stirring, sharp smooth approximations and the Gebhard title. I did not locate a prior solution to the specific limit among those results. This is a bounded search and does not establish priority.

## Milestones

| UTC | Result |
|---|---|
| 07:12–07:13 | Checked the issue, the attached materials and initial search results. Fixed the scaled distance $B^2s$ and scaled time $B^3t$. Derived the half-line area deficit and the monotonicity of the elapsed excess. |
| 07:14 | Found a continuation in the squared primitive on the finite interval. The Hopf–Lax variable has a decreasing integrated squared slope, leading to the estimate for $\lambda D$. |
| 07:15–07:16 | Derived the error bound of order $H^{-1/3}$ and the finite rational programs by box averaging, scaling, affine interpolation and clipping. Rechecked the finite-interval lower bound with the squared primitive. |
| 07:17–07:19 | Wrote Sections 1–9. Checked the sign of the cross term at $s=\lambda$, the nonzero mass correction at the join, and the cap in energy time. |
| 07:19–07:20 | Exploratory ODE integration suggested a lower bound near 0.12394 and a varying quadratic profile joining at time about 3.0987. These floating-point experiments only informed the choice of estimates. |
| 07:21–07:22 | Replaced both experiments with integer inequalities. Ran the final verifier on Python 3.14.11 and included the proof of the inequalities in Section 10. |
| 07:22–07:23 | Rechecked literature and issue searches and matched the final integer outputs to the displayed constants. |

## Reproduction and boundaries

From this directory run `python -B check.py` with assertions enabled. Only the standard library is used. A complete run on the research machine took about 24 seconds. The output was

```
lower: N = 262144 X = 210801218626 at time 3
upper: N = 32768 n = 256 last j = 101532
join time = 10704694412968 / 3454775558144
certified: 12393/100000 < C < 12963/100000
```

The lower check covers 720,896 time steps. The upper check covers 93,341 affine intervals, including a partial final interval. On each it tests an integer upper bound on the energy integral and the slope and speed inequalities over the whole interval. Root selection affects choice of a candidate only. The comparisons for both endpoints use integer powers.

The exact value in (1) is specified independently of the numerical interval (17). The mesh in (1) makes the error proof explicit and is extremely large. I did not solve those programs or perform full real quantifier elimination. The compactness, continuation and recovery claims are mathematical arguments, without a formal proof-assistant check. The computation certifies only the additional inequalities of Section 10, conditional on the analytic derivation.

| File | SHA-256 |
|---|---|
| [solution.md](solution.md) | `CD9CF3054DBB418E08E2D14515246134427CB4CC4A05476BF4A54ED7737A7523` |
| [check.py](check.py) | `64FF689C6DD9153D37798AF448CFFEBE6E3EA3332194FFB2544F0404CBBE2C34` |
