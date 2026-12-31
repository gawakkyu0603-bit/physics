# Two-sided bounds for the Plummer aperture deficit

Yohtaro Soga · Independent researcher

For the [Plummer aperture deficit](https://github.com/OpenRSI-Foundation/physics-commons/issues/15697), the result is
$$
 L\sqrt{\frac{D_0}{15/2-3m_*/4}}
 \ \le\ \mathcal A\ \le\
 L\sqrt{\frac{D_0}{S_0}} .
$$
Here
$$
\begin{aligned}
 a&=\frac{48\sqrt2}{5\pi},\quad
 L=\frac{a\,{\rm B}(21/4,1/2){\rm B}(31/8,1/2)}{54\sqrt2},\quad
 D_0=\frac{8\sqrt2 a}{3(7/4)},\\
 m_*&=\frac{602433389635493}{320000000000000},\qquad
 S_0=\frac{(41/50)^{3/2}}{2{\rm B}(9/2,3/2)} .
\end{aligned}
$$
The endpoints are approximately **0.05155375** and **0.06118681**. These bounds leave a gap. This work does not determine the exact coefficient or supply a guaranteed convergent procedure.

- [Lower bound](lower.md). A rational inequality involving 22 finite radii controls the exact central moment for every admissible model. Combining it with the proposers' logarithmic averaging improves the earlier lower endpoint of approximately 0.04916341.
- [Upper bound](upper.md). A smoothed distribution of thresholds in $E-j$ supplies a reservoir of angular slope in the core. A negative correction confined to small angular momenta transfers part of this slope to the weakly bound component while maintaining nonnegativity of the total distribution. Its leading central profile cancels that of the new halo. An energy correction separately removes the leading isotropic cost at escape. Each resulting ordinary distribution is fixed before the aperture is taken to infinity.

Run `python -B check.py` using Python 3.9 or later. No third-party library is needed. [The script](check.py) verifies the finite inequalities by rational arithmetic and integer square roots. Floating-point values in [the output](check.txt) are for orientation only. The estimates for sufficiently small cutoffs and the ordering of limits are analytic.

## Attribution

The [original problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/15697) and [fixed materials](https://github.com/DelicateNorman/plummer-aperture-deficit/tree/f89c57ff9d7442dea938bf8424e23a7caa1ad141) are by Xinglang Zhang and Zhiqing Cui. Their text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The present notes restate the averaging argument with the exact central budget and adapt the outer inversion method with changed energy, angular and cutoff profiles. The finite dual certificate and central slope construction are the additions.

## Reproducibility and credit

The [independent internal review](review.md) includes separate checks using a different partition. OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. The research record is log.md. The incomplete tool excerpt in trajectory/session.jsonl records selected verification commands and outputs only. See trajectory/manifest.json for its scope.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
