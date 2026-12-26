# Development record for PC-91010

Yohtaro Soga (Independent researcher). Times below are approximate, on 26 December 2026 UTC. OpenAI Codex assisted with research, derivation, verification and writing.

## Sources and comparison

- 22:20–22:22. Read [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9025) and the full [fixed TeX source](https://github.com/DelicateNorman/fermi-shear-threshold/blob/33d5871d648ae6456a395843476d837d3cf39122/proof.tex), SHA-256 95797beb47efcdfd8f20bc08b5a4381af9f20a7a051fc3f1a2c7252e2dc2d9f9. Zhang and Cui already established the proposed threshold in the local model and gave fixed-profile asymptotics and a sharp branch inequality. Their compactness argument uses a representation of the second variation. Their finite-shear expansion has nonuniform derivative costs. The window theorem concerns finite shears that can vary with temperature without such derivative control.
- Searched Physics Commons issues on GitHub for PC-91010 in titles, bodies or comments. A local issue index search also used “fermi-shear” and “sheared harmonic trap”. Only #9025 surfaced. At 22:28 the live thread showed the intake and acceptance comments. This is a record of the comparison and supplies no exhaustive priority guarantee.
- Web searches used “Fermi sheared grand potential harmonic trap isochronous Schrödinger shear threshold”, “Schrödinger semigroup symmetrization heat trace rearrangement inequality” and “heat trace Sobolev regularity Schrödinger perturbation Smith Zworski heat kernel asymptotics”. Checked selected opening pages of the original papers by [Smith](https://arxiv.org/pdf/1809.05614) and [Pushnitski and Sorrell](https://arxiv.org/pdf/math/0505131). Their results concern background heat trace techniques. I did not find this finite-shear window theorem in the material checked.

## Derivation and checks

- 22:22–22:24. Considered a fixed support restriction, then growing windows. Switched to the difference of the physical potentials. Retaining the free second-order multiplier gives a low-frequency fourth-power cost at the critical fugacity with saturation at high frequencies. Rechecking the mixed terms in the fixed-profile energy gave the positive term $\int W^2$. The identity $\int W^2=\int X^2 c^2$ rules out escape of the well center at bounded norm.
- 22:24–22:27. Saved the theorem, relative heat expansion and its evaluation. Initially bounding all orders above three directly would have imposed a smaller window. Subtracting the constant-potential terms through order five and using squared differences in the cyclic trace leaves the condition $\beta R^4\to0$. The proof needs the quadratic dependence on $\|W\|_2$ in all errors, including on large imaginary times. Equimeasurability supplies it for the term linear in $W$.
- 22:27–22:28. Saved the compactness and lower-bound proof. The cutoff of the Fourier projection can give tails, so the weight of the projected derivative was capped outside the window. A limit of the inverse branches might be singular at zero. The estimate for the inner boundary in equation (14) uses the local integral of $|V_0''|^2$ which tends to zero there. A separate Fourier square treats vanishing amplitude.
- 22:28–22:30. Wrote and ran the independent standard-library arithmetic checker using Python 3.14.11. Reproduce with `python -B check.py` and compare to `check-output.txt`. The weaker enclosure $3<z_*<4$ uses the proposers' convex-series method with integer square roots. The remaining checks concern algebra in the bridge, diagonal correction, branch substitutions and completed squares. They do not check operator estimates or compactness. There is no numerical spectral cutoff in the proof.

## Limit of the first proof

The theorem covers all shears supported in windows of radius $R\to\infty$ with $\beta R^4\to0$. The general lower bound, including remote tails and changes at the thermal radius, is unresolved here.

## Larger windows and independent review

- 22:30–22:38 UTC. The first independent review identified the analytic branch convention in the Mehler formula and the failure of the original unweighted error estimate for profiles translated to very high energy. This obstruction concerns the expansion, not the sign conjecture. The main text now specifies the branch.
- 22:36–22:40 UTC. Kept the energy weight $J$ in the error. Expanded free cyclic products to an order depending on the support exponent, combining oscillator and perturbation terms before estimating differences. The mixed higher terms required a change of base point and reflection. This gave the appendix for $R=O(\beta^{-1/2+\epsilon})$ with fixed $\epsilon>0$ and fixed implied constant.
- 22:40 onward. Two independent reviewers checked the extension. Added the separate derivative allocations at $j=1$ and the fixed-base explanation of reflection. Rechecked the issue tracker for both identifier formats. The final finite checks reproduce the reference output. The extension relies on analysis, including estimates uniform over the shears. The thermal scale itself, varying exponents approaching zero and unrestricted tails are outside the claim.

The trace preserves selected events and some original shell quoting. File times are used where available. The early range and drafts are superseded by the combined manuscript.
