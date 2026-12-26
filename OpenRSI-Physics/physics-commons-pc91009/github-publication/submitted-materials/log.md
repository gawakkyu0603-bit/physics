# Work record for PC-91009

26 December 2026 UTC. AI-assisted analysis and proof development with OpenAI Codex, including two separate mathematical audits.

## Scope of the search

I checked [Zhang and Cui, #9001](https://github.com/OpenRSI-Foundation/physics-commons/issues/9001), including their [fixed TeX note](https://github.com/DelicateNorman/tidal-envelope-inference/blob/ff0f82435c6cf0ea3935fcf36efb35ccdd2c3657/proof.tex), [depth estimate](https://github.com/DelicateNorman/tidal-envelope-inference/blob/ff0f82435c6cf0ea3935fcf36efb35ccdd2c3657/mean.py) and [development record](https://github.com/DelicateNorman/tidal-envelope-inference/blob/ff0f82435c6cf0ea3935fcf36efb35ccdd2c3657/log.md). The normalization, representation of the data, uniform suppression of the nonlinear term, Chebyshev test, shifted Fourier frequencies and explicit Poisson identity all have antecedents in that note.

I checked Physics Commons through 21:33 UTC using both problem-number formats, the source repository name and words from the title. I found the proposal and no earlier solution in the indexed results. Searches also covered tidal Love numbers and finite radial data, moment recovery, products of Jost solutions, Fredholm determinants and entropy formulas on the circle. This comparison is limited to the material identified.

- [Yip and Leung](https://arxiv.org/abs/1709.02469) give related tidal and moment conventions. I use the exact forward prescription of the question.
- [Daudé, Macià, Meroño and Nicoleau](https://arxiv.org/abs/2402.06321) discuss the Born approximation in the radial Calderón problem. This is background on nonlinear radial data.
- [Ramm](https://arxiv.org/abs/math-ph/0008002) treats completeness of products in inverse problems. [Gesztesy and Makarov](https://arxiv.org/abs/math/0312267) treat semiseparable Fredholm determinants. The Wronskian method, determinant reduction and geometric-mean extremum are classical tools. I derive the versions needed here. I found no formula there for this constrained physical diameter.

## Development, tests and decisions

- 21:20–21:24. Recast the contrast constraint as a cycle series using the principal minors of the exponential kernel. An attempt to require a small unweighted Riccati response would have imposed an extra constraint. I instead used solutions of a linear second-order equation and corrected the difference via a triangular operator. In the upper bound, averaging the two inputs is justified by convexity of the exact contrast cost.
- 21:26–21:28. Wrote the upper estimate and the correction step. In bounding a convolution with an interval, the weighted integral of the primitive is needed as well as its supremum. The tail estimate in (6) supplies it. Earlier draft snippets are superseded.
- 21:29–21:32. Used a positive trigonometric polynomial with prescribed phase. The low Fourier projection removes the leakage from higher odd harmonics exactly. Strict feasibility allows the correction without leaving the contrast class. The finite box algorithm in Section 6 is a proof of computability. I did not run that exhaustive algorithm.
- 21:31–21:36. A separate reviewer developed a faster two-sided calculation for the resulting variational formula. Another reviewer checked it using a different determinant recurrence. Both reports, including derivations, are in [audit.md](audit.md). I included the first computation as [check.py](check.py), added assertions for the rounded endpoints and reran it. The integers chosen by ordinary floating point are only trial inputs. The inequalities use python-flint 0.9.0 (Arb) at 128 bits. The run used CPython 3.14.11. The [saved output](check-output.txt) is for 16,384 cells.

## Numerical interpretation

The default check gives $0.2985891<C<0.2986529$ for the limiting constant in (1). The enclosure is supplementary to the proof. It is not a finite-degree error estimate for physical profiles. The trace records selected technical steps from the main work and the first review, including intermediate versions. The final exposition and checker are authoritative for reproduction.
