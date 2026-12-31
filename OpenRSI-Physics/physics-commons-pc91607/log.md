# PC-91607 research and reproduction record

31 December 2026, UTC. The mathematical claim concerns only the static offsets, pressure-release boundary, aperture and normalization of [proposal 15787](https://github.com/OpenRSI-Foundation/physics-commons/issues/15787).

## Source comparison

- 10:09–10:10. Compared the Physics Commons record numbered 91607, the proposal and its comments with Zhang and Cui's [fixed proof](https://github.com/DelicateNorman/acoustic-pulling-restoration/blob/de715c706b05ca111c9e6d7a594eadf02cd414eb/proof.md) and [audit](https://github.com/DelicateNorman/acoustic-pulling-restoration/blob/de715c706b05ca111c9e6d7a594eadf02cd414eb/audit.md). Their proof establishes the local problem. Its §7 gives the proposed semicircle kernel heuristically. The phase estimates, axial deficit localization and the two packets from that work are inputs to the present [proof](proof.md).
- 10:09–10:16. Searched the Physics Commons repository for the identifier, proposal number and terms for pulling a sphere. A repeat search for the exact identifier found only the proposal. Searches for pressure-release tractor beams, restoration and finite displacements did not identify a previous proof. This search has limited coverage.
- Compared the cited background at abstract or excerpt level. [Ghanem](https://doi.org/10.1038/s41598-026-65370-2) studies elastic spheres and array-generated fields. [Silva, Lopes and Mitri](https://pubmed.ncbi.nlm.nih.gov/25004483/) treat prescribed Bessel beams and a silicone-oil sphere. [Horodynski et al.](https://arxiv.org/abs/2305.03316) use a scattering-matrix eigenproblem for optimal pulling. [Upper bound to optical forces through the multipolar control of optical beams](https://arxiv.org/abs/2606.16426) treats electromagnetic multipoles. Those descriptions do not provide the simultaneous finite-offset bound of the question. None of these four background papers is a premise of the proof.

## Checks and derivation

- 10:10–10:11. The finite displacement was represented on the two-index harmonic lattice, allowing orders of size $O(x^{1/3})$. In the interior the derivative is approximated by a bounded operator commuting with $X$ to order $1/x$. At grazing degrees the leading constant shifts have Fourier symbols $\sin\alpha\sin\beta$ for position and $\cos\alpha\sin\beta$ for the change of degree. Windowed Fourier intensities produce a positive probability distribution. At the endpoint its semicircle kernels are dominated pointwise by the unit-radius kernel.
- 10:10–10:12. Exploratory SciPy quadrature of $p$ and its derivatives after the substitution $v=y^2$ suggested a maximizer near $-0.22776$ with $\overline G$ near $1.35659$. These floating-point estimates are not needed for the theorem. The proof instead uses the single sign change in the double integral, a rational comparison at two offsets, and concavity on a compact interval.
- 10:12–10:15. Wrote [check.py](check.py) and the proof. Exact rounding and explicit remainder estimates cover 4240 concavity cells and 147 cells for the two comparisons. These inequalities exclude maxima outside the certified interval and ensure that every smaller displacement works for the same packet. No numerical search for a global optimizer enters the bound.
- 10:15–10:16. Added [diagnostic.py](diagnostic.py) as a separate normalization and sign test. It synthesizes spherical harmonics via associated Legendre polynomials. For all 441 basis vectors through degree 20 it tests multiplication by the first coordinate at four angles, the derivative blocks against a direct commutator with a trial phase, and the angular momentum identity against ladder operators, at absolute tolerance $10^{-11}$. It also compares the first 61 even moments of the azimuthal average to semicircle moments using exact fractions. These finite diagnostics do not replace the operator estimates.

## Reproduction

Run the two commands from this directory with Python 3 and its standard library.

```text
python -I -B check.py
python -I -B diagnostic.py
```

The expected outputs are [check.txt](check.txt) and [diagnostic.txt](diagnostic.txt). Only the first program is needed for the proof. The analytical argument uses the pinned local proof linked above. Codex assisted with derivations, source comparison, writing and verification.
