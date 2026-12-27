The reviewed file proof.md is distributed here as [solution.md](solution.md), with unchanged contents.

# PC-91024 source comparison and verification record

## Scope and prior work

The [original question](https://github.com/OpenRSI-Foundation/physics-commons/issues/9148) and the [acceptance notice](https://github.com/OpenRSI-Foundation/physics-commons/issues/9148#issuecomment-8106038114) specify arbitrary distinct positive frequencies and at most five components per spectrum. Equality is exact, and the weights have no prescribed sum. The result concerns identifiability. There is no noise tolerance or reconstruction algorithm claimed.

The principal source is X. Zhang and Z. Cui, [Eleven coincidences of two thermal spectra](https://github.com/DelicateNorman/eleven-blackbody-crossings/blob/a2332effd9056710b03bd24d720746c904ad4ef2/proof.tex), fixed commit a2332effd9056710b03bd24d720746c904ad4ef2. The source on the default branch had the same Git blob 3ea09f2dcb49ae843d3ca127452f2a25879aea33 at the comparison. I checked the [audit](https://github.com/DelicateNorman/eleven-blackbody-crossings/blob/a2332effd9056710b03bd24d720746c904ad4ef2/audit.md), [local determinant code](https://github.com/DelicateNorman/eleven-blackbody-crossings/blob/a2332effd9056710b03bd24d720746c904ad4ef2/orders.py), and [finite tests](https://github.com/DelicateNorman/eleven-blackbody-crossings/blob/a2332effd9056710b03bd24d720746c904ad4ef2/finite.py) alongside the proof. The example with eleven crossings, the local sign theorem, its use through nine temperatures, and the close-temperature result all belong to the proposal. The added steps in [the proof](solution.md) are the positive modified determinant, its use at a multiple zero, the sign of the dilation derivative by interpolation, and the resulting global zero count.

Public issue searches in Physics Commons on 2026-12-27, including the exact PC identifier, monochromatic channels, blackbodies, blackbody mixture, the source repository name and the Planck kernel, turned up no separate solution to this question. At 08:53 UTC the exact identifier and the exact phrase “monochromatic channels” each returned only #9148. [Issue #3415](https://github.com/OpenRSI-Foundation/physics-commons/issues/3415) studies singular values for a continuum sweep with unknown spectral emissivity. [Issue #10293](https://github.com/OpenRSI-Foundation/physics-commons/issues/10293) concerns approximation of a polarization signal by arbitrarily many dust layers on a band.

Literature checks used searches on inverse blackbody radiation, finite mixtures and temperature recovery, discrete frequency channels, total positivity and translated kernels, and zero bounds for extended Chebyshev systems. The scope of the closest sources is as follows.

* [Chen, Eqs. (20)–(29)](https://doi.org/10.1103/PhysRevLett.64.1193) gives a Möbius inversion of the full spectrum. The [1994 uniqueness study](https://doi.org/10.1016/0375-9601%2894%2991036-7) discusses high-temperature decay conditions in that inverse problem. [Blackbody inversion using discrete data](https://www.nature.com/articles/s41598-020-80195-3) treats numerical recovery of a temperature distribution.
* [Chluba and Sunyaev](https://arxiv.org/abs/astro-ph/0404067) and [Khatri, Sunyaev and Chluba](https://arxiv.org/abs/1205.2871) discuss physical spectral distortions from blackbody mixing. [Cyr et al.](https://arxiv.org/abs/2609.16194) review cosmic microwave background spectral distortions.
* [Novaes and Torregrosa](https://doi.org/10.1016/j.jmaa.2016.10.076) study zero counts when some initial Wronskians vanish. The elementary zero-counting implication used here is included in the proof. The additional issue here is to bound the zeros of the last Wronskian itself for an arbitrary tuple of translates.

This search found no earlier all-temperature, twelve-frequency result. The search is limited by source availability and indexing.

## Selected UTC milestones on 2026-12-27

* 08:44–08:46. Compared the accepted problem with the fixed note and checked the signed ten-column reduction. Identified a multiple zero of the frequency Wronskian as the place to test both the second frequency derivative and the first derivative in a common dilation of the temperature shifts.
* 08:46–08:49. Computed the three local determinants ending in derivatives of order 9, 10 and 11. The positive last-row combination can be sought by linear inequalities on the Taylor coefficients after the denominators are made common. A numerical search over those inequalities suggested coefficients near 26 and 846. The integers 26 and 840 work. For comparison, 27 and 860 gave additional coefficient sign changes at 456 and 491. Those failed coefficient tests give no conclusion about the function's zeros.
* 08:49–08:52. Checked the integer coefficient blocks and the leading-column tail inequality at 1800. At this cutoff the ratio of the leading column to the absolute sum of the others was about 1.478. Only the exact strict inequality is used. Wrote the proof, including the possibility of a double interpolation node and simultaneous critical points at different frequencies.
* 08:52–08:54. Rechecked the public questions, the latest proposal source and related literature. Verified [the eleven-crossing data](https://github.com/DelicateNorman/eleven-blackbody-crossings/blob/a2332effd9056710b03bd24d720746c904ad4ef2/eleven.json) by summing $w_j/((m/1000)^j-1)$ as rational numbers for $6\le j\le15$ at all twelve supplied probes. The signs alternate starting positive. Checked the modified determinant by direct integer determinants at 8649 argument pairs.

## Reproduction

Python 3.14.11 and python-flint 0.9.0 were used. Run from this folder.

    python -B check.py
    python -B direct.py

The first command checks the full proof certificate and prints the table in §4. The second provides a separate check of the modified numerator, taking only the candidate polynomial from the first file. It does not need the coefficient inequalities or any downloaded data.

Let $S(i,r)$ be Stirling numbers of the second kind. With $Z=Y-1$, define $B_i=Z^{i+1}f_i$. Expanding $(X\,d/dX)^i$ into ordinary derivatives of the geometric series gives $B_0=1$ and, for $i\ge1$,
$$
 B_i=\sum_{r=1}^i S(i,r)(-X)^r
       \sum_{q=1}^r S(r,q)q!Y Z^{i-q}.
$$
Indeed, expand $m^r$ in falling factorials and use $\sum_{m\ge1}(m)_qY^{-m}=q!Y/Z^{q+1}$ for $q\ge1$. Each $B_i$ has degree at most $i$ in either argument. With columns $j=0,\ldots,9$, take the nine rows $B_{i+j}$ for $0\le i\le8$ and append the row
$$
 B_{11+j}+26 Z B_{10+j}+840 Z^2 B_{9+j}.
$$
The negative determinant is exactly the modified numerator at common denominator $Z^{102}$, before removal of $X^{45}Y^9$. Its degree in either variable is at most $0+1+\cdots+8+11+0+1+\cdots+9=92$. The candidate after multiplication by $X^{45}Y^9$ satisfies the same bound. The second command evaluates the two polynomials at every pair in $\{1,\ldots,93\}\times\{2,\ldots,94\}$ using independent integer variables. All comparisons agreed. By polynomial interpolation in each variable this verifies identity of the two polynomials.
