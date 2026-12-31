# Independent review of the stellar-belt extension

**Verdict.** I found no unresolved error in the stated partial theorem. I reviewed [proof.md](proof.md) `B8419E0BA15714AC80275DE0403F54E69F17F93D93849DE8195DF4820DD524E3`, [check.py](check.py) `04EA25D6…`, [check_output.txt](check_output.txt) `F95637A6…` and [prior.md](prior.md) `3B67EFCF…`. The exceptional fraction below $0.123171$ is a quantitative improvement over the earlier quarter bound. Whether all maximizing maps agree almost everywhere remains open in this work.

## Inputs and scope

I compared [the original question and discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/15676), [Zhang and Cui's fixed proof](https://github.com/DelicateNorman/constant-flux-false-orbit/blob/6eb88a9b6b1d4d89f0e4d6385232bdaa543c460a/proof.md) and [the fixed proof of #15995](https://github.com/gitchw/physics-commons-contributions/blob/d08661c10cdf29fbd98394c285eafb868174854a/pc91594/proof.md). The identifier search returned those two issues. The comparison file appropriately credits cap agreement, common measurable slack, the earlier area estimate and the phase-grid algebra. The [maintainer's indicative amplitude range](https://github.com/OpenRSI-Foundation/physics-commons/issues/15676#issuecomment-8246105847) does not supply a certified upper endpoint in this proof.

For any feasible $g$, the pairing with a kernel equals $A(-q_1+cw_1)$. The zero-normalization annihilator recovers the entire waveform by Fourier testing and continuity. Averaging the dual tests preserves the normalization and leaves the primal face unrestricted. I checked the two test moments using the tangent second moment $1/4$ and the hemisphere cubic moment obtained by halving the full even quartic. These give exactly $1/4-2a/3$ and $4b/15-ca/2$. Inserting the independent amplitude certificate does imply the rectangle (2). Endpoint saturation of the dense convex average forces all its members, then the whole face, by continuity of restriction in $L^1$.

## The grid citation

Section 2 of the fixed proof of #15995 explicitly proves $V_3\cap(M\odot V_2)=\{0\}$ on almost every grid, with $M_{ij}=\sigma_{ij}\sqrt{D_{ij}}$. This is precisely the needed input. It is stronger than merely asserting the solvability of a particular moment problem. The two complementary connected block patterns give determining minors of sizes 63 and 44. The discriminant $-12(1+y^2)^2$ is nonzero as a polynomial, and the primitive quadratic has no factor depending on only one variable. Distinct cells therefore have independent square classes. The determinant term using the selected 44 radicals cannot cancel. These arguments apply in the local charts of the extension, where the sign is fixed.

The endpoint primitives remain separate functions of $x$ or $y$ even if they have a nonperiodic linear part in lifted time. Thus $D H_j$ splits into the indicated two array spaces. At almost every anchor the exceptional grids still have measure zero among the 22 remaining coordinates. For cells sharing one of the anchor coordinates one needs the section density hypotheses as well as planar density. The proof includes both. A single grid chosen at the anchor works for the whole sequence, so no uniform condition number is needed.

## Antipodal sign and first harmonic

At $n=(z,\lambda)$ in the slack set, both homogeneous pieces tend to zero separately. Replacing $n$ by $-n$ takes the complementary interval and negates only the linear integrand. The limit at the antipode is $(a+bz)r\cos\lambda/\pi$. The longitude there is $\ell=\lambda+\pi$, so the limit is **$-D_0(z)\cos\ell/\pi$**. Consequently subtracting $\alpha\cos\ell\,H_j$ leaves the limiting numerator
$$
          |D_0||\cos\ell|+\alpha D_0\cos^2\ell .
$$
This is consistent both with Fatou's lemma and with `chosen = -sign*alpha`, where the code's `alpha` is the integer $k$ in §5. The pointwise remainder is nonnegative, and the test term only requires convergence of the first longitude coefficient.

Independently, on latitude $-z$ one has $n\cdot f=(c\mu+z)/s$. Integration by parts on the $q_m$ term gives $-m q_m K_m$ while the $w_m$ term gives $2c w_m K_m+(z/s)w_m P_m$. Inserting $P_1=sU$ and $K_1=s^2W-czU$ yields $(1-bc)W-(a+bz)U=W-aU-bV$. This verifies the sign at the reflected latitude before any absolute values are taken.

## Bounds and integer arithmetic

- The quadrant substitution gives the stated quadratic in $\sin\ell$. Twice its primitive at the interior root equals $(4/3)(p+q)\sqrt{(p+q)/(4q)}$. The fallback majorant is valid even if the nodal sign comparison is inconclusive.
- The derivative estimates follow from $|\mu_z|\le1/c<2$, $|\mu_{zz}|\le s/c^3<5$, and the total variation $\pi$ of $\theta$. The product rule gives a bound $(1+c/2)36+1.01\cdot21+7/s<80$. Integrating the linear-interpolation Green function or the two midpoint Taylor remainders gives the factor $\Delta^2/8$ in both applications. The trial coefficients obey the required bounds directly.
- The minimum radius in a belt bin is at the chosen farther endpoint. The integer bracketing preserves even a negative latitude. A known sign gives a lower bound on $|D_0|$ and the zero fallback is conservative. For $k\ge0$ the cosine factor $y(1-ky/100)$ is concave and for $k<0$ it is increasing on $[0,1]$. Thus the nodal minimum bounds the bin. The sorted prefix contains exactly those integers $v$ with $pv<Q\cdot\texttt{eta}$, and integer ceiling rounds the loss upward. For $p=0$ all entries are included.
- The final cap split negates the first with an integer adjustment of one unit, within the stated tolerance. Once a box's tests are chosen the remaining expression is affine and its minimum is at a corner. The combined rounding allowance is below $20/Q$. The two closed children cover each parent and the depth guard fails explicitly. The decimal comparison also follows exactly from
$$
  2(4\cdot0.022\cdot0.123171)^2-3(0.01945-0.01060)^2
          =18930411/7812500000000000>0 .
$$

## Reproduction

I reran the provided certificate with python-flint 0.9.0 from the existing workspace installation. The original 112-bit run reproduced the recorded sums, 113 boxes, 57 leaves and depth 11. A second run of the same algorithm in memory rebuilt $\pi,c,s$ at 150 bits and used $N=1280$, $M=5120$, $Q=10^9$ and integer `eta=22000000`. It passed with 111 boxes, 56 leaves, depth 11, amplitude upper sum $0.01943982516$ and least lower endpoint $0.01061752918$ (values shown rounded).

For an independent floating-point diagnostic I integrated the original two-mode kernel by 80-point Gauss–Legendre quadrature over the visible phase interval and used 32 longitude samples. On 25 belt latitudes, three cap latitudes and five coefficient pairs (the rectangle corners and the amplitude trial), the discrepancy from the reduced first harmonic or cap formula was below $2\cdot10^{-16}$. I also compared direct angular positive-part sums with the sorted-prefix formula at all 14 weights and ten magnitudes including zero, with discrepancy below $10^{-16}$. The rigorous numerical claims use the interval certificate.
