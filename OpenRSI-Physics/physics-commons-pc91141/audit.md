The reviewed proof.md is distributed as [solution.md](solution.md) with only the title clarified to distinguish exact pair data from triple signal stability.

# Independent audit of the seven-site counterexample

I checked SHA-256 D236CC16E043A25E3783EBD4BD06EC4E0C1700336E8DF55276572DE84C33DD32 of [proof.md](solution.md) against [PC-91141, issue 10113](https://github.com/OpenRSI-Foundation/physics-commons/issues/10113) on 2026-12-27 UTC. I find no required correction. The proposed bound concerns every fixed integer $n\ge4$, and failure for the single value $n=7$ disproves it.

## Conditions and possible failure points

* The factor with the negative coefficient is used only before convolution. The two final coefficient lists have positive total mass and a common gap at index 2. The interpolation denominator at site $j$ splits as $\prod_{\ell\ne j}(j-\ell)$ times $\frac12\prod_{\ell=0}^m(j+\ell-m-t)$ because the added factor at $\ell=j$ equals $2x_j$. Its reciprocal gives (1). The odd-moment vanishing therefore survives the mass normalization even in the signed case. The reversed list is proportional to the list with the opposite shift, giving the normalized reflection.
* For either sign of $y$, the ratio $b_2/b_1$ is strictly below 6 and bounds all subsequent ratios from above. Thus the possibly small tail coefficient at $j=6$ is also positive by $v-6u=30-u>0$. The endpoint checks and (3) leave seven sites in each probability. Each barycenter is zero by the first moments of the normalized factors.
* The fractional displacement between the two grids has distance at least $1/10$ from any integer, both directly and after inversion. Every edge of every coupling has this lower bound before contraction. The closed disk condition holds for $0<h\le1/7$. The missing site has no effect on this argument.
* The real triple uses the conjugated factor on all three legs. This gives exactly the product $-2\Im Z_A\,\Im Z_B$. Since both factors are fixed finite real measures of finite variation, Taylor remainder bounds are uniform on the entire admissible set of baselines. Orders $5$ and $11$ add to $16$. The collinear pair of baselines with first coordinates $1/2,1/2$ is admissible even though its sum lies on the boundary. The positivity of the order-16 magnitude is independently checked below.

## Direct enumeration over the algebraic parameter

As a cross-check I eliminated $u$ via $u=(26+4y^2)/(4-y^2)$, hence $6y^4-181y^2+40=0$. I ran a second calculation with rational arithmetic in the basis $1,y,y^2,y^3$, reducing all powers of degree at least four by this relation. The following formulas give a reproducible enumeration using cleared denominators.

For $t=y,-y$ convolve the list $(4-y^2,-26-4y^2,250-10y^2)$ with the six entries
$$
 B_j(t)=\binom5j\prod_{\ell=1}^j(6-\ell+t)\prod_{\ell=j+1}^5(\ell-t),\qquad 0\le j\le5 .
$$
Denote the two resulting lists by $U,V$. Both second-index coefficients vanish and both total masses equal $M=6894720-453600y^2>0$. For every lag $d=-7,\ldots,7$ the two sums of products over $i-j=d$ agree exactly. This checks full-baseline equality of the pair signals.

For the triple check I summed all $8^3$ terms
$$
 D_k=\sum_{i,j,\ell=0}^7 (i+j-2\ell)^k
       (U_i U_j U_\ell-V_i V_j V_\ell).
$$
For even $k=0,2,\ldots,14$ each of the four rational coefficients of $D_k$ was zero. At $k=16$ I obtained
$$
 D_{16}=1463976196413076145479680000000\,y+
         721655421997002223610880000000\,y^3>0.
$$
The constant shifts of the grids cancel in $i+j-2\ell$. At the equal half-baselines the coefficient of $h^{16}$ in the real triple difference is $D_{16}/(2^{16}16!M^3)$. This verifies the nonzero leading term directly from the convolution outputs. The upper bound over all baseline pairs follows from the factor argument above. No sampling of baselines or small-$h$ extrapolation is required.
