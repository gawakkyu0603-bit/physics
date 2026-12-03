# Single-bond monotonicity of the Ising heat-bath gap on weak backgrounds and on four spins

Yohtaro Soga · Independent researcher · 3 December 2026

For any fixed finite connected ferromagnetic profile of sufficiently weak background couplings, strengthening any specified absent bond strictly decreases the actual spectral gap, for every finite strength of that bond. We give an explicit sufficient bound on the background scale and a second-order expansion of the deleted-edge slope. Separately, four spins joined by four equal positive cross bonds can have both diagonals set independently at any finite nonnegative coupling. Strengthening either diagonal, with the other held fixed, strictly decreases the gap. Both contributions use earlier arbitrary-edge quasiconcavity. The universal conjecture on finite ferromagnetic graphs remains open. [Earlier contribution by Mike N., Issue #34](https://github.com/OpenRSI-Foundation/physics-commons/issues/34) · [Earlier bridge and quasiconcavity theorem, Issue #104](https://github.com/OpenRSI-Foundation/physics-commons/issues/104)

## Weak connected backgrounds

All finite-volume statements use zero field, free spins, a finite simple graph and rate-one single-site heat-bath clocks. Let $A=A^T\ge0$ denote an entrywise nonnegative weighted adjacency matrix, with zero diagonal, connected support and zero entry $A_{uv}$ at the distinct tested endpoints. Write $E^{uv}$ for the symmetric matrix with unit entries at $uv,vu$ and zeros elsewhere. The background has couplings $tA_{ij}$ and the tested edge has strength $J$. Write $\gamma(t,J)$ for the spectral gap of the negative generator for $tA+JE^{uv}$.

**Theorem 1 (weak heterogeneous background).** For every such background profile $A$, there is $t_0(A)>0$ such that, for every $0<t<t_0(A)$, increasing **any** tested missing edge from $J_1$ to $J_2>J_1\ge0$ strictly decreases the full gap. The number of cycles and the vertex degrees are arbitrary. The value of $J_2$ can be arbitrarily large and finite. The scale threshold is for the fixed finite profile, and need not be uniform as the dimension or the profile changes. A sufficient condition expressed using only the weighted adjacency matrix is given below.

For the application to an existing bond, delete its coupling first and use that deleted weight profile as $A$; the hypothesis is on every other coupling. If deleting the bond disconnects its endpoints, [the bridge theorem of Issue #104](https://github.com/OpenRSI-Foundation/physics-commons/issues/104) applies at arbitrary background strength. Isolated components elsewhere give a minimum over component gaps and can cause plateaus.

## The weak-background limit of the deletion slope

Let $\rho=\lambda_{\max}(A)$ and choose its positive Euclidean unit Perron vector $v$. At deletion,
$$
 \lim_{t\downarrow0}\left.\frac{\partial\gamma(t,J)}{\partial J}\right|_{J=0}
   =-v^TE^{uv}v=-2v_uv_v<0.
$$
The law at $t=0$ has a highly degenerate gap; choosing one of the two tested spin observables at that point would lose this conclusion. The profile $A$ resolves the degeneracy in the entire one-spin space.

Work in the finite Euclidean space of functions on spin configurations and conjugate $-L$ by the diagonal square root of the Gibbs probabilities. Global spin reversal commutes with this similarity. The result $H(t,J)$ is real symmetric and preserves the pointwise odd subspace. In a fiber of site $i$, order the points by $\sigma_i=+1,-1$ and set $h_i=\sum_j(tA_{ij}+J E^{uv}_{ij})\sigma_j$. The local summand is exactly
$$
 B(h_i)=\frac12\begin{pmatrix}1-\tanh h_i&-\operatorname{sech} h_i\\
                   -\operatorname{sech} h_i&1+\tanh h_i\end{pmatrix}.
$$
Uniform-measure Walsh characters $\chi_S=\prod_{j\in S}\sigma_j$ diagonalize $H(0,0)$ with eigenvalue $|S|$; take them orthonormal using a common global normalization. On the odd subspace the eigenspace $P$ for eigenvalue one is the span of the $n$ one-spin functions, and its complement $Q$ has spectrum at least three. The first derivative in $t$ at zero acts by multiplication by $-\sum_{i<j}A_{ij}\sigma_i\sigma_j$. Its compression to $P$ is $-A$. Hence the $n$ first slopes for the one-spin cluster are the eigenvalues of $-A$, and the smallest one, $-\rho$, is simple. On the ferromagnetic half-line the full gap equals the odd gap by the attractive-chain increasing-eigenfunction lemma and odd symmetrization as in #104. For fixed sufficiently small $t>0$ the minimizing odd eigenvalue is simple and its normalized vector $f_t$ converges, up to sign, to $\sum_i v_i\chi_{\{i\}}$. The block comparison below gives this conclusion directly. At $t=0$, the $J$-derivative is the multiplication operator $-\sigma_u\sigma_v$; its compression to $P$ is $-E^{uv}$. The derivative of the perturbed simple symmetric eigenvalue is $\langle f_t,\partial_J H(t,0)f_t\rangle$, which converges to the displayed slope.

To propagate the strict sign at deletion, fix this background and put $g(J)=\gamma(t,J)$. For all sufficiently small $h>0$, the negative derivative gives $g(h)<g(0)$. If $g(J)\ge g(0)$ for any $J>0$, choose such an $h<J$. Arbitrary-edge quasiconcavity from the original Issue #104 would imply $g(h)\ge\min\{g(0),g(J)\}=g(0)$. Hence $g(J)<g(0)$ at every positive strength. The positive background connects all sites, so the strict interior three-point inequality applied to $0<J_1<J_2$ gives $g(J_1)>g(J_2)$. The expansion is used only at deletion. Finitely many candidate edges give a common sufficient scale for this one fixed profile. [Earlier arbitrary-edge theorem, Issue #104](https://github.com/OpenRSI-Foundation/physics-commons/issues/104)

At $t=0$ itself the isolated tested pair with independent spectators has right derivative $-1$ at deletion. For a connected background profile with at least three vertices, the small positive-$t$ slopes instead tend to $-2v_uv_v>-1$. Positive entries on other vertices give $2v_uv_v\le v_u^2+v_v^2<1$. This difference comes from splitting the multiple gap at the independent model.

## An explicit sufficient scale

Write $d_i=\sum_j A_{ij}$, $E=\tfrac12\sum_i d_i$, $C=\tfrac14\sum_i d_i^2$ and $\Delta=\rho-\lambda_2(A)>0$, where $\lambda_2$ denotes the second *largest algebraic* eigenvalue. Put $\eta=tE,\ b=2-2\eta,\ D=C+E^2/b$. Sufficient inequalities for a specified $uv$ are
$$
 \eta<1,\qquad tC<\Delta,\qquad
 2\sqrt{\left(\frac{tD}{\Delta-tC}\right)^2+
         \left(\frac{\eta}{b}\right)^2}
       +\frac t2(d_u+d_v)<2v_uv_v.                 \tag{1}
$$
Use the smallest margin over the tested pairs for a simultaneous bound. The left side tends to zero for fixed $A$. If input weights are algebraic, (1) can be certified by algebraic comparisons or outward-rounded enclosures with strict margins.

To see (1), $\|B'(h)\|=\|B''(h)\|=\operatorname{sech}(h)/2\le1/2$. This follows by differentiating its two real traceless coordinates, proportional to $(-\operatorname{sech}h,-\tanh h)$. Fiber blocks for a fixed site are disjoint. Summing their sitewise norm bounds gives
$$
 \|H(t,0)-H(0,0)\|\le\eta,\quad
 \|H(t,0)-H(0,0)-t\partial_tH(0,0)\|\le Ct^2,\quad
 \|\partial_JH(t,0)-\partial_JH(0,0)\|\le t(d_u+d_v)/2.
$$
Take a normalized odd gap eigenvector $f$ with eigenvalue $\lambda$. Testing the unit vector $v$ in the one-spin sector yields
$\lambda\le 1-t\rho+Ct^2$, and in any event $\lambda\le1+\eta$ by norm comparison. The complementary block $QH(t,0)Q-\lambda I$ is bounded below by $bI$; the off-diagonal block norm is at most $\eta$. Elimination gives
$\|Qf\|\le(\eta/b)\|Pf\|$. The reduced matrix on $P$ at $\lambda$ differs from $I-tA$ in norm by at most
$Ct^2+\eta^2/b=t^2D$. For $\beta=(1-\lambda)/t\ge\rho-tC$,
$\|(A-\beta I)Pf\|\le tD\|Pf\|$.
On the complement of $v$ inside $P$ the distance from $\beta$ to the remaining spectrum is at least $\Delta-tC$. Consequently the sine of the angle from $f$ to $v$ is bounded by the square root in (1). An eigenspace of dimension two would contain an $f\perp v$; (1) rules this out. Finally the trace norm of the difference of two unit-vector projections is twice the sine of their angle, while $\|\partial_J H(0,0)\|=1$. This bounds the test-eigenvalue derivative by $-2v_uv_v$ plus the left side of (1), proving strict negativity.

### A concrete cyclic example beyond a deleted linear gap mode

On four vertices take all five background bonds of $K_4\setminus\{12\}$ of equal strength $t>0$, and vary the sixth $J_{12}$ from zero to arbitrarily large strength. Its adjacency eigenvalues are $(1+\sqrt{17})/2,0,-1,(1-\sqrt{17})/2$. With $\rho=(1+\sqrt{17})/2$, the Perron vector has equal entries at the two degree-two endpoints and $2v_1v_2=4/(4+\rho^2)>1/3$. Here $E=5,\ C=13/2,\ \Delta=\rho>5/2$. For $0<t\le1/100$, the two terms under the square root in (1), before squaring, are less than $1/10$ and $1/30$ respectively, and $t(d_1+d_2)/2\le1/50$. The left side is therefore at most $2\sqrt{1/100+1/900}+1/50<1/3$. This rational range certifies strict monotonicity independently of rounding in the numerical table.

This example, with five equal strictly positive background bonds, cannot be obtained by simply substituting a positive linear gap observable into #34. In a linear combination of the four spins, updating either degree-three vertex creates a Walsh cubic on its three neighbors with coefficient $(\tanh(3t)-3\tanh t)/4\ne0$. These two cubic monomials are different. Hence any linear eigenfunction must have zero coefficients on both degree-three vertices. Both remaining endpoints have the same conditional mean $ \tfrac12\tanh(2t)(\sigma_3+\sigma_4)$; its coefficient vanishes only if their coefficients sum to zero. There is consequently no nonzero linear eigenfunction with nonnegative coefficients in the deleted graph at any $t>0$. This distinguishes the mechanism of the present example from the earlier linear-gap sufficient condition.

## The quadratic correction to the slope

A refinement uses the original generator $K=-L$ without the symmetric similarity, still represented in the uniform-measure Walsh basis. Let $M=M(b)=A+bE^{uv}$. The perturbation scalar $b$ here is a dimensionless bond direction, distinct from the block-separation constant in (1). For $b$ near zero the top eigenvalue of $M$ stays simple. Write $\rho(M),v(M)$ for its local eigenvalue and unit eigenvector continuing from the positive Perron vector at $b=0$, and put $s_i=\sum_jM_{ij}^2$. Along the weak family with all bonds scaled by $t$,
$$
 \gamma(t,tb)=1-t\rho(M)+t^3 c(M)+O_A(t^4),\qquad
 c(M)=\rho(M)\sum_i s_i v_i(M)^2
       -\frac23\sum_{i,j}v_i(M)M_{ij}^{\,3}v_j(M).             \tag{2}
$$
Here the second argument $\gamma(t,tb)$ measures the tested bond. For negative $b$ the notation refers only to the analytic continuation of the odd eigenvalue when needed; the physical full-gap identification in the theorem is ferromagnetic.

Indeed $K\chi_{\{i\}}=\chi_{\{i\}}-\tanh(t\sum_j M_{ij}\chi_{\{j\}})$.
The one-spin block is $I-tM+t^3B+O(t^5)$, with column $i$ entries $B_{ji}=M_{ij}s_i-\tfrac23 M_{ij}^3$. The block from one-spin functions into $Q$ has order $t^3$; the reverse block has order at most $t$, because both sectors are invariant at $t=0$. The Schur correction at $\lambda$ near 1 is thus $O(t^4)$. Write $\lambda=1+t\mu$ and divide the reduced equation by $t$. The resulting matrix is jointly analytic in $(t,b,\mu)$ near the simple eigenvalue $\mu=-\rho(A)$. The simple-root implicit function theorem gives an analytic $\mu(t,b)$; the $t^2$ coefficient is $v^TBv=c(M)$. This proves (2) with a jointly analytic remainder after division by $t^4$. Consequently
$$
 \left.\partial_J\gamma(t,J)\right|_{0}
   =-2v_uv_v+t^2\left.\frac{d}{db}c(A+bE^{uv})\right|_{b=0}
      +O_A(t^3).
$$
In particular, the term linear in background strength in this bond derivative vanishes. The distinction between a joint analytic remainder and merely pointwise $O(t^4)$ matters for differentiating the estimate.

## Numerical stress tests and scope

The accompanying `verify_weak.py` assembles the actual odd symmetric heat-bath matrix and its bond derivative directly from the hypercube fibers. The retained data are in `numerical-results.json`. The following estimates are ordinary floating-point diagnostics, not the logical proof of (1).

| Background | Limiting bond slope | Largest $t$ satisfying the displayed sufficient test, approximately | Predicted $t^2$ slope coefficient | Observed coefficient at $t=10^{-3}$ |
|---|---:|---:|---:|---:|
| Unit $K_4$ with tested bond removed | −0.378732187 | 0.019331367 | 0.70039717 | 0.70444620 |
| Nearly equal triangles joined by a 0.002 edge | −0.184751855 | 0.00000904479 | 0.11327631 | 0.11381199 |
| Strong triangle with weakly coupled tail | −0.000225700851 | 0.0000151936 | −0.00075571 | −0.00075481 |

For these examples the program also compares Hellmann–Feynman derivatives with one-sided finite differences; proximity to an eigenvalue crossing can impair the latter. A separate seeded set of 140 heterogeneous connected graphs on 4 through 8 vertices at five background scales gave 700 checked slopes. Of these, 688 were below $-10^{-8}$ and twelve were within $10^{-8}$ of zero. None exceeded $10^{-8}$. The smallest numerical gap separation exceeded the imposed $10^{-9}$ threshold. These small systems do not determine the sign for arbitrary backgrounds. In particular a narrow bottleneck in $A$ can make either $v_uv_v$ or $\Delta$ very small, shrinking the provable scale in (1).



For the four-vertex graph the separate theorem below removes the restriction on the common fixed background strength. Neither result establishes the unrestricted finite-graph conjecture.

## Four spins with independently chosen diagonal couplings

**Theorem 2.** On four free spins at zero field and with rate-one heat-bath clocks, give the four edges $13,14,23,24$ the same coupling $t>0$. Fix $J_{34}=K$ at any finite $K\ge0$. Then increasing $J_{12}=J$ from any finite $J_1\ge0$ to any finite $J_2>J_1$ strictly decreases the full gap. Exchanging the two vertex pairs gives the statement with $12$ and $34$ interchanged. In particular, five equal background couplings $K=t$ obey the comparison at **every** $t>0$.

### Reduce the actual gap to four coordinates

An increasing nonconstant gap eigenfunction exists at every nonnegative set of couplings. Its odd part has different values at the all-plus and all-minus configurations. Averaging over the independent swaps $1\leftrightarrow2$ and $3\leftrightarrow4$ retains that difference, commutes with the generator and leaves a gap eigenfunction in the odd pair-symmetric sector. The minimum eigenvalue there is consequently the full gap.

Write $a=(\sigma_1+\sigma_2)/2$, $b=(\sigma_3+\sigma_4)/2$. A pair-symmetric function lives on nine states $(a,b)$. An odd one is determined by the representatives $(1,1),(1,0),(0,1),(1,-1)$ and vanishes at $(0,0)$. Define $x=e^{-2t}, y=e^{-2K},z=e^{-2J}$. If the updating pair has mean $o$, the other has mean $k$, and the spin chosen has sign $s$, there are $1+os$ such spins. Each flips at rate $R/(1+R)$ with
$$
 R=d^{s(2o-s)}x^{2sk},\qquad
 d=z\text{ for pair }12,\qquad d=y\text{ for pair }34 .
$$
Its own mean changes from $o$ to $o-s$. These rules specify the four-dimensional matrix $H$ of the negative generator, using a sign change when the new pair of means is the negative of a representative. They retain both possible signs on a broken pair.

### An exact sign certificate on an open square

First let $K>0$, so $0<x,y<1$. At deletion put $P(\ell)=\det(H(x,y,1)-\ell I)$ and $Q(\ell)=\partial_z\det(H(x,y,z)-\ell I)|_{z=1}$. In forming these polynomials, one clears the denominators at deletion by multiplying each row of the matrix and its differentiated row by the same scalar. The sum of the four determinants with one differentiated row is therefore multiplied by the same overall scalar as $P$. Their factors independent of $\ell$, as well as the denominators, have no zero on the physical open square. The [pair-count implementation](two_parameter.py) and [integer sign test](bernstein_two.py) perform these checks.

The primitive $\ell$-dependent polynomials have degrees four and three. Their resultant, up to a nonzero constant, is
$$
 (y+1)y^2 x^6(x-1)^4(x+1)^4 (x^2+y)(1+x^2y)\,F(x,y),
$$
where $F$ has degree 32 in $x$ and 14 in $y$. Its raw monomial coefficients have mixed signs. Set $x=u/(1+u),y=v/(1+v)$. In
$$
 (1+u)^{32}(1+v)^{14}F\!\left(\frac{u}{1+u},\frac{v}{1+v}\right)
$$
the 495 coefficients comprise 467 positive integers and 28 zeros. The largest is $3374138455351296$. The certificate is reproducible from the four small matrices above. If $f_{ij}$ are the coefficients of $F$, the translated coefficient at $u^h v^k$ is
$$
 \sum_{i\le h,\;j\le k} f_{ij}{32-i\choose h-i}{14-j\choose k-j}.
$$
The constant need not be positive. Since $u,v>0$, any positive coefficient suffices once the others are nonnegative. Thus $P$ and $Q$ have no common root on the open square.

The restriction $H(x,y,1)$ is reversible in the appropriate weighted inner product and hence diagonalizable. At a repeated eigenvalue its corank after shifting would be at least two. Every first derivative of its determinant would then vanish, contradicting the nonzero resultant. The least eigenvalue at deletion is consequently simple everywhere on this connected square. The implicit derivative with respect to the physical coupling is continuous and nowhere zero because $dz/dJ=-2$ at deletion.

### Fix the sign and propagate to arbitrary strength

At $x=y=1/2$, the characteristic polynomial and its **physical** $J$ derivative have respective numerators, both over 675,
$$
 \begin{aligned}
 675\ell^4-5025\ell^3+12200\ell^2-10652\ell+2160,\\
 1107\ell^3-5925\ell^2+8896\ell-3248 .
 \end{aligned}
$$
The quartic is positive at zero and negative at $3/10$. On $[0,3/10]$ both its $\ell$ derivative and the second polynomial are negative, as one sees by upper bounding their positive nonconstant terms at $3/10$ and removing their negative quadratic terms. The negative generator is nonnegative, with no zero in the odd sector. Its lowest root thus lies in this interval, and $\partial_J\gamma=-P_J/P_\ell<0$. Connectedness and nonvanishing fix that sign for the deleted edge for every $t,K>0$. The strict-negative-slope argument following Theorem 1 then yields strict monotonicity between all finite strengths $J_1<J_2$. There is no perturbative smallness assumption in this argument. An [independent Walsh calculation](review_k4.py) reconstructs both the restricted generator and its physical derivative using spin monomials.

At $K=0$ the **deleted** positive graph is the four-cycle $K_{2,2}$. Its gap is attained by a nonnegative spin-linear eigenfunction by Corollary 1.2 of Issue #34. In this homogeneous four-cycle, $f=\sum_i\sigma_i$ has eigenvalue $1-\tanh(2t)$, since each conditional mean is $\tanh(2t)/2$ times the sum of its two neighboring spins. Corollary 1.1 of #34 bounds the gap after adding $J$ above by the deleted one. Taking $0<J_1<J_2$ in the strict interior three-point comparison of #104 gives strict decrease. At $J_1=0$, insert any intermediate positive strength and use the weak deletion comparison followed by the strict interior comparison. Thus the boundary of the square is included for all $t>0$. At $t=0$ the two separate dimers instead have gap $\min\{1-\tanh J,1-\tanh K\}$. For $K>0$ it is constant on $0\le J\le K$. This accounts for the strict positive-cross-coupling hypothesis. [Earlier linear-gap comparison, Issue #34](https://github.com/OpenRSI-Foundation/physics-commons/issues/34) · [Quasiconcavity and strict interior comparison, Issue #104](https://github.com/OpenRSI-Foundation/physics-commons/issues/104)

[Source comparison](literature.md) · [Numerical and symbolic verification](verification.txt) · [Adversarial review](independent-review.md)

[Earlier supplementary comment on Issue #104, edge-deletion derivatives and strong-bond relaxation](https://github.com/OpenRSI-Foundation/physics-commons/issues/104#issuecomment-7375124130)
