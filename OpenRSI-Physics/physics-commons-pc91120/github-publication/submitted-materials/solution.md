# An exact two-hole separation for the specified STO-3G algorithms

**Answer to [PC-91120, Issue 9329](https://github.com/OpenRSI-Foundation/physics-commons/issues/9329).** Yes, under the four stated conditions. The fragment can be the entire molecule. The determinant space in this construction has dimension $M^2$. The classical failure occurs **even at full budget** because the prescribed algorithm stops when the selected eigenvector has zero external residual.

The initial determinant has an inverse-polynomial component in the true ground state. The very first two-dimensional diagonalization selects a different symmetry sector, where its lowest vector is already an exact eigenstate of the entire Hamiltonian. Real-time sampling from the original determinant retains the ground component. This example concerns the specified algorithm pair. It gives no computational hardness claim for general classical algorithms, and the compactness parameter in the question permits polynomial dimension.

## 1. Two holes and small integral certificates

Use two H atoms and $M-2$ He atoms, hence $2M-2$ electrons in $M$ spatial orbitals. With the whole molecule as fragment there is no bath or frozen core. Relative to a fully occupied shell there is one hole of each spin. Up to a common energy constant and individual determinant signs the Hamiltonian on the two holes is
$$
 T=-F\otimes I-I\otimes F+W,\qquad
 F=h+G(I),\qquad W_{ij,kl}=(ik|jl). \tag{1}
$$
For example, use the basis obtained by applying $a_{i\uparrow}a_{j\downarrow}$ to the full shell. Substituting creation for annihilation and normal ordering gives the negative full-shell Fock operator for each missing electron. The two remaining holes have opposite spins and the interaction has the displayed positive sign. Equivalently the single contractions sum to $-h-2\sum_l(\cdot\cdot|ll)+\sum_l(\cdot l|l\cdot)$, and the two opposite-spin quartic orders cancel the factor $1/2$. The operator $W$ is positive as a compression of Coulomb repulsion on a spatial tensor product. Both $T$ and $W$ commute with interchange of the two tensor factors. The signs in this convention do not affect diagonals, absolute couplings or residual vanishing. The omitted constant does not affect any comparison or time-evolution probability.

We use the following isolated dimers. The normalized even and odd orbitals are denoted by $g,u$. Set $J_{ij}=(ii|jj)$, $K_{gu}=(gu|gu)$. All entries of the next table have error less than $0.001$, and each raw dimer overlap matrix has spectrum in $(0.05,2)$.

| Dimer and distance | $h_g$ | $h_u$ | $F_g$ | $F_u$ | $J_{gg}$ | $J_{uu}$ | $J_{gu}$ | $K_{gu}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| H at $1/2$ | -1.580 | 0.108 | 0.511 | 2.234 | 0.757 | 0.791 | 0.747 | 0.160 |
| He at $1/2$ | -4.710 | -2.049 | -1.923 | 0.778 | 1.013 | 1.054 | 0.998 | 0.222 |
| He at $4$ | -2.441 | -2.423 | -0.892 | -0.860 | 0.646 | 0.660 | 0.653 | 0.403 |

The accompanying ball-arithmetic certificate checks this table and one four-atom determinant below. It uses the [Basis Set Exchange STO-3G table](https://github.com/MolSSI-BSE/basis_set_exchange/blob/master/basis_set_exchange/data/sto/STO-3G.1.json) and checks separately the [rounded PySCF table](https://github.com/pyscf/pyscf/blob/master/pyscf/gto/basis/sto-3g.dat). Take the former to specify the generator. The same proof works for the latter. The tables use normalized primitives. For definiteness also normalize each contracted AO for the molecular Löwdin step, multiplying **each** raw AO index of $S,h$ and the repulsion integrals by its original $S_{ii}^{-1/2}$ before orthogonalizing. The certificate checks $|S_{ii}-1|<10^{-7}$ and the overlap bounds in either convention. The dimer symmetry orbitals are unchanged. If unnormalized contractions are used instead, omit the diagonal scaling throughout the molecular calculation, including the density output. The Löwdin coordinate matrices may differ.

Here are the formulas to reproduce the finite checks. For primitive exponents $\alpha,\beta$, coefficients $c,d$, centers $A,B$, put $p=\alpha+\beta$, $m=\alpha\beta/p$, $P=(\alpha A+\beta B)/p$. The weighted overlap is
$$
 w=cd(2\sqrt{\alpha\beta}/p)^{3/2}e^{-m|A-B|^2}.
$$
Multiply $w$ by $m(3-2m|A-B|^2)$ for kinetic energy and by $-2Z\sqrt{p/\pi}\,B_0(p|P-C|^2)$ for a nucleus $(Z,C)$, with $B_0(t)=\int_0^1 e^{-tv^2}\,dv={}_1F_1(1/2;3/2;-t)$. For another pair $(w',p',P')$, the repulsion contribution is $2ww'\sqrt{\mu/\pi}\,B_0(\mu|P-P'|^2)$, $\mu=pp'/(p+p')$. These follow by completing squares and using $1/r=(2/\sqrt\pi)\int_0^\infty e^{-v^2r^2}\,dv$. Sum over primitives. In the raw AO basis full occupation uses $S^{-1}$ in the Coulomb–exchange contraction.

## 2. A nonvanishing test for four atoms

Place a short He dimer at $(\pm1/4,0,0)$ and the H dimer on the $z$ axis at $R,R+1/2$. Write $X$ for the normalized odd He orbital under $x\mapsto-x$. We want the exact molecular ground state to have a small but nonzero coordinate on $X\otimes X$. We avoid any assumption that a tiny Gaussian amplitude dominates all other contributions.

Use raw spatial vectors $v_0,v_1,v_2,v_3$ equal to the He difference, He sum and the two H AOs. For this auxiliary test always take the tabulated contractions directly before any diagonal rescaling. The full-shell Fock operator and the physical subspace are independent of such rescaling. In the seven-dimensional symmetric tensor subspace even under the reflection, take the four squares $v_i\otimes v_i$, then $v_i\otimes v_j+v_j\otimes v_i$ for $(i,j)=(1,2),(1,3),(2,3)$. With their Gram matrix $G_7$ and bilinear form $K_7$ of (1), put
$$
 A_7=G_7^{-1}K_7,\qquad
 d(R)=\det[e,A_7 e,\ldots,A_7^6e],\qquad e=(1,0,\ldots,0)^t .
$$
Before changing to these seven vectors the two forms in raw coordinates are
$$
 S_{ik}S_{jl},\qquad
 (ik|jl)-F_{ik}S_{jl}-S_{ik}F_{jl}.
$$
The certificate gives $-0.000115<d(1)<-0.000114$ with either table. The function $d$ is real analytic on $R>0$ by the integral formulas and positive definiteness of the Gram matrices. Thus every open subinterval there contains a rational $R$ with $d(R)\ne0$.

For use later, if $\lambda_{\min}(S)>.04$, $\|T\|<10$ and the ground state $v$ belongs to this seven-dimensional subspace, then
$$
 |d(R)|\le 10^{50}|\langle X\otimes X,v\rangle|. \tag{2}
$$
Indeed the map from seven coordinates into an orthonormal basis has least singular value at least $.04$, since the raw coefficient tensors are orthogonal with lengths at least one. The seed vector has physical norm at most $5$ when $\|S\|\le 2.1$, as here. In an eigenbasis the physical determinant equals the product of the seed coordinates times the Vandermonde determinant of the seven energies. Bound the latter by $20^{21}$ and use $.04^{-7}5^7 20^{21}<10^{50}$. The first coordinate factor uses the seed proportional to $X\otimes X$.

## 3. Generator and large-distance estimates

Set $M=2r+2048$, $D=M^2$, $T_{\rm sep}=M^{100}$. For each $M$ test all rational $R=j/l$ with $1\le j,l\le M$ and $R\ge10^{100}$. Evaluate $d(R)$ with absolute error at most $M^{-2}$ and retain values whose computed magnitude exceeds $2/M$. Choose the largest retained $R$. The search is deterministic, using the approximation rule in Section 7. If there is no retained value use the fallback below. For every fixed interval above $10^{100}$, one fixed rational in it eventually passes. Thus the main case holds for every sufficiently large $M$ and the chosen $R$ tends to infinity, with $|d(R)|>1/M$.

In the main case use the four atoms of Section 2. Add a short He dimer at $(0,\pm1/4,T_{\rm sep})$, with normalized odd orbital $Y$ under $y\mapsto-y$. The remaining atoms are long He dimers on the $z$ axis at heights $jT_{\rm sep},jT_{\rm sep}+4$, successively from $j=2$. In the fallback take the H dimer at $0,1/2$ on the $z$ axis and all other atoms in long He dimers from $j=1$. Order atoms as described, using the negative displacement first in each transverse pair. In either case all atoms are in the fragment.

We detail bounds for discarding distant interactions. Direct sums below mean that the one-electron and Fock matrices are block diagonal, and that the repulsion acts only when all four orbitals belong to the same block. For a system of $m$ atoms here with blocks of size at most four, suppose that distinct blocks have centers of their AOs and their within-block primitive product centers separated across blocks by at least $b\ge10^{50}$. Assume the individual overlap matrices have spectra in $[.04,2.1]$. If $10^{10}m^2/b<.001$, the change on combining the blocks satisfies
$$
 \|\Delta S\|\le 10^{10}m^2/b,\qquad
 \max(\|\Delta h\|,\|\Delta F\|,\|\Delta W\|,\|\Delta T\|)
 \le 10^{40}m^{12}/b . \tag{3}
$$
The last four operators are in symmetric Löwdin coordinates. To verify these deliberately loose bounds, each primitive exponent is between $.16$ and $7$ and coefficient magnitude below one. A cross-block primitive pair carries $e^{-.08 d^2}$ or smaller at distance $d\ge b$, also after including the kinetic polynomial with the bound $10^4/b$. For two separated product centers, or a separated product center and nucleus, the Boys factor including its prefactor is bounded by inverse distance by extending the defining integral to infinity. All other such factors are bounded by 10. Summing at most 81 primitive combinations and $m$ nuclei bounds all raw entry differences by $10^8m/b$ and the original entries by $10^8m$. Matrix or tensor operator norms cost at most $m^2$ times an entry bound. The inverse square roots have norm at most 6 and their difference is bounded by $10^3\|\Delta S\|$ by integrating the resolvent identity against $t^{-1/2}dt/\pi$ for $t>0$. Telescoping up to four factors in the transformed integrals and bounding the full Fock contraction by $3m^2$ times the largest transformed entry error gives (3).

Apply (3) first to the four-atom block with $b=R/2$, then to the full assembly of blocks with $b=T_{\rm sep}/2$. For the latter, $2\cdot10^{40}M^{-88}<M^{-60}$. The four-atom correction is less than $10^{-50}$. The total perturbation from isolated dimers is below $10^{-40}$ and tends to zero. In particular the full overlap has spectrum in $(.04,2.1)$. In the dimer limit $\|h\|<5$, $\|F\|<2.3$, and $\|W\|<4.3$ by positivity and the trace of each dimer block $J_{gg}+2J_{gu}+J_{uu}$. Hence $\|T\|<10$ also for the stated assemblies.

The isolated H odd orbital $u$ has $F_u>2.233$, and every other full-shell Fock eigenvalue is below $.780$. The two-hole trial $u\otimes u$ has energy below $-3.67$ by (1). On its orthogonal complement positivity of $W$ bounds the energy below by $-2.235-.780=-3.015$. These bounds with perturbation give a unique ground state with gap greater than $.6$. They apply also to the four-atom system alone. Its ground state is symmetric and reflection-even since it has nonzero projection on $u\otimes u$.

The additive constant in (1) is $E_{\rm nuc}+\operatorname{tr}(h+F)$, the full-shell energy. Each long He dimer contributes less than $-5$, and the other dimers together contribute less than 20. Cross nuclear repulsions are below one by the separations, and (3) bounds the trace corrections by less than one (apply the four-atom estimate just on that block). Consequently every physical sector energy is negative here, so even retaining ambient zero eigenvalues in a projected matrix would leave its minimum unchanged.

When the four-atom block is kept exact and the remaining blocks are separated, both holes in the ground state still belong to that block, by the same orthogonal-complement bound. Adding the interblock correction of norm below $M^{-60}$ changes the unit ground vector, after choice of sign, by at most $10 M^{-60}$ by projection onto the old excited space. The isolated directions $X,Y$ in Löwdin coordinates remain the exact normalized AO differences because each reflection has a one-dimensional odd subspace. Thus in the main case, writing $c_{ij}$ for the two-hole ground components,
$$
 |c_{XX}|\ge 10^{-50}/M-10M^{-60},\qquad |c_{YY}|\le10M^{-60},\qquad
 c_{XY}=c_{YX}=0. \tag{4}
$$
The last zeros follow by the two reflections. The analytic search is needed only for the first inequality.

## 4. Orbitals, reference and exact stopping

In the fallback use the even and odd H orbitals and leave the other Löwdin orbitals unchanged. For the two H columns take their unnormalized sum and difference in the rational input matrix. The reference starts with both holes in $u$, the orbital with largest $h_{ii}$ by the table and (3). Any move of one hole raises its diagonal by the estimate on the orthogonal complement in Section 3, so this is also the final reference. Its overlap exceeds $0.1$, for example by the spectral gap above the trial energy and $\|T\|<10$.

In the main case put
$$
 A=(X+Y)/\sqrt2,\qquad B=(X-Y)/\sqrt2 .
$$
These have rational coordinates $\pm1/2$ on the four transverse Löwdin orbitals. Use them first. The other four directions of the six special atoms can be taken to be the two H Löwdin orbitals and the normalized sum and difference of the two normalized even He orbitals. These too have rational coordinates. Let $m$ be the largest power of four at most $(M-2)/4$, so $m>(M-2)/16$. With each of those four directions group $m-1$ unused long-dimer Löwdin orbitals in canonical order. Rotate each group by the normalized Sylvester Hadamard matrix of order $m$ (tensor powers of the two-by-two sign matrix divided by $\sqrt m$ overall). Leave unused orbitals alone. This entire ordered orthogonal matrix is the rational input, with Gram–Schmidt doing nothing. Both input matrices have least singular value at least one.

For every orbital $j$ other than $A,B$, its squared projection on the six special atoms is at most $1/m$. Thus by (3) and the table, $h_{jj}<-2.35$ and $F_{jj}<-.81$ since $m\ge256$. By reflection symmetry $h_{AA}=h_{BB}$ and $F_{AA}=F_{BB}$. These entries are respectively within $.002$ of $-2.049$ and $.778$. The closed-shell initializer therefore leaves both holes in one of $A,B$. In (1) the diagonal with holes $i,j$ is $-F_{ii}-F_{jj}+J_{ij}$. In particular any diagonal with at least one other orbital is positive. For the four remaining determinants we have
$$
 J_{AA}=J_{BB},\qquad
 J_{AA}-J_{AB}=2(XY|XY)>0,\qquad
 K_{AB}=\tfrac14(XX-YY|XX-YY)>0. \tag{5}
$$
In this notation $XY$ denotes the pointwise product. Its Coulomb cross terms with $X^2$ or $Y^2$ vanish by reflection. The two strict signs follow from strict positive definiteness of the Coulomb form on nonzero real Gaussian products and their finite sums, by the Fourier multiplier $4\pi/|\xi|^2$. The two factors $X,Y$ are nonzero real analytic functions, so their product is nonzero. Their squares differ, for instance on the plane $y=0$ where $Y$ vanishes and $X$ does not vanish identically. No cutoff of small integrals is used.

At infinite separation $J_{AA}=J_{AB}$ is half the short He $J_{uu}$. By (3) both are below $.54$ at the actual geometry. The diagonals with both holes among $A,B$ are consequently negative. The prescribed single-swap descent moves exactly once and terminates with $A,B$ or $B,A$ as the ordered hole pair. The two choices are equivalent in what follows. By (4) its ground amplitude has magnitude
$$
 \tfrac12|c_{XX}-c_{YY}|\ \ge\ M^{-20}. \tag{6}
$$

For every budget at least two, the opposite assignment of the two holes is active by $K_{AB}>0$. It has the **unique infinite score**, since its diagonal equals the current one and all other diagonals are strictly larger. The first batch has size one. In the resulting two-dimensional space the lower vector is the antisymmetric tensor
$$
 (A\otimes B-B\otimes A)/\sqrt2
 =-(X\otimes Y-Y\otimes X)/\sqrt2 .
$$
This vector is an exact eigenvector. In fact among antisymmetric tensors the simultaneous odd space of the two reflections has dimension one, since only $X$ is odd for the first reflection and only $Y$ for the second. Each reflection and tensor interchange commute with $T$. Therefore the entire external residual vanishes, and the algorithm stops regardless of its remaining budget. The selected space is orthogonal to $u\otimes u$ in the dimer coordinates, hence its minimum is at least $-3.016$ by Section 3. The same holds for budget one. The error exceeds chemical accuracy by a fixed margin.

The overlap (6) applies to the initial determinant. It does not apply to the selected antisymmetric eigenvector, which is orthogonal to the ground state. This distinction is essential to the example.

## 5. Compactness and the fixed time grid

The dimension $M^2$ itself suffices for the required polynomial compactness. To check the separate leading-weight condition, the exact ground vector approaches the isolated H dimer ground vector in norm by (3), the search property $R\to\infty$ and the gap. The latter vector has both holes on the H atoms. In the rotated basis each coordinate of this vector is bounded by $1/m$ by projection on those atoms in each factor. Hence the largest exact determinant amplitude tends to zero, including the shared reference.

Use $q$ from Section 7, $B_H$ and the prescribed times of the issue. For completeness let $K=K_r^{\rm Kry}$ and average the $K$ evolved states after rephasing by the ground eigenvalue of the shifted Hamiltonian. This average is used only for the analysis. For any excited energy difference $\omega$, $0<\omega\Delta t\le\pi$, so
$$
 \left|\frac1K\sum_{j=0}^{K-1}e^{-ij\omega\Delta t}\right|
 \le\frac{\pi}{K\omega\Delta t}\le\frac{1}{4q(M)^2\Delta^{(r)}} .
$$
The norm of the excited component obeys the same bound. At any determinant with ground amplitude at least $M^{-3}$ in magnitude, the averaged amplitude is therefore at least $\tfrac12 M^{-23}$ for large $M$ by (6). At least one grid time has probability at least $M^{-46}/4$ there. A union bound over $M^2$ determinants and the stated $S_r^{\rm shot}$ gives probability $1-o(1)$ of collecting every such determinant. The omitted ground weight is then at most $M^{-4}$. The normalized projection of the ground vector has energy error at most $2\|T\| M^{-4}$ by its squared overlap. This proves the stated success probability and energy accuracy.

## 6. A computable aufbau reference

Although the full fragment makes the bath empty, the second generator call must approximate a genuine aufbau solution. We give a uniform contraction for it. Let $u$ now denote the unit H odd vector in unrotated Löwdin coordinates, and $\Pi=I-uu^t$. For a unit real vector $v$ define $\mathcal J_v$ and $\mathcal K_v$ by
$$
 (\mathcal J_v)_{ij}=(ij|vv),\qquad
 (\mathcal K_v)_{ij}=(iv|vj).
$$
Their actions on $v$ agree. The Fock operator at one-spin density $I-vv^t$ is $F-2\mathcal J_v+\mathcal K_v$. It acts on $v$ as $F-\mathcal J_v$ does. All bilinear extensions in the two slots occupied by $v$ have operator norm at most $\|W\|$ times the product of the two input lengths, by (1).

For $t\perp u$, set $w=u+t$, $v=w/\sqrt{1+\|t\|^2}$ and define
$$
 B(t)=Fw-\mathcal J_w w/(1+\|t\|^2),\qquad
 H(t)=t+\tfrac14\{\Pi B(t)-t\,u^t B(t)\}.
$$
At isolated dimers $H(0)=0$ and the empty-orbital eigenvalue is $\lambda=F_u-J_{uu}\in(1.44,1.45)$. The other H eigenvalue of the physical Fock operator is $F_g-2J_{gu}+K_{gu}<0$ and all remaining eigenvalues are below $.780$. In the orthogonal complement of $u$ the derivative of $H$ at zero is diagonal in the dimer symmetry basis, with entries
$$
 1+(F_i-\lambda)/4
$$
on other dimers. For the H even vector replace $F_i$ by $F_g-J_{gu}-2K_{gu}$, by differentiating the cubic in $B$. The table bounds the derivative norm by $.84$.

On $\|t\|\le 10^{-7}$ we have $\|H''\|\le10^5$. Indeed $\|w\|\le2$, the cubic has value and first two derivatives bounded by $8,12,12$ times $\|W\|$ respectively, and the reciprocal factor and its first two derivatives are bounded by $1,2,10$. The remaining products with $t$ or projections satisfy the displayed loose bound by the product rule. By (3) the changes at zero in value and derivative are below $10^{-35}$. Thus $H$ maps this closed ball into itself with Lipschitz constant at most $.9$. The unique fixed point there gives a Fock eigenvector $v$. The Fock operator changes from its isolated value by less than $10^{-4}$ in norm, by the bilinear estimates and $\|v-u\|\le2\cdot10^{-7}$. The eigenvalue $u^tB(t)$ stays within $10^{-4}$ of $\lambda$. It is consequently the simple highest eigenvalue. The one-spin projector $I-vv^t$ is an exact closed-shell aufbau solution with strict gap.

## 7. Uniform bit bounds

For definiteness take
$$
 C=2^{10^9},\qquad d=10^6,\qquad q(x)=C x^d .
$$
These very loose integers allow elementary arithmetic. The algorithm needs no physically useful onset size. No input supplies advice about a ground vector. The only nontrivial search is on rational geometries of four atoms. The large cutoff in that search and the fallback make the all-index conditions independent of the asymptotic threshold.

Here is one precise implementation of the elementary approximation steps. Use $\tau=0$ on the geometry call and $\tau$ equal to the requested number of bits on the density call. On both calls perform the geometry search with $n=M+2$ regardless of $\tau$, so its answer is identical. For the subsequent density calculation set $n=M+2+\tau$. For each step using $n$, put $P=n^{10000}$, $N=n^{12000}$. Use exact rational arithmetic with rounding down to $P$ fractional bits at the places indicated.

* Use the finite Gaussian formulas in Section 1. All squared distances, primitive centers and arguments of exponentials and $B_0$ are rational with at most $n^3$ bits and arguments of magnitude below $n^{210}$. For $x\ge0$ evaluate $e^{-x}$ and $B_0(x)$ by summing through degree $N$, with terms $(-x)^j/j!$ and $(-x)^j/(j!(2j+1))$ respectively. Taylor's remainder on the negative real ray is at most $x^{N+1}/(N+1)!<2^{-4P}$. Compute $\pi$ by the Machin identity $16\arctan(1/5)-4\arctan(1/239)$ with $N$ terms each. Round these outputs, and take positive square roots in the bounded primitive prefactors by bisection with error at most $2^{-P}$. Round the resulting raw integrals. Errors are below $2^{-P/2}$ per entry since the few bounded prefactors use arguments separated from zero and each raw entry has at most $10^3m$ summands for $m$ atoms.
* For the four-atom search, use the resulting dyadics in the rational Gram and Krylov determinant formulas of Section 2. This gives the deterministic approximation used in Section 3. The absolute error is below $M^{-2}$. For detail, the overlap and seven-vector Gram inverse norms before rounding are below $25$ and $625$. The identity for the difference of inverses bounds errors in each inverse by twice the squared norm times the input error for these small perturbations. Raw entries are bounded by $10^9$. The finite sums forming $F,G_7,K_7,A_7$ from these inverses have entries and error amplification below $10^{40}$ by the formulas with dimensions at most 16. Taking powers through six and the determinant of size seven by multilinearity costs less than $10^{3000}$ in total error amplification, well within the precision. Use the largest rational passing the comparison, resolving multiple representations by least denominator.
* For the full density call apply the contraction normalization of Section 1 using bisection and round again to $P$ fractional bits. Compute the inverse square root of the rounded overlap using
$$
 \tfrac12\sum_{j=0}^N {2j\choose j}4^{-j}(I-S/4)^j.
$$
The norm of $I-S/4$ for the rounded matrix is below $.991$ by Section 3. The truncation and the inverse-square-root perturbation bound in (3) give error below $2^{-P/3}$. Transform the integrals, form $F$, and round each resulting entry to $P$ fractional bits. Errors in $F,W$ in operator norm are below $2^{-P/4}$ by telescoping as in (3).
* Iterate the map in Section 6 from zero $100n$ times, rounding after each step. It can be implemented entirely rationally by iterating $s=\sqrt2\,t$ instead of $t$. In these coordinates $\sqrt2 u$ is an integer vector, $\Pi$ is rational, and $vv^t=(\sqrt2 u+s)(\sqrt2 u+s)^t/(2+\|s\|^2)$. Project the rounded iterate back by $\Pi$. Each step error is below $2^{-P/5}$ in Euclidean norm by the prior bounds, keeping all iterates in the ball. The final vector error is bounded by $10^{-7}(.9)^{100n}+10\cdot2^{-P/5}$ in the original coordinates. Return the rational projector formula $I-vv^t$ at the final iterate. Its Frobenius error is less than $2^{-\tau}$ by the unit-vector normalization bound.

For clarity, these choices admit a direct polynomial Turing bound. The Taylor sums may use a common denominator consisting of a power of the argument denominator, $N!$ and the product of the odd integers through $2N+1$. Each term and sum needs fewer than $n^{12010}$ bits. The matrix binomial expansion uses dyadic denominator at most $2^{(P+4)(N+1)}$ and repeated multiplication by a single matrix, so intermediate lengths are below $n^{22010}$ bits. The only rational matrix inversions in the search have fixed dimension and can use cofactors with common denominators. The other contractions are fixed-degree polynomials in dyadics. The iterative step has just the common extra denominator $2+\|s\|^2$ before rounding. Thus $n^{30000}$ bits per integer suffice throughout. Computing Taylor terms even by rebuilding each product, all $M^2$ search tests, ordinary matrix products and the direct four-index basis change together take fewer than $n^{30000}$ elementary integer operations. These estimates allow schoolbook multiplication and division and sequential tape scans. For example the stored integers occupy at most $n^{70000}$ tape cells, and even charging the cube of this storage per operation for scans and arithmetic, then squaring the total for a single-tape simulation, costs below $n^{600000}$ steps. The fixed loops and short decimal tables fit within this slack. Since $n\le2052(r+\tau)$, the displayed $q$ covers both calls. The finite ball-arithmetic checker is separate from this asymptotic algorithm.

Finally $M$ increases strictly and exceeds $r$. The separations lie between $1/2$ and $2M^{101}$, and the rational entries of the geometries and basis matrices have polynomial bit length. The spectral and overlap bounds of Sections 3–4 and the least singular value of the input matrix meet (1) of the question with the stated $q$. The integral entry bounds persist under orthogonal change of basis by the operator norm bounds. Sections 4–5 give the other three conditions. In particular, taking a polynomial budget large enough to equal the entire dimension cannot override the active-candidate stopping rule.
