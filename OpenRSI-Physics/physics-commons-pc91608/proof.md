# Local freedom inside one fixed diffraction spectrum

## Result and attribution

[PC-91608](https://github.com/OpenRSI-Foundation/physics-commons/issues/15811) was answered negatively by [gitchw, #15972](https://github.com/OpenRSI-Foundation/physics-commons/issues/15972). That answer already constructs pairs in every neighborhood of an explicit lens, even with any finite list of continuous observables matched. I use its [fixed proof, §§1–6](https://github.com/gitchw/physics-commons-contributions/blob/96457bc1ca8f4c1af1fef029e9cb7172d474c407/pc91608/proof.md), denoted by G, for the base lens and the analytic estimates. The underlying problem and one-sided uniqueness results are due to [Zhang and Cui](https://github.com/DelicateNorman/single-spectrum-circular-lens/blob/0c6e4e4802f1450873770e05a3aab1570a069f4e/proof.md).

The extension concerns the size of a single fiber. We will keep the common spectrum and the common additional data fixed while prescribing functions on radial subintervals.

**Theorem.** Let $\kappa_0$ be the lens of G §1, and let $\mathcal V$ be the open outer radial interval defined below. Take any $C^2$ neighborhood of $\kappa_0$, any finite list of real observables continuous in $C^2$, and any finite nonempty list of disjoint nonempty open subintervals $V_1,\ldots,V_b$ of $\mathcal V$. There is a compact connected set $\mathcal C$ of admissible lenses in that neighborhood with the following properties.

1. All its members have the same calibrated complex spectrum $S_y(w)$ for every $w>0$ at $y=1/32$ and the same values of all the extra observables. They agree with the base lens and its aligned delay near the center, the three image radii and the edge.
2. There are closed intervals $H_i\subset V_i$ of positive length and $\epsilon>0$ such that **every** tuple of real functions $q_i\in C^{32}(H_i)$ with $\max_i\|q_i\|_{C^{32}}<\epsilon$ occurs as
$$
              \kappa|_{H_i}=\kappa_0|_{H_i}+q_i,\qquad 1\le i\le b,
              \qquad\text{for one }\kappa\in\mathcal C.
$$
3. The set $\mathcal C$ has infinite covering dimension in the $C^2$ topology.

The spectrum is selected by the proof and need not be that of $\kappa_0$. Connectedness does not assert a continuous choice of lens as a function of the prescribed data.

## 1. Analytic input and a uniform boundary inequality

Use G's scaled delay $T=32\phi$, with $R=3/2$ and mass $99/64$. The base on the disk is
$$
 \kappa_0(r)=\frac54-\frac{r^2}{2}
  +\frac1{32}\left[\frac4{e^2}(1-r^2/e^2)_+^3-\frac1{R^2}\right],
             \qquad e=1/32 .
$$
On $r>e$ the scaled delay in the disk is
$$
 T_0(r)=2(r^2-1)^2-\frac{25}{8}+\log(R/r)-\frac{1-r^2/R^2}{2}.
$$
Retain G's times
$$
 (L,C,D,E,U)=(-7/2,-7/4,-8/5,-31/20,3/2).
$$
Write $p_+(x)$ for the outer inverse of $T_0(r)-r$ on $[L,E]$, and $p_-(x)$ for the decreasing inverse of $T_0(r)+r$ on $[C,U]$ used by G. Define
$$
                        \mathcal V=p_+((D,E)).
$$
G §1 verifies these ranges, with $p_+>6/5$ and $1/16<p_-<4/5$, and the strict three-image conditions of the question.

Here are the precise analytic facts needed from G. Put $s=32$ and use the real Hilbert space
$$
 Y=\{u\in H^{s+1/2}(\mathbb R):\operatorname{supp}u\subset [L,U]\}
$$
with the full-line Bessel potential norm and inner product. Let $J_\sigma$ and $D_\sigma$ have respective Fourier symbols $(1+\sigma i\xi)^{-1/2}$ and $(1+\sigma i\xi)^{1/2}$ for $\sigma=\pm1$. Choose a smooth cutoff $\chi$ equal to one up to $C$, zero from $D$ on, and strictly between zero and one on $(C,D)$. Set
$$
 K_+u=\chi D_+u,\qquad K_-u=(1-\chi)D_-u,\qquad
 f_+=K_+u+z,\quad f_-=K_-u,
$$
where $z\in H^s(\mathbb R)$ is supported in $[D,E]$. The two $K$ terms are supported in $[L,D]$ and $[C,U]$. Replace the inverse radii by
$$
 P_\sigma(x)=p_\sigma(x)+\sigma f_\sigma(x)/\beta(p_\sigma(x)),
                       \qquad \beta(r)=\sqrt{r/2}.
$$
For $\|u\|_Y\le a$, $\|z\|_{H^s}\le a$ with $a>0$ small enough, G §§2,5 give admissible lenses $\kappa(u,z)$ in the chosen neighborhood. The parameterization is injective. Indeed the two perturbed branches determine $f_\pm$, disjoint interiors separate $z$ from $K_+u$, and the two $K$ terms determine $u$ by one-sided inversion. All changes are on the two fixed radial intervals away from the images, center and edge.

Denote by $F(u,z)\in Y$ the cumulative disk area for $T(r)-r\cos\theta$ minus the base cumulative area, divided by $2\sqrt\pi$ as in G §2. This is the **individual** change in data, before taking any antipodal difference. On the small balls, weak convergence in the two parameter spaces implies $C^2$ convergence of the lenses and weak convergence in $Y$ of $F$. This follows exactly as in G §6. The branch changes converge in $C^{s-1}$ by compactness, inversion gives convergence of the delays through four derivatives, and convergence of cumulative areas in $L^1$ identifies the weak limit under the uniform Sobolev bound of G §3. These estimates in G §§2–4 apply to arbitrary small branch perturbations of the specified supports.

For $\|u_j\|_Y=a$, $u_j\rightharpoonup0$, $z_j\to0$ in $H^s$, we have
$$
 \liminf_j\langle F(u_j,z_j),u_j\rangle_Y
       \ \ge\ \left(1-2(23/25)^{65/2}\right)a^2>0 .                \tag{1}
$$
For precision, G (2), (4), (5) split each branch into $J_\sigma f_\sigma+o(1)$ in the ambient $H^{s+1/2}$ norm, an opposite endpoint of norm at most $(23/25)^{65/2}\|f_\sigma\|_{H^s}+o(1)$, and a bounded $H^{s+1}$ remainder. The two chosen endpoint terms sum to $u_j$ up to a bounded $H^{s+1}$ term and a vanishing error by G (7). Every bounded $H^{s+1}$ term pairs to zero in the limit since $\|u_j\|_{H^s}\to0$, and $\|K_\sigma u_j\|_{H^s}\le a+o(1)$ by G (8). These are the estimates before symmetrization in G (9), so (1) holds for a single input.

Fix an orthonormal basis of $Y$. For some finite $n$ and $0<\delta\le a$, writing $Y_0$ for the span of the first $n$ vectors and $Y_1=Y_0^\perp$, we have
$$
  \langle F(u,z),u\rangle_Y>0
   \quad (u\in Y_1,\ \|u\|_Y=a,\ \|z\|_{H^s}\le\delta).             \tag{2}
$$
Otherwise take the first $j$ basis vectors and perturbation bound $a/j$. The resulting counterexamples have $u_j\rightharpoonup0$, contradicting (1). The support restriction on $z$ remains in force throughout.

## 2. Free coordinates in the outer interval

Let $k$ be the number of additional observables, $d=n+k$ and $m=2^d$. For each $i$ choose $m$ disjoint closed time intervals $B_{ci}$ of positive length inside $p_+^{-1}(V_i)$, one for each color $1\le c\le m$. Choose closed intervals $S_{ci}$ of positive length strictly inside them. On $B_{ci}$ take a smooth cutoff $\eta_{ci}$ positive in the interior, one on $S_{ci}$, and flat at the two ends, extended by zero. Let $\varphi_{ci,j}$ for $j\ge0$ be the real Fourier modes on $B_{ci}$, enumerated as the constant one followed by the cosine and sine of each positive harmonic.

Take independent coordinates $\theta_{ci,j}\in[-1,1]$ with product space $\Theta$ and define
$$
 z_\theta=\gamma\sum_{c,i}\eta_{ci}
             \sum_{j\ge0}(1+j)^{-s-2}\theta_{ci,j}\varphi_{ci,j}.       \tag{3}
$$
For a sufficiently small $\gamma>0$ this gives a continuous injection from the compact metrizable cube $\Theta$ to the $H^s$ ball of radius $\delta$. Indeed the differentiated series through order $s$ converge absolutely and uniformly by comparison with $\sum(1+j)^{-2}$. The cutoffs have disjoint supports and division in each interior recovers the Fourier coefficients by uniqueness. For each block, the range of its summand including $\gamma$ contains **all** sufficiently small $C^{s+2}$ functions supported in $S_{ci}$ on the line. In fact their Fourier coefficients on $B_{ci}$ are bounded by a fixed constant times $(1+j)^{-s-2}$ times the $C^{s+2}$ norm, by integration by parts. The cutoff leaves these functions unchanged.

## 3. Fixing all but finitely many data coordinates

Equip the closed ball $\overline B_a(Y_1)$ with its weak topology. The product
$$
 X=\overline B_a(Y_1)\times\Theta
$$
is compact metrizable by separability and reflexivity. Write $\Pi_1$ for orthogonal projection onto $Y_1$ and define the compact set
$$
                 K=\{(u,\theta)\in X:\Pi_1 F(u,z_\theta)=0\}.
$$
Here we used the weak continuity from §1.

For a closed subset $Z\subset X$, call a collection of coordinate pairs of faces **essential on $Z$** if for every choice of continuous real functions $h_j$ on $Z$, one per coordinate in the collection, with $h_j=\pm1$ on the corresponding faces $\theta_j=\pm1$ in $Z$, the functions have a common zero. Use single indices $j$ temporarily for the triples in (3). This is the function formulation of an [essential family](https://link.springer.com/article/10.1007/s13398-015-0248-0). By compactness it suffices to establish the property for every finite subcollection.

**All the pairs are essential on $K$.** For a finite set of indices $J$, extend each $h_j$ to $X$ preserving its two face values. This uses the Tietze extension theorem after prescribing the constants on the two whole faces, compatible on their intersections with $K$. Set the unused coordinates to zero. Let $E_N$ increase through finite-dimensional subspaces with dense union in $Y_1$, and write $P_N$ for the orthogonal projection onto $E_N$. On the finite product of $\overline B_a(E_N)$ and $[-1,1]^J$ consider the vector field
$$
                \big(P_N F(u,z_\theta),\ (h_j(u,\theta))_{j\in J}\big).
$$
It has a zero by Brouwer's fixed point theorem. Indeed subtract the field from the point and project back onto the product by nearest point projection. At a fixed point no cube coordinate is on its boundary by the prescribed signs. The ball coordinate cannot be on its boundary by (2), since projection there would require $P_N F$ to be a nonpositive multiple of $u$. Thus at a fixed point the field vanishes.

Take a convergent subsequence in $X$. Every pairing of $F$ with a vector in the dense union is eventually zero, so the limit belongs to $K$ and retains all the prescribed zeros. This also gives nonemptiness with $J$ empty. The essentiality assertion follows.

## 4. Fixing the remaining data without losing all free coordinates

Let $G:K\to\mathbb R^d$ consist of the first $n$ coordinates of $F$ and the $k$ additional observables of $\kappa(u,z_\theta)$. This is continuous. We prove that on one fiber of $G$ **all** the coordinate pairs of at least one color remain essential.

Suppose otherwise. For each $y\in G(K)$ and each color $c$, choose a finite subcollection of that color and continuous functions on $G^{-1}(y)$ with the required face values and no common zero. Extend them to $K$ preserving face values as in §3. For the unused indices of that color use the coordinate functions themselves. The selected finite subcollection still has no common zero over some relative open neighborhood of $y$, since the image of its common zero set is compact. Intersect these neighborhoods over the finitely many colors to obtain $U_y$.

Cover the compact image by the intersections with a sufficiently fine grid of closed $d$-cubes, keeping only nonempty intersections. By the Lebesgue number lemma each lies in some $U_y$. Color the grid by the parities of the $d$ integer lattice indices. Distinct closed cubes of one color are disjoint, and there are at most $m=2^d$ colors. For $d=0$ use one cell.

For each coordinate of color $c$, prescribe its function on the preimages of **all** cells of color $c$ by using the chosen functions for the corresponding $U_y$ and color. These are compatible on a finite disjoint union of closed sets and with the face values. Extend to the rest of $K$ as before. Now every point is over some cell and at least one function of that cell's color is nonzero there. This contradicts §3.

Fix the resulting fiber $Z$ and color $c$. Some connected component $Z_0$ of $Z$ retains this entire essential family. Indeed if every component failed, finitely many functions witnessing failure on a given component would extend to $Z$ with the required face values and would have no common zero on an open neighborhood of that component. In a compact metric space every open neighborhood of a component contains a relatively clopen neighborhood of it. To see this, take the classes of a point under finite chains of steps shorter than $1/j$. These are nested clopen sets and their intersection is the component. If the intersection were disconnected, its two separated compact pieces would have disjoint neighborhoods at positive distance, eventually covering a whole class by compactness, impossible for sufficiently short chain steps. Thus a class eventually lies in the given neighborhood. Taking a finite clopen subcover and refining to a disjoint clopen partition would let us patch the functions, using the coordinate functions for unused indices on each piece. This would contradict essentiality on $Z$.

The projection of $Z_0$ onto **all coordinates of color $c$** is the full product cube. For target values strictly between minus one and one, use increasing piecewise linear functions on each coordinate with endpoint values $-1,1$ and sole zero at the target. Compactness gives the endpoints as well.

For completeness, $Z_0$ has infinite covering dimension. If its dimension were at most $r$, select $r+1$ pairs from this essential family. Take a finite open cover in which no member meets both faces of any selected pair. Refine it to a finite open cover of multiplicity at most $r+1$. Assign each member a vector in $\mathbb R^{r+1}$ with the corresponding coordinate strictly positive or negative whenever the member meets the positive or negative face. These open sign conditions permit choices in general position, so that every collection of at most $r+1$ vectors is linearly independent. A subordinate partition of unity gives a convex combination that never vanishes and has the strict signs on each face. By compactness each coordinate may be rescaled and clipped to $[-1,1]$ to give the exact face values without changing its zeros, a contradiction.

Map $Z_0$ to its lenses. The map is continuous into $C^2$ and injective by §§1–2, so it is a homeomorphism onto a compact connected set $\mathcal C$ of infinite covering dimension. Both projections of $F$ are fixed, hence the entire cumulative area is fixed. Its Stieltjes measure gives $S_y(w)$ by integration of $e^{iwt/32}$ in the scaled time $t$. The remaining observables are constant by the definition of $G$.

## 5. From inverse radii to local convergence

For the retained color $c$, choose positive-length closed intervals
$$
                H_i\subset p_+(\operatorname{int}S_{ci})=:O_i
$$
strictly inside these open radial intervals. A prescribed $q_i\in C^s(H_i)$ extends to $O_i$ with controlled $C^s$ norm, for instance by its Taylor polynomials of order $s$ beyond the two ends. Write $\widetilde q_i$ for this extension. Fix $r_i^*\in H_i$ and a smooth cutoff $\omega_i$ compactly supported in $O_i$, identically one near $H_i$. Form
$$
 U_i(r)=-64\,\omega_i(r)
       \int_{r_i^*}^r\frac1v\int_{r_i^*}^v w\,\widetilde q_i(w)\,dw\,dv
$$
on $O_i$ and extend by zero. This is small in $C^{s+2}$ when $q_i$ is small in $C^s$, and on $H_i$ it satisfies
$$
                       U_i''+U_i'/r=-64q_i.
$$

Invert $T_0+U_i-r$ on the outer branch over $B_{ci}$, writing $\widetilde p_i$ for this inverse. The base derivative is bounded strictly away from zero there. Thus for small data the inverse exists, agrees with $p_+$ off $S_{ci}$, and converges in $C^{s+2}$ to $p_+$ as the data tend to zero, by ordinary inverse differentiation. The function
$$
              \beta(p_+)(\widetilde p_i-p_+)
$$
extended by zero is therefore available as the $(c,i)$ summand of (3). There are only finitely many intervals, so a common positive smallness threshold suffices.

The surjectivity in §4 realizes all these summands together at a point of $Z_0$. On each $B_{ci}$ the $K_+u$ term vanishes because $B_{ci}\subset(D,E)$, and the other summands are disjoint. Thus the actual scaled delay on $H_i$ is $T_0+U_i$. Since $\kappa=1-(T''+T'/r)/64$, the prescribed identities on all $H_i$ follow. This proves the theorem.

Full aligned data are not among the finite observables. In fact [Zhang and Cui's two-spectrum theorem](https://github.com/DelicateNorman/single-spectrum-circular-lens/blob/0c6e4e4802f1450873770e05a3aab1570a069f4e/proof.md) implies that distinct members of $\mathcal C$ have different full aligned spectra.
