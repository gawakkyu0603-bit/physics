# Truncation of edge data

We prove (7) of [the theorem](proof.md). We use the one-end notation of [Edge functions](edge.md) and the finite-list assertion of [Finite synthesis](finite.md). All choices of truncation can be made separately at the two ends. Fix a pair $(f,Q)$ of finite energy. By (15) we may first keep only finitely many positive-side moves, with arbitrarily small change in energy.

## 1. Lists and uniform control

Take $R$ from (13), $K=N(R)$ and $J_0=\lceil R^2\rceil$. Use the first $K$ negative-side heights, the first $J_0$ positive-side heights followed by ones, and type $\tau_R=(1-1/R)\tau$. Denote the associated functions by $f_R$. We explain the compactness details, including zero targets which are first interpreted as limits of positive targets.

For a fixed finite list one may let zero targets decrease to zero from above, with all other data fixed. The first positive height is strictly positive. The estimates below apply in two regimes:

* a fixed finite list with these small positive replacements,
* the increasing lists with exact zeros once the first limit has been taken.

The functions are bounded on the real line by a common constant, so (8) gives a common complex growth bound. Their types stay in a compact subinterval of $(0,1]$. In the increasing regime the positive heights except the finitely many zeros are bounded below by (11). The same lower bound holds except at the designated small replacements in the first regime. The positive roots in the $z$ coordinate have at most $C(L+1)$ members on any interval of length $L$, by the derivative bound and the lower height bound between successive roots with at most finitely many exceptions.

In the increasing regime the imaginary root positions $r'_j$ of $f_R$ satisfy
$$
                   r'_j\ge c_7 r_j\qquad (j\text{ sufficiently large},\ j\le K).
                                                                    \tag{24}
$$
Indeed on $[r_j/2,r_j]$ the original $|f(iy)|$ somewhere exceeds $\exp(\tau r_j/4)$ for all large $j$, by (8) and the dyadic mean estimate. This is bounded above by the largest of the first $j$ prescribed negative heights. The same maximum for $f_R$ is bounded by $C\exp(r'_j)$. Thus the sums of reciprocals of the late $r'_j$ have uniformly small tails. In the first regime there are just a fixed number of imaginary roots.

We prove a uniform upper gap bound on the positive side. Use the extrema of the lobes with heights bounded below as above, omitting the few designated zero or small lobes. Include the initial gap from zero. In each individual function the maximum gap length $L$ (or supremum) is finite by the finite construction, or by passage to the fixed-list limit proved below. On any gap $[A,B]$ between retained extrema, divide $f(x)$ by the intervening factors $x^2-s^2$ for roots $s$ in this gap, here writing $f$ temporarily for the function in the estimate. Log concavity in $x^2$ of the remaining modulus yields
$$
 |f(x)|\ \ge\ c_8\prod_s\frac{|x^2-s^2|}{B^2-A^2}
 \ \ge\ c_8\prod_s\frac{|x-s|^2}{(B-A)^2}.
$$
For the second inequality use $x+s\ge |x-s|$ and, after subtracting $A$ from both arguments, the extra $2A$ only improves the ratio. The number of factors is bounded independently of the list. Thus the integral of $|\log|f||$ over the gap is $O(B-A)$.

On the initial gap $[0,B]$, in the fixed-list regime the genus-zero product gives $|f(x)|\ge c_8 (x/B)^{2K+1}$, as all positive root factors increase toward zero and each negative factor loses at most a factor $(x/B)^2$. In the increasing regime put $p$ equal to the fixed multiplicity at $Y=0$. If there is a first noncollapsed negative interval with maximum at $i v$, the log of $|f(z)/z^{2p+1}|$ is concave in real $Y=z^2$ between $-v^2$ and $B^2$. Its endpoint values give $|f(x)|\ge c_9 (x/B)^{2p+1}$ since
$$
 \frac{B^2}{B^2+v^2}\log^+(v/B)
$$
is uniformly bounded and the two heights are fixed positive numbers. If there is no such interval use the product again with $K=p$. Thus in either regime the initial absolute log integral is $O(B)$.

Suppose that $L\to\infty$. Choose $x$ in a gap of length at least $L/2$ at distance at least $c_{10}L$ from zero and every real root, possible since only a bounded number occur in that gap. At $z=x+i\epsilon L$ the Poisson term of (8) is bounded below by $-C_\epsilon$, since any interval of length $L$ has absolute log integral $O(L)$ by summing the intersected gaps. The Green sum is $o(L)$ for fixed $\epsilon>0$, by (24) and (9) uniformly for the late roots. Each of the bounded number of early roots contributes $O_\epsilon(1)$ regardless of its position. Hence $\log|f(z)|\ge c_{11}\epsilon L-C_\epsilon-o(L)$. On the other hand the product gives
$$
                \log|f(x+i\epsilon L)|\le C+C'\epsilon^2 L
$$
for sufficiently small fixed $\epsilon$. Indeed summing inverse squared distances to the real roots gives $O(1/L)$ by the count bound. For a pair $\pm i r'$ the logarithmic increment is at most $C\epsilon^2 L^2/(x^2+r'^2)$ by symmetry, and $\sum(x^2+r'^2)^{-1}=O(1/L)$ by (24) or the fixed count. This contradicts the lower bound for small enough $\epsilon$. The gap bound follows.

## 2. Compactness and type

The gap bound and real supremum bound yield locally uniform precompactness, with no identically zero limits even for real translates, by the nearby retained extrema. Hence the absolute log integrals on real unit intervals are uniformly bounded as in §3 of finite synthesis. Each fixed finite block of positive roots stays bounded. Each fixed block of negative roots present in the lists also stays bounded. Otherwise with $r'_j\to\infty$ take $v$ between $r'_j/3$ and $2r'_j/3$ where the Green sum in (8) is $o(r'_j)$ by the dyadic average proof, uniform by (24) with the finitely many early terms bounded in average. This contradicts boundedness of the first $j$ heights. In the fixed-count regime the same mean argument uses only that count.

Thus all prescribed heights persist under limits. In particular collapsed intervals correspond exactly to coincident roots, by analyticity and local nonvanishing as a function. No extra roots arise in compact sets by local root convergence and the count bounds. The growth coefficient is preserved as well. At $z=y+iy$, $y\to\infty$, (8) gives
$$
                   \log |f(z)|=\tau_{\rm list}\,y+O(1)-o(y)
$$
uniformly by the same real log bounds and (9), (24). This lower estimate passes to each limit and the opposite growth bound passes directly. The coefficient must therefore be the limiting type by (8). The comb uniqueness (16) applies. First it proves the fixed-list limit for zero heights, with the inherited gap bound. Then it proves $f_R\to f$ up to sign locally uniformly.

For each fixed list with zero heights, after any finite selection of moves, energy is continuous in the positive approximations just used. We include the details to clarify the order of approximation. Move the designated indexed roots with the same distances, including those that coalesce. Local convergence of all integral and root terms follows as at the end of finite synthesis by factoring zeros. The exterior tails are uniformly exponentially small for the projected leakage and $J$ by (8), since there are now boundedly many imaginary roots in a bounded set. The moved logarithms are integrably small at infinity by the inverse squared distances. In the sector $|\Re z|\ge\delta|\Im z|$ with large imaginary part, (9) and the Poisson bounds exclude shifted roots. With bounded imaginary part, translated limits far to the right are sinusoids by §5 of finite synthesis. All late heights are one, so the same real root argument as in §6 there excludes nonreal shifted roots, and $\Psi$ vanishes. This proves continuity and lets us use exact zero targets until the final positive approximations.

## 3. A common conformal coordinate

Local convergence alone would not bound the integrals near the increasingly many imaginary roots. We use that (16) agrees on a long sequence of levels. With the corresponding logarithms $W,W_R$ the map
$$
                           \Phi_R=W_R^{-1}\circ W
$$
is well defined in the upper half of $|Y|<R^2/4$. To verify this write $z=x+iy=\sqrt Y$ in the first quadrant. The total negative contribution to $\Im W$ from positive roots has absolute value at most $C(1+|z|)$ by the linear count in $z$, bounding each near-root argument by $\pi$ and using $C|z|^2/t$ for $t>2|z|^2$. So no altered positive slit is reached. To check the ceiling $(K+1/2)\pi$, the first $K$ negative roots including assigned origin roots contribute at most $K\pi$ beyond the initial half-power. The remaining negative roots contribute at most
$$
             C xy \sum_{r_j>R} r_j^{-2}=o(x)
$$
uniformly. For large $|z|$ the total absolute argument from positive roots is at least $c_{12}x$. Indeed use the $\gtrsim |z|$ roots $0<t<|z|^2/2$. If $x\ge 2y$ the argument magnitude is bounded below by a constant, and otherwise by $c x/|z|$. For bounded $|z|$ use a single fixed positive root sufficiently far away to obtain a lower bound proportional to $xy$. The ceiling inequality is therefore strict. The remaining slits agree, which proves the claim.

The map extends univalently by reflection to the entire disk and is real increasing on its diameter. We detail this point. On a noncollapsed interval its two monotone parts trace the two banks of the corresponding slit, and the inverse on the same bank is real by (10) and local inversion. At a slit tip the two maps have simple critical points, so their composition with the inverse extends with positive derivative by local square-root coordinates. At a root the expansions are matching integer multiples of the logarithm of a local coordinate, or the same half-integer multiple at zero. Exponentiating after division by that multiplicity gives a regular matching, taking zero to zero. In particular repeated roots cause no ambiguity. On the last negative interval after $r_K$ if it is reached, the boundary trace is on the ceiling. It is strictly monotone there within the disk, as the strict interior bound excludes a boundary critical point mapping to the ceiling (a local square would cross it). The trace starting from the last root therefore uses the real monotone inverse on that ceiling. These local continuations agree with the upper-half-plane map by injectivity. The reflected halves have disjoint images and the real boundary map is increasing, proving univalence. For $K=0$ the same ceiling argument starts at the origin.

From convergence near zero with matching multiplicity, $\Phi_R'(0)\to1$. By the Koebe distortion theorem, with a fixed sufficiently small $\delta>0$,
$$
            1/2\le\Phi_R'(Y)\le2\qquad (Y\in\mathbb R,\ |Y|\le 4\delta R^2).
                                                                    \tag{25}
$$
The maps tend locally to the identity, also by the normalized disk distortion estimate. Most importantly,
$$
           P_R(\Phi_R(Y))^2=P(Y)^2\,Y/\Phi_R(Y).                \tag{26}
$$

## 4. Transport and exterior tails

Take the fixed finitely many moves at nonnegative roots and all negative moves with $|t_j|\le 4\delta R^2$. Use the corresponding roots $\Phi_R(t_j)$ and take distances given by
$$
 b_{j,R}=\begin{cases}
 b_j\max(1,\sup_{|V|\le 2R,\ V\in\mathbb R}|\Phi'_R(V)|),& |t_j|\le R,\\
 2b_j,& R<|t_j|\le 4\delta R^2 .
 \end{cases}
$$
The multiplier in the first case tends to one by normalized disk distortion. All selected root locations are inside (25) for large $R$. The new move products converge locally off the zeros, and the corresponding entire $Q_R$ converge locally, by (15) and removal of the finitely many local singularities.

On $-2\delta R^2\le Y\le0$, (25)–(26) imply
$$
 J_R(\Phi_R(Y))\le 2J(Y),\qquad T_R(\Phi_R(Y))\le C T(Y).
                                                                    \tag{27}
$$
For the second inequality the factors with doubled distances dominate the old ones, and the omitted factors have uniformly bounded product because their roots lie farther than $4\delta R^2$ from the origin. For the first group the factors dominate the old ones for $|Y|\le2R$ by the mean value theorem. For $|Y|>2R$ the original factors in this group have bounded product by (15) and the finite positive selection. This proves (27) with the indicated multiplier.

The negative-side tails through $\Phi_R(-2\delta R^2)$ for the $J_R$ and weighted $T_R$ integrals are now uniformly negligible by (25), (27) and (15). The moved logarithm $R_{\rm mov}=\log(U_R/T_R)$ is bounded by the sum of the individual move logarithms. Each has integral $2\pi b_{j,R}$ over the whole line. Thus (15), followed by the inverse-square decay of any fixed finite set, gives uniformly small tails for this part too.

Beyond $|Y|\ge\delta R^2$ on the negative side the following estimate works regardless of motion. By $K\log R=o(R)$, (8) and the uniform log bounds,
$$
          |f_R(z)|\ge e^{c_{13}|z|}\quad
          (|\Im z|\ge |z|/3,\ |z|\ge\sqrt\delta R)
$$
off disks of radius $(1+r'_j)^{-10}$ about the imaginary roots in the upper half-plane, and their reflections below. Indeed each Green term is at most $C\log(2+|z|)$ outside these disks. Roots of size far from $|z|$ have bounded individual contributions. The exceptional real $Y$ intervals have lengths $O((1+r'_j)^{-9})$ each, so the weighted $U_R$ integral there tends to zero. For the $J_R$ integral apply (8), which gives $J_R(-y^2)\le C\log(2+y)+2\sum_j G(iy,i r'_j)$ for $y$ large. Over any exceptional interval of length $O((1+r'_l)^{-10})$ in $y$, each Green integral is $O((1+r'_l)^{-10}\log(2+r'_l))$ by the integrable log singularity, uniformly in the other root. Multiplying by $2y$ and summing at most $K^2$ terms proves the assertion. This covers the remaining tails by (25).

For shifted zeros in the negative half of the $Y$-plane take first a fixed large cut $-M$ from (13) for the original function. On the vertical side in (14) the contour log error for $f_R$ converges to that for $f$ as $R\to\infty$ by compact convergence and the uniform growth (8)–(9) high on the side, using (24). This holds uniformly in $\sigma$. The closing arcs for each individual $f_R$ are harmless since it has finitely many imaginary zeros. Thus (14), with the actual vertical contour error, makes the limsup of this expected shifted-zero tail at most the limsup of the $J_R$ tail plus $O(e^{-c_2\sqrt M})$. Sending $M$ to infinity along those cuts proves tightness.

## 5. Remaining terms

For the positive tail $\log(U_R/T_R)$ and $\rho(U_R-T_R)$ are uniformly integrable. Indeed the move product differs from one by $O(Y^{-2})$ for large positive $Y$, by the bounded positive root selection and (15), and $\rho(1-U_R)$ is bounded by the real supremum of $f_R$ up to a constant. All scaled profiles have locally convergent densities with integrable logarithmic singularities as in §6 of finite synthesis.

To control remaining nonreal roots of $D_\sigma$, fix the cut $-M$ just used. In $\Re Y\ge-M$ and $|Y|$ large, the part with large $\Im z$ is excluded by (8)–(9), the uniform real log bounds and (24). For bounded $\Im z$, real translates tending to the right have sinusoidal limits with frequencies bounded above and below by §5 of finite synthesis, since the heights tend uniformly to one there by (12). In particular the late lobe curvatures near their maxima have the required uniform bounds. As in §6 of that note a nonreal shifted root escaping to the right must have $\sigma\to1$ and lie near a real maximum of $f_R^2$. Exactly two roots counting multiplicity lie in that neighborhood, by the local quadratic coordinate or Rouché. Thus the upper estimates of §2 of Edge functions bound the expected zero cost and $\Psi$ cost of late lobes by
$$
                           C\sum_{j>J_*} j(h_j-1)^2 ,
$$
with $J_*$ tending to infinity as the lower coordinate cutoff tends to infinity. Replacing later heights by one only decreases this upper bound. This proves uniform tightness by (12). On compact sets the weighted upper zero sums converge against continuous cutoffs, as in §6 of finite synthesis. Together with §4 this proves convergence of the energies.

Finally approximate any zero targets in each fixed list by positive ones as justified in §2, retaining the finite indexed moves. Taking their errors to zero along the lists, and then using the initial approximation by finitely many positive-side moves, proves (7) by (17). In particular no equality of left and right growth rates is required.
