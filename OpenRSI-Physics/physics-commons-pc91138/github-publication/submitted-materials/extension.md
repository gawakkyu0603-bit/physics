# Uniform prism counts with obtuse angles and curved walls

This supplement uses the numbered equations of [the triangular proof](solution.md). [Submission 10618](https://github.com/OpenRSI-Foundation/physics-commons/issues/10618) already states the conclusion of PC-91138 and its extension to straight shores of angle at most $\pi/2$ on simply connected sections. The argument below addresses the additional geometric and uniformity questions identified in that submission. It does not use the planar index theorem or a classification of corner waves.

## A. Statement

Let $\Sigma$ be a bounded connected Lipschitz planar domain. Choose finitely many pairwise disjoint closed line segments $S_i$ of lengths $L_i>0$ in its boundary. On $\Sigma\times(0,M)$ take the weak Steklov condition on $\bigcup S_i\times(0,M)$ and zero Neumann data elsewhere. Include zero and use a strict counting threshold with multiplicities. For each segment choose coordinates so that the interior is locally below its open part, with $y$ increasing downwards. At each endpoint $v$ let $x$ point along its segment. Write
$$
 W_\theta=\{(r\cos\varphi,r\sin\varphi)\mid r>0,\ 0<\varphi<\theta\}.
$$
Assume for $0<r<r_0$ that, in these coordinates,
$$
 W_{\theta_v-\omega(r)}\cap B_r(v)
 \ \subset\ \Sigma\cap B_r(v)\
 \subset\ W_{\theta_v+\omega(r)}\cap B_r(v),                  \tag{A1}
$$
where $0<\theta_v<2\pi$ and $\omega$ is nondecreasing with $\omega(0+)=0$. This includes straight walls and regular $C^1$ walls up to the endpoint with the stated tangent and interior angle. Indeed an arclength parametrization of the latter differs from its linearization by at most the arclength times a modulus of continuity of the derivative. This bounds the direction of every short chord, and the two inclusions follow by taking the interior side. Angles beyond $\pi$ allow the domain above the supporting line and are understood as a mixed spectral problem. For a tank entirely below its free surface the relevant range extends through obtuse angles to $\pi$.

Write $L_*=\sum_i L_i$ and $C(\theta)$ as in (1) with $p=\pi/\theta$, now for $0<\theta<2\pi$. For any fixed $0<b<1/2$ the following holds with some constant $A_*>0$ in the error term.
$$
\begin{aligned}
 N(T)&=\frac{ML_*}{4\pi}T^2+
 \left(\frac{L_*}{2\pi}+\frac M\pi\sum_v C(\theta_v)\right)T+O(E_b(T)),\\
 E_b(T)&=T^{2/3}+T^{1-b}\log^3T+
       T\omega(A_* T^{b-1}\log T).                             \tag{A2}
\end{aligned}
$$
The count here is unsmoothed. Uniformity holds for a fixed number of segments with $M,L_i$ in compact positive ranges, $\theta_v$ in any compact subinterval of $(0,2\pi)$, common $\omega,r_0$, positive minimum separation, and a common flat collar away from the endpoints. More precisely, decrease $r_0$ so the endpoint balls are disjoint, each $L_i>4r_0$, and the angles on the two sides of (A1) stay in a slightly larger compact subinterval. In some fixed neighborhood of the middle of each segment, starting at distance $r_0/2$ from the ends, the domain must agree with the half-plane $y>0$. For a fixed domain this last property follows from compactness and the boundary charts. No control of holes or of the distant walls is required beyond the stated domain assumptions.

In particular (A2) gives a remainder $o(T)$ for any such modulus. If $\omega(r)\le C r^\gamma$, $0<\gamma\le1/2$, take $b=\gamma/(1+\gamma)$ for
$O(T^{1/(1+\gamma)}\log^3T)$. If $\gamma>1/2$, choose
$$
 1/3<b<\min(1/2,1-1/(3\gamma)).
$$
The error is then $O(T^{2/3})$. This covers $C^{1,\gamma}$ walls with such $\gamma$ and in particular smooth curved walls. The same bound holds for straight walls uniformly through the angles $\pi/(2q)$ and through the right angle.

## B. A uniform family of straight model domains

First work with a single segment and straight ends. Fix a compact interval $I\subset(0,2\pi)$ containing all the angles used in (A1), including the perturbations. Choose $a>2$ so large that
$$
 \arctan(2/a)<\min(\inf I,2\pi-\sup I).
$$
The side piece of depth $H$ is
$$
 E_{\theta,H}= W_\theta\cap\big((-aH,aH)\times(-H,H)\big).
$$
For $x\ge aH/2$ inside the box it is exactly the portion $y>0$. Its right edge thus matches the vertical interval $(0,H)$. Join two such pieces, reflected at the right endpoint, by the rectangle $(aH,\ell-aH)\times(0,H)$, including the two open interfaces. Denote this domain by $D_{\ell,H}(\alpha,\beta)$, with free segment of length $\ell$. Put
$$
 \lambda=1/(8a),\qquad D_\ell=D_{\ell,\lambda\ell},\qquad
 0<H\le\lambda\ell .
$$
These caps are nested in $H$, and the smaller cap agrees with the larger wherever the distance to the free segment is less than $H$. Indeed within either end box both consist of the same sector there. Where a smaller box ends, the larger sector is the lower half-plane for $|y|<H$ and $x\ge aH$, by the choice of $a$. Beyond the segment on the outer side of either box the horizontal distance is already at least $aH$. Thus artificial cut boundaries lie at distance at least $H$ from the segment. Use distance to the **segment**, including its endpoints, throughout the decay estimates.

The trace and counting bounds of (3) hold uniformly on $D_\ell$ and on the side pieces of length $aH$ with either Dirichlet or Neumann condition at $x=aH$. Here and below use these bounds at lengths at least one. We give the details.

* A sufficiently narrow fixed acute isosceles triangle with base the full free segment lies in $D_\ell$. For a side piece one may use a right triangle of base $aH$ with a sufficiently small fixed left angle and the vertical right edge. Choose the small angle below $\inf I$ with tangent below $\lambda$. The triangles have the same top trace as the respective domains. Restricting a negative subspace to such a triangle preserves its dimension and negativity since the volume term is nonnegative and a function with zero top trace cannot have negative form. This gives all upper bounds, including the vanishing estimate at $t\ge B$, and the multiplicative trace inequality with the indicated length by restriction. For the whole cap use the two side trace inequalities and the rectangular one to obtain the version with $H^{-1}$.
* For a lower bound take $h=C_0\log(2+\ell)$ for large $\ell$, and use the rectangle $ah<x<\ell-ah$, $0<y<h$ with zero boundary data except on top. It lies in $D_\ell$. For a side piece take $h=C_0\log(2+aH)$ and the interval $ah<x<aH$. Extend by zero in both cases. These give the same lower bounds as in §2. For bounded lengths nonnegativity suffices.
* The uniform Sobolev inequalities for §7 also hold. On the fixed box of $E_{\theta,1}$ its radial extent is
  $r(\varphi)=1/\max(|\cos\varphi|/a,|\sin\varphi|)$, bounded above, bounded away from zero and Lipschitz. Send a unit half-disk to the side piece by multiplying the polar angle by $\theta/\pi$ and the radius by $r$ at the resulting angle. These maps and inverses are uniformly Lipschitz. Indeed on the allowed angular intervals the chord distance on the unit circle is uniformly comparable to the angular distance, and radial scaling by a positive bounded Lipschitz function with positive lower bound preserves this property in polar coordinates. Change of variables and dilation now give the stated $L^6$ estimate on each side piece. For $D_\ell$ the central rectangle has fixed aspect ratio. Add the estimates over the three pieces. The same angular map without the radial factor handles infinite sectors.

Write $Q_\ell$ for the index on this $D_\ell$. All these assertions allow angles varying with $T$. They cost no factor singular at a reflected-wave threshold.

## C. Uniform reduction and length averaging

Set $\epsilon=T^{-b}$ in (4) and use the same dyadic bands, depth $H=A\log T/\tau$ and $\eta=T^{-20}$. The side widths are now both $aH$. We detail how the estimates leading to (13) apply.

For (5), restriction to $D_{\ell,H}$ gives the upper bound. For the lower bound the cap eigenfunctions obey the weighted energy estimate of §2 with $cy$ replaced by $c\,\operatorname{dist}(\cdot,S)$, $c=\tau/4$, for the segment $S$. In the identity the subtracted term $c^2$ becomes the squared gradient of this Lipschitz weight and is at most $c^2$. Each normalized negative eigenfunction at $t+\eta$ therefore has $H^1$ norm at most $C(1+\tau^{-1})e^{-c(H-1)}$ at distances beyond $H-1$. Freeing the two vertical interfaces and using §B and the rectangular spectrum bounds the dimension by $O(\ell)$. After the factor $O(\sqrt\ell)$ the same cutoff argument gives form error $O(T^{-40})$ on the entire unit sphere in this subspace. Cut to zero between distances $H-1$ and $H-1/2$ and extend by zero. This proves (5) and applies for every $c_0 T\le\ell\le C_0'T^2$.

In §3 the vertical expansion and (6) concern just the central rectangle, of length $d=\ell-2aH$. At each interface one can lift its smooth lowest-mode datum using a horizontal cutoff in the rectangular part $aH/2<x<aH$ of the side piece. The side indices after the strip is attached are bounded between the two joint conditions of §B. Thus (7) and (8) hold with $a_\theta=aH$, including at right angles. Over a small band the reference end index varies by $O(H\tau^2)=O(\log T)$, and on bands away from zero $H=O(\log T)$. As in §3 the number of singular points per band is $O(\log T)$ with multiplicity. The constant needs no eigenvalue separation estimate.

In §4 the inverse form argument and (9) apply without change, since they use a positive strip gap and the removal of neighborhoods of both restricted and unrestricted singular points. The second derivative error in (10) is $O(\epsilon^{-2})=o(T)$ and $aH=O(T^b\log T)=o(T)$. For (11) the displacement by at most $2\eta$ still incurs $o(T^{-10})$ phase error uniformly in the allowed lengths. The dyadic second derivative argument of §5 thus controls the fractional part and all ties by $O(T^{2/3})$. The omitted set now costs $O(T^{1-b}\log^3T)$ in the count. The variation cost $O(T^b\log^3T)$ is smaller. We obtain (13) with error
$$
 E_b^0=T^{2/3}+T^{1-b}\log^3T.
$$

The scaling part of (14) holds for $D_R$ by homothety. The ordering there needs a replacement. Let $K_R^\triangle$ be the flux operator on the fixed narrow triangle of §B with free length $R$, also contained in the infinite vertical strip. Variational restriction gives
$$
 K_R^\triangle\ge K_R,\qquad K_R^\triangle\ge K_R^0.          \tag{A3}
$$
The two positive differences are trace class as proved below. Apply the eigenvalue argument following (15) to each separately, then subtract. The operators on the right have complete orthonormal eigenbases for positive eigenvalues since their trace maps have dense range, by arbitrary smooth data supported in the open segment. The count difference integrates absolutely to $\operatorname{Tr}(K_R-K_R^0)$.

With (15) available, the averaging over $R$ in §6 gives
$$
 \int_0^B Z(t)\,dt=C(\alpha)+C(\beta)-1/2+
 O(\epsilon\log^3T+(T\sqrt\epsilon)^{-1}).
$$
All its inputs have just been established except (15). Here each angular pair is held fixed throughout a length average, even if chosen as a function of $T$. After multiplication by $X$ the error is $O(E_b^0)$. This proves (A2) for $D_\ell$ with $\omega=0$ once we prove (15).

## D. Signed corner traces

For $0<\theta<\pi$, $D_\theta$ in §7 is positive by sector inclusion. For $\pi<\theta<2\pi$ the larger sector contains the half-plane. Restriction in the opposite direction gives $D_\theta\le0$. At $\pi$ it vanishes.

The boundary heat kernel (20) holds for this whole range by the same angular expansion. The radial Neumann heat kernels are selected by finite Dirichlet energy at the vertex, excluding the singular radial solution, also when an angular order lies between zero and one. For the sign of $D_p^{\rm heat}$ in (20) start from the radial **whole-plane** evolution about $(z,0)$, $z>0$, with a smooth radial decreasing bump of mass two supported in a sufficiently small ball. Its restriction to the sector has initial mass one and equals the desired initial data for the comparison. On the free ray it has zero normal derivative. On the wall of angle $\theta$, the dot product of the outward normal $(-\sin\theta,\cos\theta)$ and the vector from $(z,0)$ to a point of this wall is $z\sin\theta$. Radial decrease gives a nonpositive flux for $\theta<\pi$ and a nonnegative flux for $\theta>\pi$. The heat comparison by a positive or negative part test and the limit to the point source show that $D_p^{\rm heat}$ has the sign of $\pi-\theta$, allowing equality. This also covers the portion outside the lower half-plane in a reentrant sector.

Apply (21) to the sign-adjusted difference so Tonelli applies. The single-order Bessel transforms still have $\nu\ge0$. The last integral there converges uniformly on compact angular ranges by the small-argument expansion and the exponential tail. Restoring the sign gives (21) itself. The absolute bound in (22) uses $|D_p^{\rm heat}|$ in place of $D_p^{\rm heat}$. Exhaustion by compact intervals for the positive or negative operator therefore proves
$$
 \operatorname{Tr}D_\theta=C(\theta),\qquad
 \|D_\theta\|_1=|C(\theta)| .                                 \tag{A4}
$$
In particular a reentrant endpoint contributes with a negative sign. Also $C$ is Lipschitz on every compact angular range. In the derivative with respect to $p$ the numerator becomes $\coth(pu)-pu\,\operatorname{csch}^2(pu)$, uniformly $O(u)$ at zero and bounded at infinity.

For completeness, the resolvent locality argument in §7 used only the uniform $H^1$ to $L^6$ estimates and the weak Neumann equation. Those estimates hold by §B. On the left half of the segment, $D_R$ and the left sector agree in a neighborhood of radius $cR$, uniformly for $\theta\in I$. Near the left endpoint this follows from the box at scale $\lambda R$. Farther along the segment it follows from the same flatness inequality $\arctan(2/a)<\min(\inf I,2\pi-\sup I)$ and from the separation of the opposite box. The claim for the triangle and strip is the same as in §7. On intervals $(j,j+1)$ far out on the free ray, agreement with the half-plane to distance $cj$ also holds by the angular bounds.

Let $\delta$ be the left angle of the narrow triangle. Apply the step trace test (19) on the left half to each positive difference in (A3). By locality their traces there agree up to $O(R e^{-cR})$ with the traces on $(0,R/2)$ of
$$
 D_\delta-D_\alpha,\qquad D_\delta-D_{\pi/2},
$$
respectively. These latter operators are trace class by (A4), so the step projections converge in the trace computation. Their tails have exponentially small trace by the far-ray comparison of §7, using the appropriate sign for each $D_\theta$. This proves finiteness for both positive compressions. Doing the same at the right gives finiteness of both positive operators in (A3) after subtraction of their respective smaller operators. Subtract their traces to cancel both narrow-triangle terms. Since $C(\pi/2)=1/4$, the result is exactly (15). This finishes the straight model proof.

## E. Transfer to tangent walls and separated segments

Use scaled coordinates $T\Sigma$ with free lengths $\ell_i=L_iT$. Let $Q^\Sigma_T(t)$ be its planar index for the form of §1 with the sum of the free traces. Separation gives (2) with this index. Uniformly for $t\ge0$,
$$
 Q^\Sigma_T(t)=\sum_i\ell_i k(t)/\pi+O(\log T),\qquad
 Q^\Sigma_T(t)=0\quad(t\ge B).                               \tag{A5}
$$
For the upper bounds place a narrow acute triangle with full free edge under each segment. These may be chosen disjoint with fixed small slopes by (A1), the flat collar and separation. Indeed on the first and last $r_0/2$ of each unscaled segment choose the slopes to stay inside the corresponding endpoint balls and narrower sectors, and on the intervening interval make the depth less than the common collar width. Restriction then gives the claim. The lower rectangular test from §B with $h=C_0\log T$ works inside these triangles, with a larger constant in the horizontal inset if needed.

For each $t\ge\epsilon$ through $B$ take the depth $H$ of §C. Fix a single angle increment for all these bands,
$$
 \Delta_T=\omega(A_*T^{b-1}\log T),\qquad
 A_*>2A\sqrt{1+a^2}.
$$
Use caps $D_{\ell_i,H}^{\pm}$ with endpoint angles $\theta_v\pm\Delta_T$. For large $T$ every minus cap is contained in $T\Sigma$. Inside the open $H$-neighborhood of its free segment, $T\Sigma$ in turn is contained in the plus cap. To verify these two statements on the end boxes, use (A1) with radius $A_* T^{b-1}\log T$ in the original coordinates. Where $x\ge aH$ and $|y|<H$ within the endpoint ball the domain equals the lower half-plane locally in that band, since both fixed bounding sectors from (A1) do so. This covers the region up to distance $r_0 T/2$ along the segment for large $T$. The remainder follows from the flat collar. The neighborhoods for distinct segments and their enlarged boxes are disjoint for large $T$.

Let $Q_{i,\pm}^{\rm cap}$ and $\mathcal Q_{i,\pm}$ denote the indices of these caps and their decoupled comparison models from §3. The inclusions and localization give
$$
 \sum_i Q_{i,+}^{\rm cap}(t+\eta)
 \le Q^\Sigma_T(t)\le
 \sum_i Q_{i,-}^{\rm cap}(t).                                 \tag{A6}
$$
The upper bound is restriction. For the lower bound cut the negative spaces of the plus caps to distance less than $H-1/2$ from their free segments as in §C. At parameter $t$ this costs less than the margin $(t+\eta)^2-t^2$ on unit vectors. Restrict to the actual section in each neighborhood and extend by zero beyond it. These functions belong to $H^1$ since they vanish near the artificial cut. Their traces on the segments are preserved and their nonnegative volume energies can only decrease. Their supports are disjoint across segments. Thus the entire direct sum maps injectively to a negative subspace, proving the first inequality even if the distant part of the cross-section connects all the segments.

Off the transverse threshold, (6) now gives
$$
 \sum_i \mathcal Q_{i,+}(t+2\eta)
 \le Q^\Sigma_T(t)\le
 \sum_i\mathcal Q_{i,-}(t-\eta).
$$
For counting, intersect the finitely many good sets of §4 for both signs and all segments. The complement still has $O(\log^2T)$ components of total length $O(\epsilon\log^2T)$. Use (A5) and the model-domain bound (3) there. On the intersection the model term for each sign differs from the corresponding full straight model count $Q_{\ell_i}^{\pm}(t)$ only at the threshold exceptions of (11), with bounded cost per exception, by the same phase shift estimate. The discrepancy bound in §5 applies separately to each sign and each segment. Summing therefore sandwiches $N(T)$ between the sums of the plus and minus **straight** counts with an extra error $O(E_b^0)$. The straight formula and the compact-interval Lipschitz bound from §D change the linear coefficient by $O(\Delta_T)$ on either side. This proves (A2).

The comparison only requires an angular modulus near the endpoints. In particular the remainder for smooth curved walls is unchanged even when the curvature is nonzero at the shoreline.
