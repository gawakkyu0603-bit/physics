The manuscript proof.md is distributed as solution.md with its reviewed hash.

# Independent audit of the peak-speed delay, PC-91126

Review performed on 2026-12-27, 07:19–07:26 UTC. I checked the [question](https://github.com/OpenRSI-Foundation/physics-commons/issues/9773) against the [pinned proposal](https://github.com/DelicateNorman/capped-stirring/blob/be4d5615ddd8a6cf4a91809c2d0ed022842a4959/proof.md), including its smooth recovery. I inspected both manuscript versions below and rechecked the numerical addition.

| File | SHA-256 |
| --- | --- |
| Initial `proof.md` | `E8622FF834E3E2FA767CEC26D20BDF56F3FF24E70CF6D3DB34B2A7899F3D8FF1` |
| Revised `proof.md` | `CD9CF3054DBB418E08E2D14515246134427CB4CC4A05476BF4A54ED7737A7523` |
| `check.py` | `64FF689C6DD9153D37798AF448CFFEBE6E3EA3332194FFB2544F0404CBBE2C34` |

**Verdict.** I found no mandatory correction. Sections 1–9 are unchanged across this revision and give an effective specification of the limit. Section 10 gives an additional verified enclosure. The rational programs need only be finite for the value proof. They become very large even at the first mesh and I did not solve them. I ran the separate integer certificates and independently rechecked their inequalities.

## 1. Relation to earlier results and the two physical constraints

The pinned proposal already supplies the averaged problem and the two-stage recovery in its Sections 3–9. The unrestricted averaged solution appears in [Gebhard, Section 3.1](https://arxiv.org/pdf/2409.16886#page=25) and is recast in the proposal's Section 12. The question left by the proposal is the matching cubic coefficient. The new continuation and defect estimate in Sections 5–7 of the solution address that gap.

The reflected joint law cancels any constant mean horizontal transport while keeping the true initial and terminal traces. With probabilities $(1\pm\rho)/2$, the two conditional horizontal means are $m/(1+\rho)$ and $-m/(1-\rho)$. The vanishing-probability case forces $m=0$. The second symmetrization by $x\mapsto2c-x$ preserves oddness because $4c=1$ and the path is periodic. Quarter reflection imposes the value zero at $s=A$ and needs no derivative condition at the center. The scaling gives $Z_t=B^{-1}W_{t_{\rm phys}}$, $Z_s=\pm W_x$ and $ds=B^2|dx|$. Thus the rescaled energy has precisely the factor four, and the cap gives the diamond. Conversely the odd and even extensions have matching values at every seam.

I checked the points where an averaged solution could fail to imply perfect mixing for the original smooth problem.

* Stretching and convolution leave uniform horizontal energy and speed margins for each fixed $B>0$. The two layer fractions stay strictly positive. The vertical velocities are bounded by a fixed derivative bound times $1/K$ after regularizing. The streamfunction is continuous across the moving graph, so there is no singular velocity there. The material coordinates of each interior particle are constant. Thus one can choose a separate tube for almost every initial point and apply dominated convergence after spatial smoothing. No estimate uniform in the distance to the interface is required.
* Before the final tail, one chooses a grid and then takes $K$ a sufficiently large multiple of its side count. Each ideal final cell is exactly balanced. Smoothing errors and the initial mismatch can be made arbitrarily small for this fixed grid. All fields can rest at both time ends.
* For the local swaps the Hamiltonian has degree two, hence area linear in level. Central symmetry gives a half-period inversion. The gradient bound follows from $|x'|^{2j-1}\le R^{2j-1}$ for the normalized radius $R$, so the normalized derivative is at most $2R$. A smooth level cutoff makes the field vanish near the nonsmooth center and the rectangle boundary. A time multiplier of size $O(d)$ over $O(d)$ realizes the required $O(d^2)$ action. Equal counts after majority correction, the bipartite matching decomposition and parallel line sorting allow arbitrarily small area errors in a time bound independent of the number of tiles.
* In the grid tree schedule, a cell sees at most four transfers. Its initial excess plus those transfers plus accumulated errors stays below $6\ell^2/100$, so the next prescribed transfer can use the actual cell masses. Each generation can make its residual smaller than the next threshold. The fixed slots form a summable sequence. During the whole of each slot the displacement is $O(\ell)$, sufficient to pass from generation endpoints to every time for smooth tests and then for all $L^2$ tests. The tail speed at most $\min(1,B)$ on area one satisfies both pointwise-in-time budgets.

Thus one may take an infimum separately at each finite $B$, including for the paths depending on $B$ in the upper bound.

## 2. Calibration, startup and lower bound

Writing $F=\int Z^2$ gives $F=A(A^2-\lambda^2)/3$. For $0<\lambda<A$, integration by parts using the continuous slope of $z_*$ and the mean-zero difference yields $\int z_s^2\ge A/3$. This argument permits either sign of $Z$. The cap forces $Z_t=0$ on the unit-slope set, so Cauchy–Schwarz gives
$$
 |F'|^2\le F-U^2\int z_s^2\le 2A\lambda U/3.
$$
Also $2A\lambda/3=U E_*^2$, giving the stated clock inequality. Truncating the primitive of the clock in the variable $F$ avoids both singular endpoints. The integral of $E_*$ is $\sqrt{2/3}\,A^{3/2}\pi/2$, correctly yielding the physical $T_0$. For the cap-adjusted reference path the crossover is $\lambda=3/2$ for large $A$, with integrated excess tending to $1/2$.

For a startup, the a.e. bound on the gradient gives the Lipschitz estimate in the maximum norm, by smoothing on compact interior rectangles and taking limits. This justifies characteristic arguments along prescribed segments and shows that the active set lies in $s\le t$. The matched parabola has excess area $R^2/6$ and mobility $2R/3$. The tail in (6) has the positive sign because $\int_0^R(q-p_R)=-\int_R^\infty(q-s)$. The clock derivative with respect to area is $\sqrt{6/R}$, and $|L'|\le\sqrt J/2$ yields (7), including global Lipschitz continuity by truncation. The trial parabolic peak clock is one since the ratio is $(1+s/R)/2$ on the active interval. This proves the uniform bound $0\le C_H\le1/2$ and restriction gives monotonicity.

For the finite-to-infinite comparison, at fixed $H<A$ the cone from the boundary gives $q\ge s$. The characteristic through $(0,s-t)$ gives $q\le s$ for $s\ge t$. Energy is unchanged upon extension by the identity. The negative sign of $\int(q^2-s^2)$ in Section 4 gives $\lambda^2\le6L_H$. The clock convergence is uniform on every fixed bounded parameter range. No optimization is interchanged with an unbounded parameter limit in (8).

## 3. Continuation and decay for nonsmooth slices

The continuation starts at the chosen parameter $R$, which need not coincide with the finite norm parameter. Choosing $A>t$ gives $A-q>0$ on $[0,A)$. The supremum in (10) exists by coercivity. Completing the square gives the upper cone on $s\le A$, and for $s\ge A$ one uses $|s-y|\ge A-y$ on $0\le y\le A$. The touch inequality bounds $|y-s|/h$ from both sides by the local slope bound for $z_0$ at $y$, with $h=\lambda-R$. Substituting $z_0(y)=z+h z_s^2/2$ gives $U z_s^2\le2z$. In the interior $z$ is positive by the competitor $y=s$. Equations (11) and (12) follow directly. The ratio defining the peak clock on the strict-slope set is $Z(1+|Z_s|)/(2U)$ and is bounded by $\sqrt{2\max z_0/U}$. At unit slope the parameter velocity is zero.

The supremum formula makes $z+s^2/(2h)$ convex in $s$. The resulting one-sided bound $p_s\ge-1/h$ has the correct sign in the spatial convolution argument because the variance $(p^2)^\epsilon-(p^\epsilon)^2$ is nonnegative. On any closed interior parameter segment the integrated error tends to zero by bounded support, bounded slopes and spatial $L^2$ convergence. For the initial trace, the spatial derivative formula alone holds a.e. for each fixed parameter. Along any sequence $h\downarrow0$, intersecting those full-measure sets and using $|y-s|\le2M_0h$ reduces the limiting maximization to a strictly concave quadratic. This gives strong spatial $L^2$ convergence at the join. Working on the full line before dividing by two avoids any erroneous zero-flux assumption at a cusp at the origin.

An explicit stress test illustrates this last issue. Let $d=2$ and $q(t,s)=\max(s,\min(t/(2\sqrt d),2d-s))$ until $t=4d\sqrt d$. The moving plateau has length at most $d$, so the path satisfies both startup budgets. At its last time $R=\sqrt6\,d$. Take $A=12$, $U_0=A-R$, $b=A-d$, $h=\lambda-R$ and $w=hb/U_0$. The initial $Z$ on the positive half is $b-|s-d|$. Optimizing over the two pieces in (10) gives $z_s=(A-2d+s)/U$ for $s<d-w$, $(d-s)/h$ on $[d-w,d+w]\cap[0,A]$, and $-(A-s)/U$ beyond $d+w$. The half-interval integral is
$$
 I(R+h)=
 \begin{cases}
 [2b^3/U_0^2-(A-2d)^3/U^2]/3,&w\le d,\\
 [b^3/U_0^2+d^3/h^2]/3,&w\ge d.
 \end{cases}
$$
Both branches agree at the transition and decrease strictly. This tests the nonsmooth monotonicity claim independently, including a jump of the slope at zero. It is a high-defect example and need not use the energy clock alone.

Allowing a nonzero mean in the calibration gives $I-A/3=2M/\lambda+D$. The equation $M'=(I-A/3)/2$ then yields $P'=D/(2\lambda)$ and $(\lambda D)'=\lambda I'$ as measures. The strong initial trace fixes the integration constant. Integrating $D_R R/(2\lambda^2)$ gives (14). At the join all differences are supported in a fixed bounded interval. The expansion $z_0=A/2+R/2-q+O(1/A)$ there and its a.e. differentiated version imply both limits in Section 6. Area matching suffices for $M(R)\to0$.

## 4. Sharp upper bound and computability

For $K\sqrt R D_0<1/2$, $R\ge4$, the constants in Section 7 give $E^2\ge 11A/(6U)$, dominating $A^2/((A-R)U)$ for all sufficiently large $A$. The upper bound is integrable for $E$ at the final parameter since $E^2=O_A(1/U)$. The clock is absolutely continuous with Lipschitz inverse and maps null sets to null sets. This transfers the differential inequalities to a.e. new time. The cap and uniform terminal trace then extend the path to the endpoint.

I recomputed the cancellation in (15) using $(2\lambda/E_*)'=(1-\lambda/U)/E_*$. The error term after the total derivative is exactly $D/(2E_*)$. Its integral is at most $K D_R\sqrt R$ by (14). The upper boundary term vanishes and the lower one is $2M(R)/E_*(R)\to0$. Sending $A\to\infty$ for this fixed slice proves (9). In Section 8 one has $\tau(4)<4.5$ and $3a/(4K)=1/3$, so the differential inequality on $[5,H]$ integrates with the stated power and constant. Taking the infimum of $e(H)$ does not require an attained startup.

For the finite programs the number of grid intervals per side is $2304H^7$. Each time slice inside a strip integrates constant triangle costs against affine lengths. Both one-sided limits suffice even along a strip boundary. The perspectives are continuous on the constrained diamond including its corners since $u^2/(1\pm v)\le |u|$ there. Cone feasibility and the nodal compactness argument are valid. Clipping from below by $s$ and extending gives exactly the startup boundary conditions and cannot increase energy.

For the reverse inequality, the even extension doubles the half-line integral. An even box convolution restores the half bound by symmetry after Jensen. Translating the averaging square gives the modulus in Section 9 directly from its symmetric difference and the derivative bound. Interpolation changes each slope by at most $2h/\epsilon$ and the integrated energy by at most $24Hh/\epsilon=\eta/2$, using the coordinate derivative bounds $2,1$ for $f$. The terminal loss bound simplifies to $7/(12H)+1/(1152H^5)<1/H$. Together with (16) this gives both directions of (1). The finite optimization sets are semialgebraic over the rationals with bounded objective and attained maximum, so quantifier elimination suffices in principle. The intervals need not be nested since all contain the limit and the widths go to zero.

## 5. Numerical revision and independent checks

I ran `python -B check.py` with assertions enabled. The reported $X$ was $210801218626$, the final upper index $101532$, and the join time $10704694412968/3454775558144$. I also performed the following checks separately.

* The support identity in (18) follows by integrating $sq_s$ and using $q(t,t)=t$. On $t\le3$ the upper bound $L'\le1$ permits the $2N$ allowance in the integer recurrence. I repeated all lower steps by computing the floor of the square root and testing whether to increment it. At each step I verified $4l^3(r-1)^2<N(4l^4-3d^2)\le4l^3r^2$ for the chosen increment $r$. The final integer agreed.
* On a trial upper step the intercept conditions imply $u\ge0$ and $1-v-u=(1-z)(\beta-b(1+z)/2)\ge0$. The derivative with respect to $\beta$ at fixed intercept is nonpositive since $\beta z^2u\le v(1-v)$. The solution's interpolation error uses the exact chord remainder of the quadratic $u$ and the Lipschitz constant two in its first coordinate. The code's integer quadratic expands $g(Y)$ with the stated weights. Its ceiling formula is valid even for exact divisibility. Its test of the final inequality is independent of how the proposed increment was computed.
* For a second energy calculation I retained just the 93,341 proposed integer increments and reconstructed $X,Y$ from zero, rechecking the pointwise constraints in every interval. At the starting $\beta=X/P$ put $G(r)=(1-\beta+b(1-r)/2)^2/(1-\beta^2r)$. This is convex in $r$ by the perspective formula and $G'(0)\ge-1$ since $|b|\le1$ and $0\le u(0)\le1$. Consequently $(G(z^2))''\ge-2$. Applying the trapezoid rule to the convex function $G(z^2)+z^2$ gives a rigorous upper correction of $1/(6n^2)$. For $S'=2^{64}$ I summed the directly rounded values
$$
 W=\sum_{i=0}^n m_i
 \left\lceil
 \frac{S'[2n^2(P-X)+(n^2-i^2)Y]^2}
      {4n^2(n^2P^2-i^2 X^2)}
 \right\rceil .
$$
  This rounds the entire integrand independently at each of the 23,988,637 nodes visited. Every step satisfied $4(j+1)(3nW+S')<6n^2 S'N$. The smallest slack as a fraction of the right side was approximately $1.27176\cdot10^{-6}$. This calculation uses the manuscript's candidate path but a different integration error bound and rounding rule.
* The reduced join time is $T=1338086801621/431846944768>3/2$. With $X=210801218626$ and $N=2^{18}$, exact rational comparisons give
$$
 (3-0.12393294)^4>(2/3)^6(3X/N^2)^3,\qquad
 (T-0.12962645)^2<(2T/3)^3 .
$$
  In particular the same certificates imply $0.12393294<C<0.12962645$. At the join, $\beta=1$ matches $p_T$ exactly. Continuing on the energy clock gives constant excess thereafter, which suffices for the upper bound on $\sup_H C_H$.

The numerical checks are supplementary. The proof of the limit and its arbitrary-accuracy characterization rests on the analytic estimates and explicit finite approximation in Sections 1–9.
