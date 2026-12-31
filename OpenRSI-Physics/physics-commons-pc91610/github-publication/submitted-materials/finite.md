# Finite synthesis

This note uses (1)–(7) of [the theorem](proof.md) and the representations in [Edge functions](edge.md).

**Finite-list assertion.** Independently at each end specify $0<\tau<1$, finitely many initial positive-side heights $h_j>0$ followed by ones, and a finite list $k_1,\ldots,k_K>0$ on the negative side. For these data there exists a unique profile up to sign with (16) and type $\tau$. It has bounded positive-side gaps. Choose finitely many moves at each end. For all large $n$ there is a continuous family on the interval in §4 of the theorem such that uniformly there
$$
 n^4[L+\lambda b-F(\lambda)]
          \longrightarrow \frac c4 \sum_\pm\mathcal E_{a_\pm}.
                                                                    \tag{17}
$$
We first describe how the two frequencies are controlled. All implied constants in this note may depend on the two fixed lists and frequencies.

## 1. Auxiliary roots

Write $y=(x-m)/h$ as in (5). Place real roots at $y=\pm\cosh t$ for $t$ in fixed small closed intervals away from zero. In the angular variable $\theta$ with $y=\cos\theta$ these correspond to $i t$ and $\pi+i t$. Put
$$
 P_t(u)=\frac{\sinh t}{\cosh t-\cos u},
 \qquad
 G_t(u,v)=\tfrac12\log\frac{\cosh(v+t)-\cos u}{\cosh(v-t)-\cos u}
 \quad(v>0).
$$
The letters $P_t$ here stand for circle Poisson kernels. Let the two auxiliary measures be constant densities $d_+,d_-$ on the same interval $[b,d]\subset(0,1/10)$, with $d$ small and $b$ much smaller. Use $u=\theta,\theta-\pi$ respectively. The densities can be chosen so that
$$
 D(\theta)=1-\sum_\pm d_\pm\int_b^d P_t(u)\,dt,\qquad
 D(0)=\tau_+,\quad D(\pi)=\tau_-,\qquad D\ge\eta>0.             \tag{18}
$$
Indeed the two diagonal integrals are $\int\coth(t/2)\,dt$, arbitrarily large, and the off-diagonal ones $\int\tanh(t/2)\,dt$ bounded. Thus both densities are positive and arbitrarily small. The sum of Poisson potentials is convex in $\cos\theta$ and takes its maximum at an endpoint.

We also require
$$
                 \sum_\pm d_\pm\int_b^d G_t(u,v)\,dt
                             \le (1-\eta)v                      \tag{19}
$$
with $\eta$ decreased if needed. For the nearer angular endpoint use $G_t(0,v)$ as upper bound. For $t>2v$ this equals $v\coth(t/2)+O(v^3/t^3)$ by the formula with hyperbolic sines. For $t\le 2v$ the integral over the given interval is $O(v)$, by scaling the logarithm of $(t+v)/|t-v|$ for small $v$ and boundedness away from its singularity for $v\ge1$. At the farther endpoint $\cos u\le0$ and $G_t(u,v)\le Cv$ for $t\le d$, by differentiating. The error after multiplication by the densities is as small a multiple of $v$ as desired.

Take $\lfloor n d_\pm(d-b)\rfloor$ equally spaced midpoint samples of the interval on each side. Denote these fixed auxiliary roots collectively by $S$, also writing $S(y)$ for their monic product and $s_0$ for their total count. In (18) replacing the measures by masses $1/n$ at samples preserves a uniform positive bound and all fixed derivative bounds. In (19) the corresponding sum without division by $n$ is at most $(1-\eta)nv+O(\log n)$ off disks of radius $n^{-10}$ around the sampled poles modulo $2\pi$. For $v<b/2$ the error is $O(v)$. Indeed midpoint errors on monotone pieces are bounded after summation by their total variation. Near the singularity remove the at most four cells closest to $v$ and bound their sampled values by $C\log n$, using positivity of the omitted integral. Elsewhere the log derivative bound $C(1+|t-v|^{-1})$ suffices. For $v<b/2$ the kernels and their $t$ derivatives are $O(v)$. The integer rounding of the mass has the same error. We use $d$ small enough that the auxiliary roots lie strictly inside $-2<x<2$.

## 2. Weighted oscillations

For the moment in addition to $S$ fix $K_++K_-=K_0$ exterior roots at $y=\pm\cosh t$ with $0\le t\le b/4$ on the respective sides. The remaining $m_0=n-s_0-K_0$ roots are free in $(-1,1)$. Choose them and a positive multiplier so that
$$
               \sqrt{|w(x)-\lambda|/\lambda}\ |p(x)|             \tag{20}
$$
has the prescribed interior maxima from the two ends, with all intervening maxima one. There are $m_0+1$ lobes between the endpoints and the free roots. On the active interval (20) is
$$
     |g_n(\theta)|/k_\lambda(\cos\theta),\qquad
 g_n(\theta)=\sin\theta\,p(m+h\cos\theta)/\sqrt\lambda ,
 \quad k_\lambda(y)=\sqrt{(1-y^2)/(w(m+hy)-\lambda)} .
$$
The factors $k_\lambda$ have uniformly bounded analytic logarithms in a common neighborhood by ZC §5. In $y$ the logarithm of (20) has strictly negative second derivative on each lobe, since each real root adds $-1/(y-y_j)^2$, all roots lie in a fixed bounded interval, and the smooth remainder is uniformly bounded in second derivative. This holds also for the short exterior lobes.

For completeness the interior fit exists uniquely and depends continuously on the fixed exterior positions and $\lambda$. For equal targets use the weighted monic minimax polynomial of degree $m_0$ with the positive interior weight incorporating all fixed factors. Existence follows by evaluation at $m_0$ distinct interior points to bound lower coefficients. Its extremal set is finite by the strict lobe concavity once all roots are real, or by real analyticity and vanishing at the endpoints before that is known. If there are fewer than $m_0+1$ alternating extrema, a polynomial of degree less than $m_0$ with a sign change in each gap between successive sign groups reduces the norm by a small perturbation. Thus the roots are simple interior roots. Uniqueness follows by averaging minimizers and using alternation at the average, which forces equality there. Now deform the common target continuously to the prescribed positive heights. The derivative in the logarithm of the multiplier and the free roots consists of the rows $(1,-1/(y_i-y_j))$ at the distinct maxima $y_i$, with the fraction indexed over roots $y_j$. It is invertible since a linear combination vanishing at every maximum has numerator degree at most $m_0$. No solution can degenerate along this path. The multiplier for fixed degree stays bounded above by interpolation on an interior interval using the norm bound on the full polynomial, and below by the positive targets and bounded roots. A gap closing would force its height to zero. Compactness and the inverse function theorem therefore continue all solutions both ways and preserve uniqueness. The same argument gives continuity when some fixed exterior roots coincide or reach the endpoints.

## 3. A gap estimate independent of the exterior positions

Every angular gap between consecutive interior maxima, including the two end gaps, is $O(1/n)$. We prove this using a comparison polynomial which only shares the auxiliary roots.

Choose a small fixed $\delta>0$, $J=\lfloor\delta n\rfloor$, $M=n-s_0-J$. Put
$$
  D_n(\theta)=n-J-\sum_{S}P_t(u),\qquad
  \phi(\theta)=M^{-1}\int_0^\theta D_n(v)\,dv .
$$
This is an odd circle diffeomorphism, taking $\pi$ to $\pi$, with uniformly bounded derivatives of all fixed orders and derivative bounded below. Use $S$ and the $M$ interior roots $\cos\theta_j$ with $\phi(\theta_j)=(j-\tfrac12)\pi/M$ to form a polynomial $V$ of degree $n-J$. After scaling by a constant,
$$
                   |V(\cos\theta)|\asymp|\cos(M\phi(\theta))|.   \tag{21}
$$
To verify this subtract the logarithm of the corresponding Chebyshev product in the variable $\cos\phi$. The differences
$$
 \log\left|\frac{\cos\theta-\cos\theta_j}
                 {\cos\phi(\theta)-\cos\phi(\theta_j)}\right|
$$
are uniformly smooth functions of $\phi(\theta_j)$, including both endpoints, by factoring the cosines into two sines and using the odd periodic lift. Replace their sum by the midpoint integral with error $O(1)$ uniformly. The potential of the Chebyshev nodes' continuous measure is constant. For the remaining integral the node density is $D_n(v)/\pi$ on $[0,\pi]$. Its logarithmic potential plus $\log|S(\cos\theta)|$ is constant. Indeed the nonconstant Fourier terms of $\log|\cos\theta-\cos v|$ are $-2\cos(j\theta)\cos(jv)/j$, $j\ge1$. The moment of $P_t(v)$ is $e^{-jt}$ and the exterior log factor has coefficients $-2e^{-jt}/j$, with the same alternating sign on the left. This verifies cancellation, also by radial limits of the log series.

In a putative gap of length $L/n$ choose its center $\theta_0$. Multiply $V$ by the degree $J$ polynomial in $\cos\theta$ equal to
$$
 \sum_{\pm}\left(
 \frac{\sin((J+1)(\theta\pm\theta_0)/2)}
      {(J+1)\sin((\theta\pm\theta_0)/2)}\right)^2 .
$$
The angular weight (20), normalized further by $\sqrt\lambda/\sin\theta_0$, then has absolute value at most $C/(1+n|\theta-\theta_0|)^2$ times $1+C n|\theta-\theta_0|/L$. In a central interval of radius $C_0/n$ it has alternating sample values bounded below in absolute value by a positive constant at the peaks of (21), provided $C_0$ is fixed, $L$ sufficiently large, and $\delta$ chosen sufficiently small after $C_0$. Indeed the reflected kernel is nonnegative and the central one stays bounded below. The upper bounds on the spacings of those peaks are independent of sufficiently small $\delta$. Thus we can take more than $K_0+4$ consecutive samples there. Multiply the comparison by a fixed constant so it dominates the fitted polynomial at these samples while remaining smaller at every fitted maximum, by taking $L$ large. The difference after division by $S$ has degree at most $n-s_0$. It changes sign between the fitted maxima except possibly across this gap, giving at least $m_0-1$ roots outside the gap, and has more than $K_0+2$ roots inside. This contradiction proves the estimate including at the ends.

Both the supremum of $|g_n|$ on the real line and the reciprocal of its magnitude at the maxima are bounded. By the gap estimate the absolute log integrals of $g_n$ over angular intervals of length $1/n$ are $O(1/n)$. Indeed the translates $g_n(\theta_0+z/n)$ are locally bounded by trigonometric growth, and no limit is zero identically by a nearby maximum. For locally uniform convergence to a nonzero analytic function, logarithms of absolute values converge in $L^1$ on compact real intervals by factoring the finitely many nearby zeros. This argument also covers the endpoint intervals by reflection.

## 4. Exterior growth and matching the remaining heights

The exact circle counterpart of (8) is
$$
 \log|g_n(\theta+iv)|=(n+1)v+\mathcal P_v^{\rm circ}\log|g_n|(\theta)
                -\sum_{\rm exterior}G_t(u,v).                   \tag{22}
$$
This follows by factoring the disk polynomial $e^{i(n+1)\theta}g_n(\theta)$ in $e^{i\theta}$, with the zeros in the open disk exactly the strictly exterior roots. The circle Poisson term is bounded for $v\ge1/n$ by the preceding log estimates, partitioning into intervals of length $1/n$ and summing the kernel suprema. Thus for $nv$ large, off the auxiliary disks,
$$
 \log|g_n(\theta+iv)|\ge c_4 nv-C-
                   \sum_{\rm short\ exterior}G_t(u,v),          \tag{23}
$$
where the last sum has at most $K_0$ terms. Indeed for $v\ge b/2$ the $O(\log n)$ error is absorbed. For smaller $v$ use the $O(v)$ error. Here and below $c_i$ denote positive constants.

Now vary the short exterior roots on each side in their respective ordered simplices $0\le t_1\le\cdots\le t_K\le b/4$, taking $t_0=0$. Let the maxima of (20) on the successive gaps $[t_{j-1},t_j]$ divided by their positive targets be $A_j$. These are continuous, vanish on a collapsed gap and are positive otherwise. On the outer face $t_K=b/4$, at least one $A_j$ tends uniformly to infinity. Choose $v$ in $[b/8,b/5]$ bounded away from all $K_0$ short roots by a fixed constant. Then (23) gives exponential growth there. In gap coordinates $l_j=t_j-t_{j-1}$ use the continuous map which adds $(1-A_j)_j$ then takes Euclidean projection onto $\{l_j\ge0,\sum l_j\le b/4\}$, separately on each nonempty side. Brouwer gives a fixed point. On the outer face the vector of increments cannot be in the outward normal cone, since one increment with positive gap is negative. Off this face no collapsed gap is possible at a fixed point, since its increment is positive. Thus all targets are met.

Every solution is interior, with nonsingular Jacobian by the same rational interpolation as before using all free roots and heights. Compactness and continuation therefore permit a continuous choice over the stated $\lambda$ interval at each sufficiently large $n$. All short exterior roots satisfy $nt_j=O(1)$. Otherwise at a side with $n t_K$ diverging, take $v$ between $t_K/3$ and $2t_K/3$ separated from all short roots by a fixed fraction of $t_K$. In (23) each remaining term is bounded there, contradicting the prescribed exterior heights in (20), since $k_\lambda$ extends to this short exterior interval. This argument and all preceding bounds apply uniformly in $\lambda$.

## 5. Identification of the limits

Take limits of $g_n/k_\lambda$ at $\theta=z/n,\pi-z/n$, using local analytic compactness. Up to sign they have the prescribed form $f(z)=\sqrt a\,zP(z^2)$ by (5), since $k_0(\pm1)^{-2}=|w'(\pm1)|/2$. Real-rootedness gives the allowed zero locations. All prescribed heights persist, by compactness of every fixed sequence of early lobes and of all short exterior roots in these coordinates. No positive target can collapse by the local derivative bound. The first positive-side target prevents a root of $P$ at zero from the positive side, and the negative targets do so from the other side. The upper gap bound persists for all positive lobes and yields the real log bounds as in §3. For fixed $z$ with $\Im z\ge1$ away from the limiting imaginary roots, (22) gives
$$
 \log|f(z)|=\tau_\pm\Im z+O(1)-\sum_{j=1}^{K_\pm}G(z,i r_j).
$$
Indeed the auxiliary contribution divided by $\Im z$ tends to $1-\tau_\pm$ by expansion at $v=0$, and the opposite short roots contribute zero in the limit. The bound on the Poisson term is uniform in the fixed point. This proves the growth coefficient. The comb uniqueness of (16) now gives the asserted profile and convergence, independent of subsequence and up to sign. In particular this establishes existence for every strictly positive finite list.

We give a useful observation about bulk translates. Whenever $n\mathrm{dist}(\theta_n,\{0,\pi\})\to\infty$ with $0<\theta_n<\pi$, every limit of
$$
 g_n(\theta_n+z/n)/k_\lambda(\cos(\theta_n+z/n))
$$
is a sinusoid of amplitude one and frequency bounded above and away from zero. The same conclusion holds for translates far to the right of a sequence of edge functions if their real bounds, positive lobe gap bounds and positive lower bounds on late heights are uniform and the translated heights tend to one. In the latter statement take translations beyond all exceptional initial lobes, assuming a common bound on the exponential types.

Here are details. Each limit $g$ has bi-infinite alternating lobes with magnitudes one, by the gap and derivative bounds. Its zeros are all real. Moreover $\Im(g'/g)\le0$ in the upper half-plane. In the polynomial case replace the local angular coordinate by its tangent affine map in $y$ before taking limits. The relative variation of $\sin\theta$ is negligible, and the coordinate change in translated units is $O(1/(n\sin\theta_n))$ on compact sets. We thus have a limit of constant multiples of real-rooted polynomials, giving the sign. In the edge case put $X$ for the translation. Replace $Y=(X+z)^2$ by $X^2+2Xz$ with a change $O(1/X)$ in translated units, and replace the prefactor $X+z$ by $X$. Now use (10). The sign is strict by the maximum principle and nonconstancy of the logarithmic derivative. Thus $\log g$ is injective upstairs. On the boundary its values include every leftward ray with real part at most zero and imaginary part $j\pi$, $j\in\mathbb Z$, since each real zero reduces the argument by $\pi$ in the increasing direction. Each zero is simple by the uniform noncollapsed lobes and their order. These boundary values are impossible in the image by continuity of the inverse. Hence $g$ omits $[-1,1]$ upstairs and the harmonic argument of (11) gives a sinusoid. The bounds on frequency follow from lobe gaps and derivatives.

## 6. The excess

Make the selected finite moves in (5), so the physical distances are $h b_j/(2n^2)$ along the corresponding roots. Roots are ordered continuously and the reduced polynomials converge locally in (5). Hence (3) and its converse realize continuous contact costs at exactly $n$ sites. We verify (17) using (4) on $[-2,2]$ with height six.

First, the contour term is exponentially small by (23), since the contour stays away from the angular real axis and the auxiliary roots. The same growth off the short-root region controls both real tails $|x|>2$. More explicitly for $v\ge C/n$ on either exterior angular ray, off the auxiliary disks, (23) gives
$$
 |p(m\pm h\cosh v)|\ge c_5 \sqrt\lambda\, e^{c_6 nv}/\sinh v .
$$
Here $C$ is sufficiently large for all the bounded scaled short roots. As $T\le U$, $J+\log(U/T)$ bounds the two exterior logarithms together. The first term $J$ and the leakage $|w|T/\lambda$ have uniformly negligible scaled tails after $nv\to\infty$, using $|dx|=h\sinh v\,dv$, $|w|\le C(\lambda+v^2)$ and $\sinh v\le v e^v$. On the auxiliary disks the real integrals of $J$ are $O(n^{-9}\log n)$ in total. Indeed on the boundary of each such disk $|p|$ is exponentially large, and division by its single simple root followed by the minimum modulus principle gives the same lower bound times distance divided by disk radius within it. The angular and physical distances there are comparable. The trivial leakage bound suffices on these disks. For the move costs everywhere away from the selected roots use
$$
 0\le \log(U/T)\le\log(q/p^2),\qquad
 0\le U-T\le (1-U)(q/p^2-1).
$$
On the active interval $s(1-U)$ is bounded by (20) and the bounded prescribed heights. Off both fixed large scaled neighborhoods the move product differs from one by at most $C\sum_\pm(1+|Y_\pm|)^{-2}$, using the two coordinates (5). These bounds control the scaled tails of all move terms.

It remains to check the $\Psi$ integral and shifted zeros. The former vanishes outside the exceptional positive lobes since $(s-1)p^2\le1$ there. For zeros, (23) excludes the region $n|\Im\theta|$ large outside the auxiliary disks. Indeed there $|s|$ is large near the edges as well, by the simple zeros of $w$, and $|(s-\sigma)p^2|$ is exponentially large in $n|\Im\theta|$ up to a constant. To see this also off the real neighborhood, use $g(x)=(1-x^2)/w(x)$ holomorphic and bounded in the doubled rectangle as in ZC §4. The zero equation is
$$
                 (1-x^2-\lambda\sigma g)p^2-\lambda\sigma g=0 .
$$
The first factor is uniformly comparable in modulus to $|1-y^2|$ when $n|\Im\theta|$ is large, by the simple endpoint shifts $O(n^{-2})$. This cancels the sine denominator in $p^2$. On the rectangle boundary Rouché gives $2n+2$ zeros in all. Thus the auxiliary disks contribute $O(n^{-9})$ to the unscaled sum of imaginary parts.

In bounded vertical angular strips in units of $1/n$, away from the scaled endpoints, the equation is
$$
 \left(1+\frac{1-\sigma}{s-1}\right)(g_n/k_\lambda)^2=\sigma .
$$
No nonreal roots can occur along a sequence escaping both scaled endpoints in such a strip. Pass to a bulk translate and a limit of $\sigma$. For limits in $(0,1)$ the roots of the limiting equation are simple real and conjugacy applies. At zero take analytic square roots of the prefactor near a simple sine zero, reducing to two real levels. At one there are two roots counting multiplicity near each extremum by local convergence. They are real since at the actual extremum the left side is at least one, and the real levels on either side are crossed for $\sigma<1$. This proves the claim for the integration range.

On bounded scaled edge sets all remaining integrals converge by analytic convergence. For the logarithms involving $Q/P^2$ one may factor the finitely many roots. The exterior expected logarithm is bounded by $J$ with locally convergent logarithmic singularities. Local shifted-zero sums converge against compact continuous cutoffs, weighting each root by its positive imaginary part in $Y$. Compact zero counts are uniformly bounded for $0\le\sigma\le1$ by convergence and absence of any identically zero member of the limit family. Conjugation handles the reversed coordinate. The preceding exclusions show that no other contribution remains, both for the polynomials and for their limits by local convergence. After $|dx|=h\,|dY|/(2n^2)$ and $n^2\lambda\to c$, (4) gives (17).
