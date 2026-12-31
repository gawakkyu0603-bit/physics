# Agreement on more than seven eighths of the stellar belt

**Partial result for [PC-91594](https://github.com/OpenRSI-Foundation/physics-commons/issues/15676).** Use the notation and conventions of the question, including the fixed phase and all-time waveform. Write $\mathcal B=\{|z|<s\}$, and use surface area $|S|$.

**Theorem.** There is a measurable $S\subset\mathcal B$ with
$$
             |S|/|\mathcal B|<0.123171<1/8
$$
such that on the visible part outside $S$ every maximizing map agrees almost everywhere with the same binary map. On the antipodal set $-S$ the common sign is determined by the same linear expression as on the permanently visible cap. Also $A_*<0.01945$.

[Zhang and Cui](https://github.com/DelicateNorman/constant-flux-false-orbit/blob/6eb88a9b6b1d4d89f0e4d6385232bdaa543c460a/proof.md) establish cap agreement and several structural properties. [Gitchw, issue 15995](https://github.com/OpenRSI-Foundation/physics-commons/issues/15995) proves an exceptional fraction below $1/4$ and disjointness from the antipode. We use the grid lemma of [that fixed proof, §2](https://github.com/gitchw/physics-commons-contributions/blob/d08661c10cdf29fbd98394c285eafb868174854a/pc91594/proof.md). Here the key estimate is the dual **magnitude** forced on $-S$. It consumes some of the available $L^1$ norm in addition to what is needed for the first harmonic. The bound below still allows positive exceptional area. See [the scope comparison](prior.md).

## 1. The dual and the exceptional set

For real trigonometric polynomials $p,q,w$, set
$$
 H(n)=\pi^{-2}\int_0^{2\pi}\mu_+
             [p(t)+q(t)n\cdot e(t)+w(t)n\cdot f(t)]\,dt .
$$
Use cosine coefficients for $p_m,w_m$ and sine coefficients for $q_m$. Normalize $-q_1+c w_1=1$. Then $\int g H\,d\Omega=A$ for any feasible map. The infimum of $\|H\|_1$ is $A_*$. Indeed it is the distance from one normalized kernel to the linear space of kernels with normalization zero. By Hahn–Banach this equals the supremum of the pairing over the annihilator in the unit ball of $L^\infty$. For a member of this annihilator, all Fourier tests of $(F-1,X,Y)$ give the same scalar multiple of the required waveform by linearity. Continuity gives the identities at every phase, and changing sign if necessary permits a nonnegative scalar.

Averaging under $\lambda\mapsto-\lambda$ and under $H(z,\lambda)\mapsto-H(z,\lambda+\pi)$ preserves normalization and cannot increase the norm. Thus take a minimizing sequence $H_j$ with $p,w$ using only odd cosines and $q$ only odd sines. In formulas for one kernel suppress $j$ and put
$$
             a=-s p_1,\qquad b=c-s^2w_1 .
$$
Write $H=L+Q$ separating the term with $p$ from the other two. Replacing $\mu_+$ by $\mu$ gives the full-period expressions
$$
        \bar L=-a n_x/\pi,\qquad \bar Q=b z n_x/\pi .                  \tag{1}
$$
Indeed the frequency-one terms of $\mu\,n\cdot e$ and $\mu\,n\cdot f$ give $-c q_1+(c^2-s^2)w_1=b$ as the quadratic coefficient. On $z>s$ the full-period expressions apply, so bounded norm implies bounded coefficients by independence there. Pass to limits $a,b$ along a subsequence, using the same letters for the limiting pair.

Two tests give useful bounds on this pair. The maps $n_x$ and $2 n_x z$ have norm at most one. The first has response $(F-1,X,Y)$ equal to $((2s/3)\cos t,-\sin t/4,c\cos t/4)$. For the second the response is
$$
 \left((sc/2)\cos t,-(4c/15)\sin t,
                         (4/15)(c^2-s^2)\cos t\right).
$$
The first two moment integrals on the hemisphere with weight $\mu_+/\pi$ give $2d/3$ and $(I+dd^\top)/4$. The cubic moment with that weight uses half the sphere integral of the even quartic $\mu n_i n_j n_k$, giving $(2/15)(d_i\delta_{jk}+d_j\delta_{ik}+d_k\delta_{ij})$. Consequently
$$
       |1/4-2a/3|\le A_*,\qquad |4b/15-ca/2|\le A_* .
$$
With the independent amplitude bound in §4 these imply
$$
                 0.34\le a\le0.41,\qquad0.28\le b\le0.54.          \tag{2}
$$

Choose a countable $L^1$-dense subset of all maximizers and take a convex average $g_0$ with all weights positive. This is a maximizer by dominated convergence. Wherever $|g_0|=1$, the chosen maps agree with it almost everywhere, and this passes to all maximizers by density. Put $S=\mathcal B\cap\{|g_0|<1\}$. Since
$$
              \int(|H_j|-g_0H_j)\,d\Omega=\|H_j\|_1-A_*\to0 ,
$$
pass to a subsequence along which the nonnegative integrand tends to zero almost everywhere. In particular $H_j\to0$ almost everywhere on $S$. Equation (1) forces the common sign $\operatorname{sign}((-a+bz)n_x)$ on the cap, since by (2) the limiting kernel is nonzero there off a null set.

## 2. What slack costs at the antipode

We claim $L_j\to0$ and $Q_j\to0$ separately almost everywhere on $S$. Use lifted entry and exit phases $u=\lambda-\alpha,\ v=\lambda+\alpha$, with $\cos\alpha=-cz/(sr)$ and $0<\alpha<\pi$. In a sufficiently small rectangular chart set $x=\tan(u/2)$ and $y=\tan(v/2)$ away from chart poles. Then up to a fixed sign
$$
 n=(1-xy,\ x+y,\ -\sqrt2(1+xy))/\sqrt D,\qquad
 D=3+x^2+y^2+4xy+3x^2y^2 .
$$
The integrals extend exactly over $(u,v)$ on the time line. Taking primitives of the linear and quadratic coefficients, $\sqrt D L_j$ is a sum of a polynomial in $y$ of degree at most one with coefficients depending on $x$ and one in $x$ of degree at most one with coefficients depending on $y$. Similarly $D Q_j$ has this form with degree at most two.

On almost every $12\times12$ grid, gitchw's direct-sum lemma says precisely that these spaces of sampled arrays, the first multiplied entrywise by $\sqrt D$, have zero intersection. Thus on each such fixed grid, convergence $D H_j\to0$ in all cells forces separate convergence by finite-dimensional linear algebra.

For almost every point of the chart image of $S$, such a grid through that point exists within the set of convergence $H_j\to0$. Indeed use a two-dimensional density point which is also a density point in both coordinate sections, as holds almost everywhere by Fubini. Keep it as the first row and column anchor. Sample the other 22 coordinates independently in small intervals of equal length centered at the anchor coordinates. Each remaining cell misses the convergence set with probability tending to zero. Exceptional grids for the direct sum have probability zero for almost every anchor by Fubini. A finite union bound gives the required grid. Countably many charts prove the claim.

At the antipode the visible time interval is complementary, and the two homogeneous degrees have opposite parities. Hence for almost every $n\in S$,
$$
 H_j(-n)=-(\bar L_j-L_j)(n)+(\bar Q_j-Q_j)(n)
            \ \longrightarrow\ \frac{D_0(z)\cos\lambda}{\pi},
            \qquad D_0(z)=r(a+bz).                                \tag{3}
$$
The limit is nonzero almost everywhere on $S$ by (2). Section 1 therefore forces the same sign rule on $-S$ as on the cap. In particular the longitude of the antipodal observation point is $\ell=\lambda+\pi$, and the limit there is **$-D_0(z)\cos\ell/\pi$**.

## 3. A penalty inequality

For $|z|<s$ write
$$
 R(z)=\lim_j\int_0^{2\pi} H_j(-z,\ell)\cos\ell\,d\ell .
$$
With $v=z/s$, $\theta=\arccos(cv/r)$, set
$$
 W=\frac{2(1-v^2)^{3/2}}{3\pi s r},\qquad
 U=\frac r\pi(\theta-\sin\theta\cos\theta),\qquad V=cW+zU .
$$
The latitude kernels of Zhang and Cui give
$$
                         R(z)= W-aU-bV.                             \tag{4}
$$
Indeed their $P(-z)=sU$, $K(-z)=s^2 W-czU$ and the multiplier of $w_1$ after normalization is $c K(-z)+z U$. This also follows from §4 below.

Fix $\eta=22/1000$ and take any measurable $\alpha(z)\in[-1,1]$. Write
$$
 \begin{split}
 C(a,b)&=\frac4\pi\int_s^1 r\,|bz-a|\,dz,\\
 h(D,\alpha)&=\frac4\pi\int_0^{\pi/2}
      (\eta-|D|\cos t-\alpha D\cos^2t)_+\,dt .
 \end{split}
$$
We have
$$
 A_*\ \ge\ \frac{\eta}{\pi}|S|
       + C(a,b)+\int_{-s}^{s}
                [\alpha(z)R(z)-h(D_0(z),\alpha(z))]\,dz.             \tag{5}
$$
To prove this subtract the test $\alpha(z)\cos\ell\,H_j(-z,\ell)$ from the absolute value on the belt, leaving a nonnegative remainder. The test converges in integral by (4) and coefficient convergence. On $-S$ apply Fatou's lemma to the remainder. By (3) its limit is $(|D_0|\,|\cos\ell|+\alpha D_0\cos^2\ell)/\pi$. Bound its integral below by $\eta |S|/\pi$ minus the integral of the positive shortfall over the entire belt. This gives (5), counting the cap separately.

The certificate proves that for every $(a,b)$ in (2) the last two terms of (5) together are greater than $0.01060$ for a suitable $\alpha$. Since $|\mathcal B|=4\pi s$, this gives
$$
           \frac{|S|}{|\mathcal B|}
              <\frac{0.01945-0.01060}{4s\eta}<0.123171 .
$$

## 4. Certified amplitude bound

The certificate is [check.py](check.py), with [recorded output](check_output.txt). Run `python -I -B check.py` with python-flint 0.9.0. It uses 112-bit Arb enclosures and integer arithmetic. All finite decimals in the construction denote rationals.

Use only modes $m=1,3$ with $q_m=(c w_m-x_m)/m$ and
$$
 \begin{array}{c|rrr}
 m& x_m &p_m&w_m\\ \hline
 1 &1&-0.4675&0.22355\\
 3 &0.12898&-0.06958&-0.128 .
 \end{array}
$$
This is a normalized dual test. On latitude $-z$ put $\mu=sr\cos t-cz$ and define
$$
 P_m=\pi^{-1}\int\mu_+\cos(mt)\,dt,\qquad
 K_m=(2\pi s)^{-1}\int\mu_+^2\cos(mt)\,dt ,
$$
over one period. Then the kernel there is $\pi^{-1}\sum_m R_m(z)\cos(m\ell)$ with
$$
                   R_m=(x_m+cw_m)K_m+(p_m+w_m z/s)P_m .
$$
Indeed in the original observer coordinate $\mu_+ n\cdot e=\partial_t(\mu_+^2)/(2s)$ and $\mu_+ n\cdot f=(c\mu_+^2+z\mu_+)/s$ at latitude $-z$. Integration by parts gives the formula. The code integrates the displayed polynomials in cosine on $[-\theta,\theta]$ using $\sin(k\theta)/(k\pi)$, with $\theta/\pi$ at $k=0$. In particular the first mode has the form (4).

The trial cap norm is $C(-sp_1,c-s^2w_1)$ by (1). In the belt substitute $t=\sin\ell$ in a quadrant. The norm per latitude is
$$
              \frac4\pi\int_0^1|R_1+R_3(1-4t^2)|\,dt .
$$
For $p=R_1,q=R_3$ the integral without the prefactor is $|p-q/3|$ if the endpoint signs agree. For opposite signs it is
$$
       \left|p-q/3-\tfrac43(p+q)\sqrt{(p+q)/(4q)}\right|
$$
by splitting at the unique zero. Inconclusive comparisons use $|p|+3|q|$.

Here and in §5 the second derivatives in $z$ of all the relevant $R_m$ have $L^1(-s,s)$ norm below 80. For (4) use $|p_1|\le0.51,\ |w_1|\le0.5$ from (2), and the trial also obeys these bounds for both modes with $|x_m|\le1$. In the belt $|\partial_z\mu|<2,\ |\partial_z^2\mu|<5$, using $r\ge c$. In differentiating $P_m$ the boundary term vanishes once, then is bounded by $4|\theta'|/\pi$. For $K_m$ it vanishes twice. Hence
$$
 \|P_m'\|_1<7,\quad \|P_m''\|_1<21,\quad
 \|K_m''\|_1\le (4s/s)(4+5)=36 .
$$
For example the interior part of $\|P_m''\|_1$ is at most $20s$ and the endpoint part at most four. The product rule gives the claimed 80 bound. These estimates extend to the closed interval with absolutely continuous first derivatives since the endpoint singularities are integrable and the first derivatives have their one-sided limits.

On mesh width $\Delta$, the integrated absolute error of piecewise linear interpolation is bounded by $\Delta^2\|R_m''\|_1/8$, by integrating the Dirichlet Green kernel on each interval. The norm of the interpolant is bounded by the trapezoid rule on the nodal norms by convexity. Thus for $4N=4096$ belt bins the code adds $(4/\pi)(2s/(4N))^2(80+3\cdot80)/8$. The resulting upper sum, including the cap, is below $0.01945$. This proof of the amplitude bound does not rely on (2).

## 5. Uniform check of (5)

Here $N=1024$, and the belt bins have width $2s/N$. The certificate chooses one constant $\alpha$ per bin and parameter box. We detail how the finite comparisons cover the continuum.

1. **Test term.** At the midpoints use (4), rounding $W,U,V$ to integers in units $1/Q$ with $Q=10^8$. Each error is below $2/Q$ by checked enclosure. Midpoint integration over each bin with constant test has total additional error at most $10(2s/N)^2$, using the same derivative bound and the integrated Taylor remainder on both sides of the midpoint.
2. **Shortfall.** In a box for $a,b$, the code encloses $a+bz$ on each bin by endpoint arithmetic using positivity of $b$. If its sign is fixed, write it as $\sigma=\pm1$ and lower-bound $|D_0|$ by $p/Q$ using the minimum radius and minimum absolute linear factor. If the sign is uncertain take $p=0$ and $\sigma=1$, giving the trivial shortfall bound $2\eta$. For each candidate $k\in\{-100,0,20,40,50,60,70,75,80,85,90,95,99,100\}$ set $\alpha=-\sigma k/100$. With known sign the expression subtracted from $\eta$ in $h$ is then $|D_0|\,y(1-ky/100)$ at $y=\cos t$. The nonnegative factor has minimum at an endpoint of each cosine bin. The code partitions $[0,\pi/2]$ into 4096 equal angular bins and stores integer lower bounds for this factor, in units $1/Q$. Sorting them and using partial sums evaluates the upper sum of the positive parts with argument $p/Q$. The multiplier on this sum is $2/4096$, and the answer is rounded **up** in units $1/Q$. This is the variable called `loss`.
3. **Cap.** A lower bound on $C$ is obtained by testing $bz-a$ against $\operatorname{sign}(z-z_0)$ for any fixed split. The code chooses from 257 splits, including both endpoints. The two coefficients use the primitives $(z\sqrt{1-z^2}+\arcsin z)/2$ and $-(1-z^2)^{3/2}/3$ for $r$ and $zr$. For the amplitude upper bound in §4 it uses the exact crossing instead, after checking it lies on the cap.
4. **Parameter boxes.** The endpoints of the initial rectangle (2) are integers in units $1/10^6$. In each box the midpoint is used only to select a trial test in each bin and a cap split. For these fixed choices the rounded lower expression is affine in $a,b$ because the shortfall upper bound is uniform on the box. It suffices to take the least of the four corner values. The subtraction of $20/Q$ covers coefficient rounding, since the belt error is bounded by $2s(1+0.41+0.54)2/Q$ and the cap error by $(0.41+0.54)2/Q$. The negated first split used for the last cap split has error below $2/Q$ as well. A box failing the comparison is split into two closed boxes with a common integer endpoint. The depth guard would signal failure on an unresolved box. All 57 leaves pass with the strict threshold $0.01060$ after the midpoint error is subtracted.

This proves (5) with the stated uniform margin. No numerical assumption about the location or regularity of the maximizing maps is used.

