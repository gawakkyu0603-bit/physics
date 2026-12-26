# A convergent two-sided computation of the Plummer escape-flux constant

**Yohtaro Soga** (Independent researcher)

**Theorem.** For [Physics Commons PC-90999](https://github.com/OpenRSI-Foundation/physics-commons/issues/8969), the sharp constant is the limit of the optima $R_n$ of the explicit finite rational linear programs in Section 5. For every integer $n\ge16$,

$$
 \boxed{\displaystyle
 \max\left(0,\frac{R_n-1/n}{1+512/n}\right)
 \ \le C_* \le\
 \frac{R_n+1/n}{1-7/n}+\frac{512}{T},\qquad
 T=100\cdot256\cdot10^{12} n^7.}
 \tag{1}
$$

The interval has width at most $20000/n$. These deliberately coarse sizes give a computability result. The programs at these sizes are far beyond practical numerical optimization. No decimal estimate from running them is claimed.

Xinglang Zhang and Zhiqing Cui posed this question. Their [pinned paper](https://github.com/DelicateNorman/plummer-escape-flux/blob/0a7368ffae596f06e152f75aca35b74c3670389a/proof.tex), Sections 1–8, supplies the normalization, a limiting inequality on the crossing population, augmented pressure identities, and an example separating the ordinary and subsequential problems. We use those pressure identities and the elementary angular powers from their Section 4. The change here is to retain the **whole orbit population** in the limit. A circular orbit still carries tangential pressure in that limit. Both pressures become translation invariant operators on log energy. Conversely, even approximate periodic solutions of both equations can be realized with a controlled loss by correcting the physical pressures at every radius. This is the step connecting a linear program to one continuous equilibrium.

## 1. Pressures and orbit coordinates

Use the notation of the question, $R=r^2=x^{-2}-1$, $Y=x-E-h/R$, and set

$$
 A=\frac{256}{35\pi},\qquad \alpha=\frac72,\qquad
 W_f(\delta)=\frac{1}{A\delta^\alpha}
 \int_0^\delta\!\int_0^{1/\sqrt2-E} f(E,h)\,dh\,dE .
$$

The physical phase density is $f/(24\pi\sqrt2)$. For independent $x,R$ let

$$
 p=\frac1R\int_{Y>0} f\sqrt Y\,dE\,dh,\qquad
 t=\frac1{2R^2}\int_{Y>0}\frac{hf}{\sqrt Y}\,dE\,dh .
$$

They are six times radial pressure and six times either tangential pressure. Also $t=\partial_R(Rp)$ and $\partial_x p$ is six times density. These follow by velocity integration and differentiation. For continuous $f$ on the indicated domain the derivative kernels are locally integrable, with continuous integrals by rescaling the integration triangle. Consequently $p=t=x^6$ on the physical curve suffices. Indeed $\partial_Rp=0$ there, so differentiating along the curve gives $\partial_xp=6x^5$. The mixed moments vanish by symmetry.

Fix a shrinking scale $\delta$ and set

$$
 s=\log(E/\delta),\quad y=\log(x/\delta),\quad
 z=e^{s-y}=E/x,\quad u=4Eh .
$$

Retain only accessible orbits, those with $Y>0$ somewhere. Let $\lambda_\delta$ be the pushforward to $(s,u)$ of $E^{-\alpha} f\,dE\,dh$ on them. At a fixed energy $E$, the allowed $z$ satisfy $E<z<1$ and

$$
 U_E(z)=4z(1-z)(1-E^2/z^2)>u\ge0 .
$$

In particular $u<1$. We will take limits on the closed angular interval $[0,1]$.

### The two limiting kernels

For $0\le u\le1$ and $0\le\theta\le\pi$ put

$$
 z=\frac{1+\sqrt{1-u}\cos\theta}{2},\qquad \tau=-\log z,\qquad
 w_P=\frac{1-u}{4}z^2\sin^2\theta,\qquad
 w_T=\frac{u}{8}z^2.
 \tag{2}
$$

Denote the images under $\theta\mapsto\tau$ of $w_i\,d\theta$ by $K_i(u,d\tau)$ for $i=P,T$. A point with $z=0$ carries zero weight. At $u=1$ the tangential measure is $(\pi/32)\delta_{\log2}$. Each kernel has mass at most $4$ and tail at $\tau\ge b\ge0$ at most $4e^{-2b}$.

For a nonnegative measure $\lambda(ds,du)$ define $K_i\lambda$ as the image of $\lambda(ds,du)K_i(u,d\tau)$ under $y=s+\tau$. If $\lambda$ has a smooth log-energy density $a(s,du)\,ds$ with finitely many angular labels, the output density is the sum of the convolutions of those densities against the corresponding kernels.

## 2. Every physical tail gives an exact limiting measure

We prove that along a sequence attaining the limsup for any one $f$, a subsequence gives a measure $\lambda$ such that

$$
 K_P\lambda=K_T\lambda=dy,\qquad
 \lambda([b,b+1]\times[0,1])\le B=256\quad(b\in\mathbb R),
 \tag{3}
$$

$$
 \limsup_{\delta\downarrow0}W_f(\delta)\le
 J(\lambda):=\frac1A\int_{s\le0,\,u=0}e^{\alpha s}\,d\lambda .
 \tag{4}
$$

**Physical kernels.** Multiply the physical pressures $p,t$ by $R/x^4$, so both target functions are $1-x^2$. Their integrals against $dy$ at fixed orbit, after removing the measure $\lambda_\delta$, have the following positive densities in $z$ on $U_E(z)>u$, where $D=\sqrt{1-E^2/z^2}$:

$$
 \frac{z^2\sqrt{U_E(z)-u}}{2D},\qquad
 \frac{z^2u}{4D\sqrt{U_E(z)-u}} .
 \tag{5}
$$

Indeed $Y/x=(U_E-u)/(4zD^2)$ and $|dy|=dz/z$. Denote the two roots of $U_E=u$ by $a<b$, including the endpoints when $u=0$. Since $U_E''=-8-8E^2/z^3$, we have $U_E-u\ge4(z-a)(b-z)$. The first density in (5) is at most $z^{5/2}$, and the second at most $z^3/(2\sqrt{(z-a)(b-z)})$, using $u\le4zD^2$. Thus their masses on $z\le q\le1$ are each at most $4q^2$.

As $E\to0$ and $u$ tends to any $u_0\in[0,1]$ along accessible pairs, the measures (5) converge weakly in $\tau$ to (2) at $u_0$. Here are details covering coalescing and vanishing roots. The maximizer of $U_E$ tends to $1/2$ by the strict maximum of $4z(1-z)$, the upper bound by that quadratic and convergence at $1/2$. Hence the roots converge to $(1\mp\sqrt{1-u_0})/2$ by the root equation away from zero and $u\le4z$ at a root tending to zero. The exact factorization

$$
 U_E-u=4(z-a)(b-z)\left(1+\frac{E^2}{abz}\right)
$$

follows after multiplying by $z$ and comparing constant terms. Substitute $z=(a+b+(b-a)\cos\theta)/2$. Since $a\ge E$ and $b$ stays away from zero, the last factor and $D$ tend uniformly to one on $z\ge q>0$. The resulting weights converge there to (2), even when the roots meet. The preceding small-$z$ bounds remove the cutoff. This also proves uniform convergence for continuous compactly supported tests of $s+\tau$ with $s$ in a fixed compact set, by the sequential criterion.

**Compactness.** In the limiting formula, $0\le\theta\le\pi/2$ has $z\ge1/2$, and the sum of its two masses is at least $\pi/64$ by (2). For all sufficiently small $E$, uniformly in accessible $u$, the sum of the physical masses on $z\ge1/4$ therefore exceeds $1/32$. Every orbit in a unit strip $b\le s\le b+1$ in that energy range contributes this much to the sum integrated over $b\le y\le b+1+\log4$. The sum is bounded by two per unit length. This bounds the strip mass by $64(1+\log4)<160$. The estimate holds simultaneously for all strips below any fixed upper $s$ once $\delta$ is sufficiently small.

Extract a vaguely converging subsequence on compact strips, using local mass bounds and a diagonal argument. The limit obeys (3)'s strip bound, for example by testing open enlargements or by integrating the same argument on strips of length slightly above one. For tests on a fixed $y$-interval, only $s\le\max y$ enters. The remote negative strips contribute a uniformly summable geometric tail by the $4q^2$ bound. Passing (5) to the limit on the remaining compact sets gives the equalities in (3), since $1-x^2\to1$ there.

Finally, on the crossing triangle with $s\le0$ we have $0\le u\le4\delta/\sqrt2$. Use the closed-set upper bound for weak convergence on each compact rectangle $[-N,0]\times[0,\eta]$ with weight $e^{\alpha s}$, then take $\eta\downarrow0$ and $N\to\infty$. The omitted negative strips are uniformly negligible. This proves (4) without any regularity of the limiting energy marginal. The limsup is finite already from $x=2\delta$, where $Y\ge\delta/2$ on the counted set for sufficiently small $\delta$, giving $C_*\le16\sqrt2/A<16$.

## 3. A bounded correction of both physical pressures

We now use $y=\log x$ and $s=\log E$ without reference to a window. Write $\|b\|_k$ for the maximum of the uniform norms of derivatives of orders $0$ through $k$ with respect to the log coordinate. Let

$$
 f_{\rm iso}=c E^{7/2},\qquad
 c=\frac1{\mathrm B(1,3/2)\mathrm B(9/2,5/2)}
   =\frac{1536}{7\pi}>32
$$

on $E>0$. All distribution functions below extend by zero to $E\le0$. The isotropic model gives $p=t=x^6$ by direct integration.

Suppose a trial population has missing pressures $x^6 d_P,x^6 d_T$ on the physical curve. Define

$$
 b_0=2d_P-d_T,\qquad b_1=\frac{d_T-d_P}{1-x^2}.
 \tag{6}
$$

The apparent central singularity in $b_1$ will cancel. We assume smoothness through order four in the open interval, continuous derivatives at $x=1$ and finite log norms. The correction

$$
 g_0(E)+\min\{h,1/(4E)\}g_1(E)
 \tag{7}
$$

uses only the linear part at all accessible points. For $h^i g_i$ the pressures on the curve are $R^i H_i$ and $(i+1)R^i H_i$, where

$$
 H_i(x)=\mathrm B(i+1,3/2)\int_0^x (x-v)^{i+3/2} g_i(v)\,dv.
$$

Thus we need $H_i=x^{a_i}b_i$, $a_i=6+2i$, $i=0,1$. Put $m_i=i+3$. An exact inverse is

$$
 g_i(E)=\frac2\pi\int_0^E\frac{(x^{a_i} b_i(x))^{(m_i)}}{\sqrt{E-x}}\,dx ,
 \tag{8}
$$

where the derivative is in ordinary $x$. Indeed the convolution of the two powers gives the $m_i$-fold integral with the stated normalization, since $\mathrm B(i+1,3/2)\Gamma(i+5/2)\sqrt\pi=\pi/2$ for both indices. The initial derivatives through order $m_i-1$ vanish by the bounded log derivatives. With $D_x=x\partial_x$, the ordinary derivative in (8) is $x^{a_i-m_i}\prod_{j=0}^{m_i-1}(D_x+a_i-j)b_i$. Hence $g_i$ is continuous, and

$$
 |g_0(E)|\le \frac4\pi\,210\,\|b_0\|_4 E^{7/2},\qquad
 |g_1(E)|\le \frac4\pi\,3024\,\|b_1\|_4 E^{9/2}.
 \tag{9}
$$

The two integer factors are $\prod_{j=0}^{m_i-1}(1+a_i-j)$. The cap in (7) gives a uniform bound on the whole domain in the question, including inaccessible $h$.

## 4. Realizing a periodic trial in one equilibrium

**Lifting lemma.** Take a nonnegative $T$-periodic population $\nu$ with finitely many angular labels in $[0,1]$, each having a $C^5$ log-energy density. Let $P,T_t$ denote its two output densities from (2). If

$$
 \|P-1\|_4,\ \|T_t-1\|_4\le 4/n ,
 \tag{10}
$$

then

$$
 C_*\ \ge\ J(\nu)/(1+512/n).
 \tag{11}
$$

Here $J$ is the functional in (4) on the periodically extended measure. In particular (11) is witnessed along a sequence by one equilibrium for each finite trial.

**Regularizing the angular labels.** Keep $u=0$ with density $a(s)$, zero if absent. Replace the other labels, including $u=1$, by smooth probability densities compactly supported in $(0,1)$ in arbitrarily small neighborhoods of their labels. Write $b(s,u)$ for the resulting nonradial density. This changes either output by less than $1/(4n)$ in log norm of order four. Indeed the derivatives pass to the input densities, and (2) gives continuity in the angular parameter uniformly over a compact log period by dominated convergence. The zero label, and hence $J$, is unchanged.

Choose a smooth probability density $\chi$ supported in $(1/4,1/2)$. Use a smooth cutoff $0\le C(s)\le1$ equal to one below $-N-L$ and zero above $-N$, obtained by rescaling a fixed smooth transition to length $L\ge1$. Its positive-order derivatives through order five are $O(1/L)$ independently of $N$. Take the following nonnegative physical trial, with $s=\log E$:

$$
 f_0=(1-C(s)) f_{\rm iso}
       + E^{5/2} C(s)a(s)\chi(h)
       +4 E^{7/2} C(s)b(s,4Eh).
 \tag{12}
$$

Indeed under $E^{-\alpha}dE\,dh$ the second term has density $Ca\,ds\,\chi(h)dh$, and the third has density $Cb\,ds\,du$. The fixed $h$ interval for the second term ensures it crosses the unit sphere at small $E$ and avoids the center.

**Control of all radii.** We give the estimates for (6) in detail. For a physical component record the pair

$$
 \left(\frac{p}{x^6},\ \frac{t-p}{x^6(1-x^2)}\right).
 \tag{13}
$$

At small $x$ these are the two unnormalized outputs of (5), combined as the first divided by $1-x^2$ and the second minus the first divided by $(1-x^2)^2$. Denote the regularized periodic outputs without cutoff by $\bar P,\bar T$. For the trial (12) the pair (13) is

$$
 (1-C(y),0) + C(y)(\bar P(y),\bar T(y)-\bar P(y)) + o(1)
 \tag{14}
$$

in the log norm of order four. The error can be made arbitrarily small by taking $L$ large and then $N$ large for the fixed regularized trial.

To prove this, first replace any input density $d(s)$ of a limiting convolution by $C(s)d(s)$. Moving $C$ to the output costs $O(1/L)$ through four derivatives, by $|C(y-\tau)-C(y)|\le O(\tau/L)$, the product rule and the finite first moments of (2). This holds also after integrating the smooth angular densities. For the isotropic part the second component of (13) is exactly zero, while the first is the average of $1-C(y+\log z)$ with the $\mathrm{Beta}(9/2,5/2)$ law of $z$. Its logarithmic first moment is finite, so the same estimate applies.

For the nonradial part of (12), make the substitution $u=(1-x^2)v$ at fixed $x$. In the unnormalized pressures $Rp/x^4,Rt/x^4$ the limiting kernels now act on

$$
 (1-x^2) C(s)b(s,(1-x^2)v).
$$

This identity follows directly from $Y/x=1-z-v/(4z)$. At small $x$, through four log derivatives, the difference from using $C(s)b(s,v)$ is $O(x^2)$ uniformly in $v$, by smoothness and compact angular support. The extra factors of (13) also change the result by $O(x^2)$. If $u\ge u_{\min}>0$ on that support then $z\ge u_{\min}/4$ is required for any contribution, both in the physical and limiting calculation. Thus for $x>4e^{-N}/u_{\min}$ the cutoff contributions vanish.

For the fixed-$h$ part write $d=Ca$, $q=h x/(1-x^2)$. At small $x$ the two unnormalized outputs at each $h$, before averaging against $\chi$, are

$$
 \begin{aligned}
 &(1-q)^4\int_0^1 v^{5/2}(1-v)^{1/2}
     d(y+\log(1-q)+\log v)\,dv,\\
 &\frac{q(1-q)^3}{2}\int_0^1 v^{5/2}(1-v)^{-1/2}
     d(y+\log(1-q)+\log v)\,dv .
 \end{aligned}
$$

These use $z=(1-q)v$. Setting $q=0$ recovers the limiting radial output and zero tangential output. The change, also after (13), is $O(x)$ through four derivatives because $d$ has uniformly bounded derivatives through order five. On every interval $x\ge x_0>0$ the physical term is identically zero near one, since $h\ge1/4$ on the support. Elsewhere on that interval integrate first in $h=(1-z)(1-x^2)v/x$. This leaves the bounded smooth factors from $\chi$, its argument and the change of variables, against $z^{5/2}d(y+\log z)$ times integrable powers of $1-v$. Derivatives through order four on this compact $x$ range obey the same bounds, and $z\le e^{-N}/x_0$ on the cutoff support. The resulting bound is $O_{x_0}(e^{-7N/2})$. The limiting cutoff contribution on this range tends to zero by the kernel tails. First making $x_0$ small and then taking $N$ large proves the uniform comparison. This establishes (14), including central regularity.

**Exact repair and positivity.** In (6), $b_1$ is minus the second entry of (13) and $b_0$ equals one minus the first plus $(1-x^2)$ times the second. On the support of $C(y)$, $x^2\le e^{-2N}$. Thus (14) gives

$$
 b_0=C(y)(1-2\bar P+\bar T)+o(1),\qquad
 b_1=C(y)(\bar P-\bar T)+o(1)
$$

in log norm of order four. In multiplying by $C$ the positive-order derivative terms are again $O(1/L)$. Since (10) and angular smoothing give errors at most $4.25/n$, we may choose the cutoff so that $\|b_0\|_4\le15/n$ and $\|b_1\|_4\le10/n$. By (9) the absolute value of (7) is bounded by

$$
 \frac4{\pi n}(210\cdot15+3024\cdot10/4) E^{7/2}
 <\frac{512}{n} f_{\rm iso}.
$$

Add (7) and $(512/n) f_{\rm iso}$ to (12), then divide by $1+512/n$. The resulting $f$ is continuous on the stipulated domain, nonnegative everywhere and has exactly the two pressures at every radius. Section 1 then gives all the moment identities.

For $\delta_j=\exp(-jT)$ and all sufficiently large $j$, the full fixed-$h$ component at $0<E\le\delta_j$ crosses the unit sphere and has $C=1$. Its normalized contribution before division is exactly $J(\nu)$ by periodicity. The nonradial part has angular support away from $u=0$ and is absent from this triangle eventually. The isotropic and corrective contributions are $O(\delta_j)$ after normalization by (9). The limiting value along this sequence proves (11).

## 5. The finite rational linear program

Here are all parameters, including very loose rounding tolerances. Put

$$
 M=10^{12} n^6,\qquad T=100BMn,\qquad H=2BT,\qquad
 m=100 H M n,\qquad B=256 .
$$

Take a one-sided probability density $\rho$ supported on $[-1/n,0]$, given there by

$$
 \rho(v)=12012\,n\,(-nv)^6(1+nv)^6.
$$

It is $C^5$ after extension by zero. Its derivatives through order five are bounded by $M$ since $12012\cdot 2^6\cdot12^5<10^{12}$. Its $T$-periodization $\rho_T$ obeys the same bounds.

The grid of log positions is $G=\{j/m:0\le j<mT\}$, with arithmetic modulo $T$. The angular grid is $U=\{j/m^2:0\le j\le m^2\}$. Use a variable $q_{s,u}\ge0$ for every $(s,u)\in G\times U$, with $\sum q_{s,u}\le H$. The associated periodic trial has log density $\sum_{s\in G}q_{s,u}\rho_T(v-s)$ for each label $u$.

For $y\in G$, $i=P,T$ and $0\le k\le4$, use the coefficients

$$
 F_{i,k}(y,s,u)=
 \int_0^\pi w_i(u,\theta)\rho_T^{(k)}(y-s+\log z)\,d\theta ,
 \qquad
 j(s,u)=\frac{\mathbf1_{\{u=0\}}}{A(1-e^{-\alpha T})}
      \int_{-T}^0 e^{\alpha v}\rho_T(v-s)\,dv .
 \tag{15}
$$

At $z=0$ use the continuous value zero for the integrand. Choose rational approximations $\widehat F,\widehat j$ to each coefficient with individual absolute error at most $1/(4nH)$. Define $R_n$ by the following rational maximization, in addition to the variable constraints above:

$$
 \begin{aligned}
 &\text{maximize } \sum_{s,u}\widehat j(s,u)q_{s,u},\\
 &\left|\sum_{s,u}\widehat F_{i,k}(y,s,u)q_{s,u}
            -\mathbf1_{\{k=0\}}\right|\le 2/n
 \quad(y\in G,\ i=P,T,\ 0\le k\le4).
 \end{aligned}
 \tag{16}
$$

Any choices within the rounding tolerances work. The objective with exact coefficients is $J$ of this periodic trial, by summing a geometric series.

**Effective coefficients.** For clarity, (15) needs only elementary computable real arithmetic. In $F$ substitute $\theta=\pi v$, $0\le v\le1$. With the factor $\pi$ included the integrand is Lipschitz with bound $100M$: the derivative of $z^2\rho_T^{(k)}(a+\log z)$ in $z>0$ is bounded by $3M z$, and the continuous value at zero preserves the estimate. The integrand in the objective before its prefactor has Lipschitz bound $5M$. A uniform midpoint rule on an interval of length $\ell$ with $D$ subintervals has error at most the Lipschitz bound times $\ell^2/(2D)$. Choose $D$ to make this less than one quarter of the coefficient tolerance (the objective prefactor is below one). Use interval evaluation at the midpoints and for the prefactor, refining to the remaining tolerance. For interior angular midpoints $z>0$. At periodic piece boundaries one can sum the finitely many potentially intersecting translates and evaluate the truncated polynomial or use the Lipschitz estimate. The elementary functions can, for example, be enclosed by series after range reduction. Thus even boundary coincidences need no equality oracle. The finite rational problem can be solved exactly, for example by enumerating vertices. Nonemptiness follows in Section 6.

**Lower bound.** For any feasible point, the difference between exact and rounded sums is at most $1/(4n)$. The exact outputs and their derivatives through order four are Lipschitz in $y$ with bound $4MH$, by (2) and the fifth derivative bound. Their errors over the whole period are at most $2/n+1/(4n)+4MH/m<4/n$. Apply Section 4 at an optimum to prove the lower bound in (1).

## 6. Capturing all physical tails in the program

Let $\lambda$ obey (3), in particular a limit obtained in Section 2. For an integer $l$ write $\lambda_l$ for $\lambda$ translated by $lT$ in log energy. Form the periodic measure

$$
 \Lambda=\sum_{l\in\mathbb Z} h_l(s)\lambda_l,\qquad
 h_l(s)=\left(1-\frac{|s-lT|}{T}\right)_+ .
$$

The weights sum to one, and the mass in a half-open period is $\int h_0(s)\,d\lambda\le 2BT=H$. Convolve $\Lambda$ in log energy with $\rho$. We bound its output errors before rounding onto the grid.

For each of the two kernels and orders $0\le k\le4$, the error at log radius $y$ is exactly

$$
 \sum_l\int [h_l(s)-h_l(y)]\,
 \rho^{(k)}(y-s-\tau)\,K_i(u,d\tau)\,\lambda_l(ds,du).
 \tag{17}
$$

Indeed replacing all weights by $h_l(y)$ gives the required constant or zero since every $\lambda_l$ satisfies both equations. The derivatives in (17) act on the smoothing density only. The term with $y<s\le y+1$ costs at most $24 BM/T$, since there are at most six relevant indices $l$ over such a strip, $|h_l(s)-h_l(y)|\le1/T$, and the kernel mass is at most four. For $d=0,1,\ldots$ on $y-d-1<s\le y-d$ there are again at most six indices (those active on the strip or at $y$), the weight difference is at most $(d+1)/T$, and $\tau\ge d$ is necessary. There are no contributions from $s>y+1$. Consequently the absolute error is at most

$$
 \frac{24 BM}{T}\left(1+\sum_{d=0}^\infty (d+1)e^{-2d}\right)
 < \frac{100 BM}{T}=\frac1n.
 \tag{18}
$$

Now project $\Lambda$ to grid points by rounding $s$ down to multiples of $1/m$ and $u$ down to multiples of $1/m^2$, periodically in $s$, **before** smoothing. The resulting masses in one period are admissible variables. The change in any coefficient $F$ of the periodic convolution is at most $10M/m$. Indeed $|\Delta z|\le1/(2m)$, and the bound $3M z$ from Section 5 controls the shift through $z=0$. The remaining prefactors in (2) are bounded by $1/4$ with $u$-Lipschitz constant at most $1/4$, and the shift in $s$ costs at most $4M/m$ after integration. Hence the new output error, including coefficient rounding, is bounded by

$$
 1/n+10MH/m+1/(4n)<2/n .
$$

This proves feasibility. In particular one may take the limit measure of the isotropic model to see that there is always a feasible point.

For the objective retain only the $l=0$ contribution of $\Lambda$ from $s\le0$, $u=0$. The hat weight costs at most

$$
 \frac{1}{AT}\int_{s\le0}|s|e^{\alpha s}\,d\lambda
 \le \frac{B}{AT}\sum_{d=0}^{\infty}(d+1)e^{-\alpha d}
 <\frac{2B}{T}.
$$

These angular labels stay zero. Rounding the log position down and convolving with the one-sided density move their log positions only to the left by at most $1/m+1/n$. In the full periodic extension these contributions are all still counted, including mass originally at zero. The exponential weight retains a factor at least $e^{-\alpha(1/m+1/n)}\ge 1-7/n$. All other contributions to the exact objective are nonnegative. Therefore

$$
 R_n+\frac1n\ \ge\
 (1-7/n)\left(J(\lambda)-\frac{2B}{T}\right).
$$

Apply (4) and take the supremum to obtain the upper bound in (1).

## 7. Stopping criterion

Since $C_*<16$, the lower bound implies $R_n\le16(1+512/n)+1/n$. The difference of the two unclipped bounds in (1) is increasing in $R_n$. Substitution gives width at most

$$
 \frac{16(512+7)+2}{n(1-7/n)}+\frac{512}{T}
 \ <\ \frac{20000}{n}.
$$

Given a positive rational tolerance $\epsilon$, take $n\ge\max(16,\lceil20000/\epsilon\rceil)$, compute (16) with its stated coefficient accuracy and return (1). The proof neither assumes a power-law coefficient for the original equilibrium nor exchanges the supremum with the shrinking-window limit. Each lower certificate comes from a fixed continuous equilibrium at the chosen finite precision.

## 8. A small explicit trial with $C_*>1.0030185$

An application of the lifting lemma avoids the large grids. Write $p_u(\omega),t_u(\omega)$ for the integrals of $e^{-i\omega\tau}$ against (2). In particular

$$
 p_0(\omega)=\mathrm B(7/2+i\omega,3/2),\qquad
 t_1(\omega)=\frac{\pi}{32}2^{-i\omega},\qquad
 t_0(\omega)=p_1(\omega)=0.
$$

Take $d=1/7$, $u=1-d^2=48/49$, $b=13/2$, $\omega=10$. Use log-energy densities of the form $c+\Re(D e^{i\omega s})$ at three labels. The constants and complex amplitudes are

$$
\begin{array}{c|cc}
 \text{label} & c & D\\ \hline
 u & b & b\\
 0 & (1-b p_u(0))/p_0(0) & -b\, p_u(\omega)/p_0(\omega)\\
 1 & (1-b t_u(0))/t_1(0) & -b\, t_u(\omega)/t_1(\omega)
\end{array}
$$

Both outputs are identically one by cancellation of the oscillatory parts. Put $r=p_0(0)|p_u(\omega)/p_0(\omega)|$. Nonnegativity of all three densities follows from

$$
 b(p_u(0)+r)<0.062,\qquad
 b(t_u(0)+|t_u(\omega)|)<0.994 .
$$

Translate all three densities by a common phase maximizing $J$. Since $\alpha A p_0(0)=1$, its value is

$$
 1+b\left(\frac{\alpha r}{\sqrt{\alpha^2+\omega^2}}-p_u(0)\right)
 \in (1.0030185542,1.0030185543).
$$

The lemma holds for every $n$ with this same limiting trial, hence $C_*$ is at least this value. The conclusion $C_*>1.0030185$ also follows for a sufficiently large fixed $n$ and its one physical equilibrium.

### Rational certificate

The accompanying [checker](check.py) bounds these quantities as follows. For the middle label expand $(1+d\cos\theta)^{2+i\omega}$ through degree 31 in $d\cos\theta$. The coefficient including $d^k$ has successive absolute ratio $d\sqrt{(2-k)^2+\omega^2}/(k+1)\le1/7$ for $k\ge32$. Bound the remainder by $7/6$ times the sum of the absolute real and imaginary parts of the first omitted coefficient. The angular means of $\cos^k\theta$ are zero for odd $k$ and $\binom{k}{k/2}/2^k$ otherwise. For the radial output subtract the mean at $k+2$ to account for $\sin^2\theta$. The common phase $2^{-i\omega}$ drops out of the absolute values. The multipliers of these angular means are $\pi d^2/16$ and $\pi u/32$ respectively.

By the [gamma modulus identities](https://dlmf.nist.gov/5.4#E3) and [recurrence](https://dlmf.nist.gov/5.5#E1),

$$
 |p_0(\omega)|^2=
 \frac{\pi\tanh(\pi\omega)}{4\omega}
 \frac{\prod_{j=0}^2(\omega^2+(j+1/2)^2)}
      {\prod_{j=1}^4(\omega^2+j^2)} .
$$

Here $1-2/2^{60}<\tanh(10\pi)<1$. The checker uses Machin's formula for $\pi$ with adjacent alternating sums and integer square roots with outward rounding. The [saved output](check-output.txt) also reports checks of the inverse on powers and of constants in the approximation estimates. No numerical optimization is needed to verify this example.
