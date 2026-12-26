# Counting fitted waiting times in a Maxwell spectrum

**Yohtaro Soga** (Independent researcher)

## Result

For [PC-90995, proposal #8955](https://github.com/OpenRSI-Foundation/physics-commons/issues/8955), write $m=\min_i p_i$. I obtain the following **partial result** for the stated logarithmic-time fit, with $a=1/5$.

**Theorem.** Suppose
$$
 \min_{1\le i<n}\frac{\lambda_{i+1}}{\lambda_i}
 \ \ge\ 10^{21}m^{-12}.                                      \tag{1}
$$
Then for every true wait $w_*>0$ there are at most $n-1$ local maxima and at most $n$ strict local minima on the open trial axis. The conclusion on maxima also holds for the squared distance to any fixed vector of cumulative weights in $[0,1]^{n-1}$, provided the distance function is nonconstant.

The power and constant in (1) are deliberately conservative. This applies to arbitrary positive weights and independently chosen gaps satisfying (1). Even the target can vary with the spectrum. No assertion is made here for all intermediate rate spacings.

Two further results apply outside (1). For every fixed trial wait, at most one different target wait makes the trial stationary. This gives a description of false minima by level crossings. Here a false minimum is one at a trial different from the target. It has strictly positive error by Section 2 of Zhang and Cui’s supporting note. In the other direction, a sign-variation test bounds stationary points for a fixed target. An exact interval calculation with this test proves at most three minima for every target in five materials with three through seven modes, including the proposers' three-mode example.

Zhang and Cui's [supporting note](https://github.com/DelicateNorman/peakless-fit/blob/ffe00fdcf80f7bbbaabb76045141819f18651ca3/proof.md), Sections 3–7, supplies the metric, a general pair-sum bound and a family with exactly $n$ minima. Their family eventually satisfies (1) for each $n$, so the present bound in this regime is sharp. Their counting argument in the gaps uses strict opposite signs of the two partial derivatives at a limiting vertex. For general weights and targets either derivative can vanish. Below I control the number of maxima through a convexity inequality valid even in this degenerate case.

## A derivative with a positive diagonal

Let $s_i=e^{-\lambda_i w}$, and also allow the coordinates of $s$ to vary independently in the unit cube. Define
$$
 (c_i)_j=\mathbf 1_{i\le j}\quad(1\le j<n),\qquad
 D=a+\sum_i p_i s_i,\quad N=\sum_i p_i(a+s_i)c_i,\quad b=N/D .
$$
With $Y=b(s(w_*))$, the objective divided by $L=\log(\lambda_n/\lambda_1)$ is $f=\|b-Y\|^2$. The inner product uses the matrix
$$
 T_{ij}=\frac1L\log
 \frac{(\lambda_i+\lambda_{j+1})(\lambda_{i+1}+\lambda_j)}
 {(\lambda_i+\lambda_j)(\lambda_{i+1}+\lambda_{j+1})}.
$$
Indeed the trace difference is $\sum_j(b_j-Y_j)(e^{-\lambda_j t}-e^{-\lambda_{j+1}t})$, and integrating the product of the two exponential differences gives the displayed logarithm.
The differences are linearly independent by independence of distinct exponentials. Thus $T$ is positive definite for every admissible spacing.

The entries are positive and their sum is at most one by telescoping. Consequently $|\langle x,y\rangle|\le\|x\|_\infty\|y\|_\infty$. Write $L_j=\log(\lambda_{j+1}/\lambda_j)$. We have $LT_{jj}\ge L_j-\log4$, and the entries strictly to either side of the diagonal in a row of $LT$ sum to at most $\log 2$ on each side, also by telescoping. Since $L_j\ge8\log 2$, the inequality $2|x_i x_j|\le x_i^2+x_j^2$ gives
$$
 \|x\|^2\ge\frac{1}{2L}\sum_j L_j x_j^2 .
$$

Define the linear function of a direction $h$
$$
 H(s;h)=\frac{D^2}{2}\,df(s)[h]
       =\left\langle b-Y,\sum_i h_i p_i(Dc_i-N)\right\rangle ,
 \qquad H_i=H(s;e_i).
$$
The factor $Dc_i-N$ is independent of $s_i$. Differentiating therefore gives the crucial identity
$$
 \partial_i H_i=p_i^2\|c_i-b\|^2\ge m^4/72=:d .                \tag{2}
$$
In fact $b_j$ and $1-b_j$ are each at least $am/(1+a)=m/6$. Equation (2) is uniform over the entire cube.

We use the following bounds in the supremum norm, for $\|h\|_\infty\le1$, with derivatives in $s$ evaluated on directions of norm at most one:
$$
 \big(|H|,\ \|H_s\|,\ \|H_{ss}\|,\ \|H_{sss}\|\big)
 \ \le\ (2,14,160,2400).                                     \tag{3}
$$
The vector in the second slot of the inner product has norm at most $6/5$ and first derivative at most one, with higher derivatives zero. Differentiating $N/D$ gives $\|b^{(k)}\|_\infty\le 2 k! 5^k$ for $k=1,2,3$, using $N_j\le D$ and $D\ge1/5$. Apply the product rule with $\|b-Y\|_\infty\le1$.

## Transitions contain no maxima

Set $\delta=m^4/10^7$, $\epsilon=\delta^3$, $Z=\log(1/\delta)$. Then adjacent slower-to-faster ratios are at most $\epsilon$, and $\delta\le10^{-7}$. Around mode $i$ take
$$
 z=\lambda_i w\in[\delta,Z].
$$
Extend the fastest window down to zero and the slowest up to infinity, omitting the two problem endpoints. The windows are disjoint since $\epsilon Z<\delta$. In this section put $\eta_j=\lambda_j/\lambda_i$, $v=e^{-z}$, $\gamma_j=\eta_j e^{-(\eta_j-1)z}$. Primes are in $z$. Then
$$
 s'=-v\gamma,\qquad F=\frac{D^2}{2v}f'=-H(s;\gamma).
$$
For slower modes, $|\gamma_j|,|\gamma'_j|\le\epsilon/v\le\delta^2$. For faster ones we use
$$
 \eta^4 e^{-(\eta-2)z}\le \delta^2
 \quad(\eta\ge\delta^{-3},\ z\ge\delta).                       \tag{4}
$$
Indeed $\eta-2\ge\eta/2$ and $e^x\ge x^8/8!$ give the upper bound $8!\,2^8\delta^4\le\delta^2$. Hence $\|\gamma-e_i\|_\infty,\|\gamma'\|_\infty\le\delta^2 v$ for the faster components, sufficient even in the final infinite window. For the slower components $\delta^2\le\delta v$ whenever they are present. Using (2)–(3),
$$
 F'\ge v(d-28\delta^2-2\delta)>0 .
$$
This follows by replacing both occurrences of $\gamma$ in $vH_s(s;\gamma)[\gamma]$ by $e_i$, then bounding $H(s;\gamma')$. Thus any critical point in a window, including its finite edges, is a strict minimum.

## Each intervening gap contains at most one maximum

Take the gap between the windows of modes $k+1$ and $k$. Now set
$$
 z=\lambda_{k+1}w,\quad \eta_i=\lambda_i/\lambda_{k+1},\quad
 r=\eta_k,\quad \alpha=e^{-rz},\quad v=e^{-z},\quad c=1-r .
$$
Here $z\ge Z$, $rz\le\delta$, $v\le\delta$, $r\le\epsilon$, and $\alpha,c\ge1-\delta$. Separate the two groups of velocities by putting
$$
 u_i=\mathbf 1_{i\le k}\frac{\eta_i}{r}e^{(r-\eta_i)z},
 \qquad h_i=\mathbf 1_{i>k}\eta_i e^{-(\eta_i-1)z}.
$$
Then $s'=-r\alpha u-vh$. Define
$$
 A=-H(s;u),\quad B=H(s;h),\quad q=\frac{v}{r\alpha},
 \qquad F=\frac{D^2}{2r\alpha} f'=A-q B .
$$
Since $q'=-cq$, the following rescaled derivative has a particularly simple second derivative:
$$
 J=\frac{F'}{cq}=B-\frac{B'}c+\frac{A'}{cq},\qquad
 J''= B''-\frac{B'''}c+
 \frac{A'''+2cA''+c^2 A'}{cq}.                               \tag{5}
$$
I show $J''>0$. Although the mixed partials of the distance may have either sign, the leading terms of (5) use only the positive diagonal in (2).

### Uniform derivative estimates

Write $\rho=\max(r,v)\le\delta$ and, for $\ell=1,2,3$, set
$$
 t_\ell=(-r)^\ell\alpha e_k+(-1)^\ell v e_{k+1}.
$$
We have
$$
 \|s^{(\ell)}\|_\infty\le\rho,\qquad
 \|s^{(\ell)}-t_\ell\|_\infty\le\delta\rho.
$$
Moreover, for either $(g,i)=(u,k)$ or $(h,k+1)$,
$$
 \|g\|_\infty=1,\qquad \|g-e_i\|_\infty\le\delta,\qquad
 \|g^{(\ell)}\|_\infty\le\delta\rho .
$$
Indeed the extra slow modes have $\eta_j\le r\epsilon$ and $u_j\le 2\epsilon$, with each differentiation of $u_j$ costing at most $r$. The extra fast modes obey (4), which bounds their derivatives of $h_j$ through order three by $\delta^2 v$ and those of $s_j$ by $\delta^2 v^2$.

It follows that
$$
 \left|\frac{d^\ell}{dz^\ell} H(s;g)-
       \partial_s H_i[t_\ell]\right|\le 1000\delta\rho
       \qquad(\ell=1,2,3).                                    \tag{6}
$$
Here $\partial_s H_i[t]$ denotes the differential in direction $t$. To check (6), replacing $g$ and $s^{(\ell)}$ in the first-order term costs at most $28\delta\rho$. The remaining pure chain-rule terms are bounded by $480\rho^2+2400\rho^3$. Terms differentiating $g$ cost at most
$\delta\rho[2+3(14\rho+160\rho^2)+3\cdot14\rho]$ by (3). These bounds also cover orders one and two.

### The positive terms

Substitute (6) into (5). The two diagonal terms are
$$
 (1+1/c)v\,\partial_{k+1}H_{k+1}
 \quad+\quad
 \frac{r^2\alpha^2(c-r)^2}{cv}\,\partial_k H_k .              \tag{7}
$$
For the first term of (5), $B''-B'''/c$, the remaining slow contribution is $r^2\alpha(1+r/c)\partial_k H_{k+1}$. For the last term of (5) the remaining fast contribution is
$v(1-c)^2\partial_{k+1}H_k/(cq)$. This cancellation uses the square $(1-c)^2=r^2$ and is useful even when a projection falls at a segment endpoint.

Put $S=v+r^2/v$. We have $\rho\le S$ and $(r/v)\rho\le S$. By (3) the two mixed contributions together are at most $42r^2+28r^3\le70\delta S$ in absolute value. The errors from (6) are bounded by
$$
 1000\delta\rho \left(1+1/c+\frac{(1+c)^2}{cq}\right)
 \ \le\ 11000\delta S .
$$
The terms in (7) sum to at least $d S/2$ since $\alpha,c\ge1-\delta$ and $r\le\delta$. Therefore
$$
 J''\ge (d/2-11070\delta)S>0.
$$

### Counting

The negative set of the strictly convex function $J$ is an interval, possibly empty. Since $cq>0$, this is also the negative set of $F'$. Two distinct strict maxima of $f$ in the gap would require $F$ to cross from positive to negative twice. The mean value theorem would give three ordered points with signs $-,+,-$ for $F'$, a contradiction. This reasoning allows degenerate extrema.

The fit is analytic and nonconstant. For example, at every positive wait the normalized trace exceeds the single-step baseline for every positive readout time by the strict positive covariance of two decreasing exponentials of the random rate, whereas the zero-wait trace equals that baseline. Thus all local maxima are strict and there are at most $n-1$, one per gap. Between any two strict minima there is a local maximum. This proves the theorem.

## Exchanging the roles of the trial and the target

There is a way to reduce the counting question to horizontal crossings on a collection of analytic curves. This section uses no separation condition and works for any $a>0$. Let $c_0=\sum_i p_i c_i$, and write
$$
 P_i(w)=p_i(a+e^{-\lambda_i w})/D(w),\qquad X(w)=b(w)-c_0.
$$
Each $X_j$ is positive inside and tends to zero at both ends. Indeed $D X_j$ is the sum of $p_i p_k(e^{-\lambda_i w}-e^{-\lambda_k w})$ over $i\le j<k$. Put
$$
 \Phi(w,y)=\langle X'(w),X(w)-X(y)\rangle,\qquad
 A(w)=\langle X'(w),X(w)\rangle .
$$
Here $y$ denotes the true wait, so $\Phi$ is half the trial derivative of the scaled objective and $\Phi(w,0)=\Phi(w,\infty)=A(w)$.

**Second-target theorem.** Fix $0<w<\infty$. The root $y=w$ of $\Phi(w,\cdot)$ is simple. If $A(w)=0$ there is no other positive target. Otherwise there is exactly one more, denoted by $\tau(w)$, with
$$
 \operatorname{sgn}(\tau(w)-w)=\operatorname{sgn} A(w),
 \qquad \Phi_y(w,\tau(w))>0 .
$$
The function $\tau$ is analytic where defined. For fixed $y$, each downward crossing of the level $y$ by $\tau(w)$ gives a false strict minimum, and these account for all false strict minima. Upward crossings give precisely the local maxima. The criterion includes crossings with horizontal tangent.

**Proof.** For fixed $w$ define $H(x)=x/(1+a e^{wx})$ and $\overline H=\sum_i P_i(w) H(\lambda_i)$. Then
$$
 P_i'=P_i(\overline H-H(\lambda_i)).
$$
The numerator of $H'$ is $1+a e^{wx}(1-wx)$, strictly decreasing from $1+a$ to $-\infty$. Hence the $P_i'$ are not all zero since $n\ge3$. Their signs in increasing rate order follow a subsequence of positive, negative, positive blocks. Their sum vanishes. Their partial sums $X'_j$ are therefore nonzero as a vector and change sign at most once, from positive to negative. The middle block decreases the sums, and the last block can only increase them up to zero.

The same order holds for $g=T X'(w)$. To see this, put $h_i(t)=t\int_{\lambda_i}^{\lambda_{i+1}} e^{-ut}\,du$. For $i<j$ and $0<s<t$ one has $h_i(s)h_j(t)-h_i(t)h_j(s)<0$, by integrating over the two ordered rate intervals. Since $LT$ is the Gram matrix of the $h_i$ with measure $dt/t$, each two-by-two minor in increasing rows and columns is strictly positive. Indeed its determinant, multiplied by $L^2$, is the integral over $s<t$ of the product of the row and column determinants with measure $ds\,dt/(st)$, by expansion and symmetry. Thus $T_{ki}/T_{ri}$ increases in $i$ for $r<k$. If $g_r\le0$, multiplying its summands by these ratios gives $g_k\le0$ by comparison with a single ratio between the two sign blocks. Inputs of one sign are immediate.

Set $B_i=\sum_{j=i}^{n-1}g_j$ including $B_n=0$, $C=\sum_i P_i(w) B_i$ and $\xi_i=C-B_i$. Then
$$
 \xi_{i+1}-\xi_i=g_i,\qquad \sum_i p_i \xi_i=A(w),\qquad
 D(y)\Phi(w,y)=aA(w)+\sum_i p_i \xi_i e^{-\lambda_i y}.
$$
The sequence $\xi_i$ first increases and then decreases, allowing either block to be empty. There are at most two coefficient sign changes, or at most three after adjoining the constant term.

For real increasing powers, a sum $\sum_j b_j x^{\mu_j}$ has at most the coefficient sign changes in positive roots counted with multiplicity. Delete zeros and divide by the lowest power. Differentiation keeps the signs of the remaining coefficients. Rolle's theorem costs at most one root. If the first two coefficients have the same sign, the function starts by moving away from zero, so there is an extra derivative root before the first root, when one exists. Induction proves the assertion. With $x=e^{-y}$ it bounds roots on the entire real $y$ axis.

Since $\Phi_y(w,w)=-\|X'(w)\|^2<0$, the diagonal root is simple. For $A\ne0$ the equal endpoint signs give an even positive-root multiplicity, at most three and hence exactly two. The other root crosses upward and lies on the stated side of $w$. For $A=0$ the bound drops to two, exhausted by $y=0$ and $y=w$. Analyticity of the other root follows by the implicit function theorem. Near it the sign of $\Phi(w,y)$ equals the sign of $y-\tau(w)$, proving the crossing criterion.

### Ends of the branches

Write $U=X'(0)$ and $V_j=p_1(1-\sum_{i\le j}p_i)/a$, both strictly positive entrywise by the formula for $DX_j$. Expansion gives $X(z)=zU+O(z^2)$ at zero and $X(z)=V e^{-\lambda_1 z}+o(e^{-\lambda_1 z})$ at infinity, with the corresponding derivative expansions. So $A$ is positive near zero and negative sufficiently late, with only finitely many positive zeros by analyticity.

At any finite positive zero $b_*$ of $A$, $\Phi(b_*,y)$ is positive for $0<y<b_*$ and negative for $y>b_*$. The root at zero is simple with $\Phi_y(b_*,0)>0$. Here $\xi_1\ne0$, since starting at zero in a sequence first increasing then decreasing would allow at most one sign change after deletion of zeros, contradicting the two distinct roots. Thus the leading coefficient at infinity is nonzero and negative, giving $\langle X'(b_*),V\rangle>0$.

As $w\to b_*$, the second target tends to zero on the $A<0$ side and to infinity on the $A>0$ side. A finite interior limit point would have to be $b_*$, excluded by local uniqueness of the diagonal root. Substitution in $\Phi=0$ yields
$$
 \tau(w)\sim \frac{-A(w)}{\Phi_y(b_*,0)}\quad(A<0),\qquad
 e^{-\lambda_1\tau(w)}\sim\frac{A(w)}{\langle X'(b_*),V\rangle}\quad(A>0).
$$
At the two external ends we likewise get
$$
 e^{-\lambda_1\tau(w)}\sim \frac{\|U\|^2}{\langle U,V\rangle}w
 \quad(w\downarrow0),\qquad
 \tau(w)\sim\frac{\|V\|^2}{\langle U,V\rangle}e^{-\lambda_1w}
 \quad(w\to\infty).
$$
For the first limit $\tau$ must tend to infinity since $\langle U,X(y)\rangle>0$ in the interior and $\Phi_y(w,y)<0$ when both arguments are sufficiently small. For the second divide the equation by $-\lambda_1 e^{-\lambda_1 w}$, use $\langle V,X(y)\rangle>0$ inside and $\Phi_y(w,y)<0$ when both arguments are sufficiently large.

Consequently on any component of $A>0$ the second target tends to infinity at both ends. On any component of $A<0$ it tends to zero at both ends. At each finite positive level, the numbers of upward and downward crossings balance within each component. This leaves the number of turns within a component uncontrolled in general.

## A finite certificate for all targets of a given material

The remaining problem is horizontal crossing count at a fixed level. One can bound this directly in the trial variable, keeping the target as a parameter. This gives a separate test covering some intermediate spacings outside (1).

Adjoin $\lambda_0=0$, and use $\pi_0=a$, $\pi_i=p_i$ for $i>0$. Start with all ordered pairs $i,j$ and weights $\omega_{ij}=\pi_i\pi_j$. Let $\sigma_{ij}=\lambda_i+\lambda_j$ and $Q_{ij}=\langle c_i-Y,c_j-Y\rangle$, where $c_0$ is the baseline as above. At step $k$ form the ratio
$$
 R_k(w)=\frac{\sum_{ij}\omega_{ij}Q_{ij}e^{-\sigma_{ij}w}}
                    {\sum_{ij}\omega_{ij}e^{-\sigma_{ij}w}}
        =\frac{U_k(w)}{V_k(w)},\qquad r_k=R_k(0).
$$
Initially $R_0=f$. Let $t_k$ be the largest remaining pair sum. Replace all weights by $(t_k-\sigma_{ij})\omega_{ij}$ and drop zero weights. Stop when the ratio is constant from a single remaining sum. With $s$ distinct sums there are $s$ values $r_0,\ldots,r_{s-1}$.

**Variation test.** The number of positive zeros of $f'$ counted with multiplicity is at most the sign changes of
$$
 r_1-r_0,\ r_2-r_1,\ \ldots,\ r_{s-1}-r_{s-2},                 \tag{8}
$$
after zeros are deleted. Compared with the $s-2$ estimate in Zhang and Cui, Section 4, this uses the signs at the zero-wait boundary.

Indeed $V_{k+1}=(\partial_w+t_k)V_k$ and similarly for $U_k$. Hence
$$
 R_k'=\frac{V_{k+1}}{V_k}(R_{k+1}-R_k),\qquad
 W_k=e^{t_kw}V_k(R_{k+1}-R_k),\qquad
 W_k'=e^{t_kw}V_k R_{k+1}' .
$$
Each $W_k$ has the sign and zeros of $R_k'$, and $W_k'$ is a positive factor times $W_{k+1}$ until the last step. The last $W_{s-2}$ is a nonzero constant for our targets. In fact its sign is that of $Q_{00}-Q_{01}=\langle c_1-c_0,Y-c_0\rangle>0$, since the two smallest sums are zero and $\lambda_1$. The first sign is negative by $f'(0)=-2\langle U,X(y)\rangle<0$.

Apply Rolle's theorem inductively. When $W_k$ and $W_{k+1}$ have the same initial sign at $0^+$, $W_k$ starts by moving away from zero, so reaching a first zero requires an extra derivative zero. Only a sign change can cost a root. At a vanishing boundary value $W_k(0)$ the initial sign copies that of $W_{k+1}$ by integration, so deleting zeros gives the same count. This proves (8).

### Verification over the full target axis

For integer rates set $x=e^{-y}\in(0,1)$. Multiplying each difference in (8) by $D(y)$ gives a polynomial in $x$ supported on $0,\lambda_1,\ldots,\lambda_n$. Indeed $\|Y\|^2$ cancels, and $D(y)Y=\sum_{\ell=0}^n\pi_\ell x^{\lambda_\ell} c_\ell$. In particular the coefficient at $\lambda_\ell$ is $\pi_\ell$ times the difference between two successive weighted averages of
$$
 \langle c_i,c_j\rangle-\langle c_i,c_\ell\rangle-\langle c_j,c_\ell\rangle .
$$
Equivalently compute with unscaled modal coordinates, replacing $c_i$ by the $i$th unit mass for $i>0$ and $c_0$ by $p$, with kernel $-\log(\lambda_i+\lambda_j)$ on positive modes. The full residual has mass zero, so integrating exponential differences gives the same squared norm up to the common factor $L$. The removed target norm cancels exactly in this representation too.

The accompanying `check.py` uses rational bounds for all logs. For $1\le u\le2$ it sums $2\sum_{j=1,3,\ldots,79}z^j/j$, $z=(u-1)/(u+1)$, adding at most $2z^{81}/[81(1-z^2)]$ for the tail. Larger arguments are reduced by powers of two. Log bounds and polynomial coefficients are rounded outwards on a mesh of $10^{-32}$. Each closed dyadic box in $[0,1]$ bounds each power by its endpoint values. The first and last signs are fixed analytically on the open axis. For every unresolved intermediate sign both choices are allowed, tracking the largest variation ending in each sign. Deleting a zero cannot increase this upper bound. Boxes are bisected until the bound is at most five. The checks require no root sampling.

| Rates | Strengths before normalization | Distinct sums | Terminal boxes | Maximum depth |
|---|---|---:|---:|---:|
| 1, 14, 100 | 2, 69, 129 | 10 | 7 | 6 |
| 1, 14, 100, 400 | 2, 69, 129, 23 | 15 | 11 | 8 |
| 1, 3, 9, 27, 81 | equal | 21 | 17 | 6 |
| 1, 4, 16, 64, 256, 1024 | 4, 3, 7, 1, 4, 2 | 28 | 25 | 8 |
| 1, 3, 9, 27, 81, 243, 729 | equal | 36 | 24 | 9 |

Thus each material has at most **three** strict minima for every finite positive target wait. The first row is the material in Zhang and Cui, Sections 8–9. They established exactly three minima for $y=\log(300/299)$, which makes the all-target upper bound sharp for that material. This proof does not establish a general limit of $2n-1$ changes in (8).

## Scope

For fixed positive weights, any family with all consecutive rate ratios tending to infinity eventually obeys the conjectured count. The logarithmic gaps need not tend to infinity at comparable speeds. The proof also permits changing weights subject to (1). The all-target certificates cover five additional materials, and the second-target characterization is unrestricted. The original universal bound remains open in this work.
