# A sharp asymptotic constant for inclination from one broadened line

## 1. Result and method

The answer to [PC-91080](https://github.com/OpenRSI-Foundation/physics-commons/issues/9574) is **yes**. For the specified stellar model, with $L=\log(1/\delta)$,
$$
 \lim_{\delta\downarrow0}\frac{L}{\log L}\,\omega(\delta)=K,\qquad 0<K<\infty .
$$
Section 3 gives a variational formula for $K$. No numerical optimization of it is needed.

Zhang and Cui's [pinned research note](https://github.com/DelicateNorman/stellar-inclination-precision/blob/de80c6669bd2a8a5727fef21253aec6b8f26f20f/proof.tex) (ZC) gives the two-sided order of the modulus. We use their Abel transform, endpoint identities, moment estimates, two-width tests and nonlinear inversion framework. In particular, Section 2 below recalls the forward calculation of ZC §§3–4 and uses the differentiated integral in ZC §§9–10. The point of the additional calculation is to retain the **operator** on the curvature, since a bound on its norm alone loses sharpness.

The relevant polynomial degree is $N\sim L/\log L$. In the coordinate $t=1-v^2$ at the line edge the scale is $N^{-2}$. On this scale vanishing polynomial moments give a Fourier gap. The converse requires recovering two admissible stars from a limiting function with that gap. We localize by a slowly varying multiplier, correct the small residual moments exactly and realize both profiles by solving the nonlinear equations within a prescribed tolerance of their predicted curvatures.

## 2. Uniform curvature expansion at the edge

Use
$$
 a=q'(0),\quad c=\sqrt{1-m},\quad \kappa=m/c^2,\quad W=m+c^2a,\quad
 A=\sqrt{aW},\quad D=\tfrac23\sqrt a\,W .
$$
The curvature bounds and endpoints imply $0.7\le a\le0.8$, $0.7\le q'\le1.3$. Define
$$
 B(t)=\frac1\pi\int_0^t\frac{P(\sqrt{1-x})}{\sqrt{t-x}}\,dx,\quad
 H(s)=\frac{(1-s)q(s)}{1-q(s)},\quad
 F(w)=\frac2\pi\left(\sqrt{(w-1)_+}-\arctan\sqrt{(w-1)_+}\right).
$$
The exact forward equation is
$$
\begin{aligned}
 B&=g_m(q)+N_{0,m}(q)+N_{1,m}(q),\qquad
 g_m(y)=cy+\tfrac23 c^2y^{3/2},\\
 N_{0,m}(q)(t)&=c\int_0^t q'(s)F(\kappa(t-s)/H(s))\,ds,\\
 N_{1,m}(q)(t)&=\tfrac m2\int_0^t q'(s)\frac{\sqrt{q(s)}}{H(s)}(t-s)\,ds .
\end{aligned} \tag{1}
$$
Indeed at fixed $s,x$ the four branches have direction cosines $\pm c\sqrt q\pm\sqrt{m(1-q)(x-s)/(1-s)}$ and surface Jacobian $q'/(2\sqrt q\sqrt{x-s})$. Summing positive parts gives twice the larger absolute summand, and summing their squares gives twice the sum of squared summands. In the Abel integral $z=(x-s)/(t-s)$ has the arcsine weight, which averages $z$ to $1/2$ and $(\sqrt{wz}-1)_+$ to $F(w)$. This yields (1). The line is even, supported in $[-1,1]$, with mass $5\pi/3$ by integration over the projected disk. In particular $B(1)=5/3$.

For $\rho=\kappa/(\kappa+a)$ put $G_z(R)=(1-R)^{-1/2}(1-zR)^{-1}$ and define a bounded operator on $L^\infty(0,\infty)$ by
$$
\begin{aligned}
 (T_{m,a} f)(t)=\frac{\rho^3}{\pi}\int_0^1\sqrt{z(1-z)}
 \bigg[&G_z(\rho)f(\rho zt)\\
 &-(1-\rho)G_z'(\rho)\int_0^1 v f(\rho zvt)\,dv\bigg]dz .
\end{aligned} \tag{2}
$$
The prime denotes differentiation in $R$. This operator uses only arguments below $t$ and therefore also acts on bounded initial intervals. Write $T=T_{m,a}$ when the parameters are clear. We have $\rho<3/5$,
$$
 \|T\|\le\frac{7\rho^3}{32(1-\rho)^{3/2}}<\frac15. \tag{3}
$$
Indeed $G_z(\rho)\le(1-\rho)^{-3/2}$, $G_z'(\rho)\le\frac32(1-\rho)^{-5/2}$ and $\int_0^1\sqrt{z(1-z)}\,dz=\pi/8$. The operator is an average $\int_0^1 f(ty)k_{m,a}(y)\,dy$ with a signed $L^1$ kernel. The first term is a rescaled continuous density, and the second is followed by averaging dilations with weight $v\,dv$. Hence the kernel varies continuously in $L^1$ with the parameters, by continuity of dilation in $L^1$ and dominated convergence. Its absolute logarithmic moment is finite by (2). The inverse of $I+T$ is given by its norm convergent Neumann series.

**Edge lemma.** There is a continuous scalar $E(m,a)$ such that uniformly over the stars, as $t\downarrow0$,
$$
\begin{aligned}
 B(t)&=At+Dt^{3/2}+O(t^2),\\
 N_{0,m}''(q)(t)&=E(m,a)+c\,T_{m,a}q''(t)+o(1),\\
 B''(t)&=\frac{3D}{4\sqrt t}+E(m,a)+c(I+T_{m,a})q''(t)+o(1).
\end{aligned} \tag{4}
$$
The curvature statements are in essential supremum on shrinking intervals. On each $[t_0,1]$ with $t_0>0$, the two integral terms and their first two derivatives are continuous under convergence of $(m,q)$ in $\mathbb R\times C^1$ within the class.

To verify the first line, replace $q',H$ in $N_0$ by $a,as$ with error $O(t^2)$ using $F(w)+wF'(w)=O(\sqrt w)$. Then
$$
 1+\int_0^1 F(b(1-z)/z)\,dz=\sqrt{1+b},
$$
by differentiation in $b>0$ and the value at zero. Taking $b=\kappa/a$ gives $A$. The factor $q'\sqrt q/H=\sqrt{a/s}+O(\sqrt s)$ in $N_1$ gives the indicated $D$ after adding the local term.

For the curvature statement set $Z(s)=s+H(s)/\kappa$, with inverse $S$ on $[0,1]$. The chord bound $q(s)\ge s(0.7+0.3s)$ gives $H(s)\ge0.7s$. Also $H'>0$, since for $p=(1-q)/(1-s)$ we have $p\ge1$, $p-q'\le0.3(1-s)$ and $q'-qp=p(1-q)-(p-q')>0$. Thus $S(u)\le u/1.7$ and $S$ has uniformly bounded second derivative. Direct differentiation gives
$$
 \frac{N_0'(t)}c=\frac1\pi\int_0^{S(t)}
 q'(s)\sqrt{\frac{\kappa}{H(s)}}\frac{\sqrt{t-Z(s)}}{t-s}\,ds .
$$
For $t\ge t_0$ the next derivative replaces the last fraction by
$$
 \frac1{2(t-s)\sqrt{t-Z(s)}}-\frac{\sqrt{t-Z(s)}}{(t-s)^2}.
$$
There is no endpoint term. Integrating this expression back justifies differentiation by Fubini. With $Z(s)=tz$ the integrands are uniformly dominated by a constant depending on $t_0$ times $[z(1-z)]^{-1/2}$. Truncating both ends gives the asserted continuity for $N_0$. For $N_1$ use $N_1''=(m/2)q'(1-q)/((1-t)\sqrt q)$, with $(1-q)/(1-t)$ a right average of $q'$.

Near zero use the same substitution in the first derivative, writing $R(u)=S(u)/u$, $J(u)=q'(S(u))S'(u)$. We get
$$
 \frac{N_0'(t)}c=\frac1\pi\int_0^1\sqrt{\frac{1-z}z}\,J(tz)G_z(R(tz))\,dz .
$$
Both $R,J$ are uniformly Lipschitz. Differentiating almost everywhere gives the weight $\sqrt{z(1-z)}$ on $J'G_z+JG_z'R'$. Put $f=q''$, $b_0=2a(a-1)$. Uniformly for small $u$,
$$
\begin{aligned}
 S'(u)&=\rho+O(u),\quad R(u)=\rho+O(u),\quad J(u)=a\rho+O(u),\\
 S''(u)&=-\rho^3(f(S(u))+b_0)/\kappa+O(u),\\
 J'(u)&=\rho^3 f(S(u))-a\rho^3 b_0/\kappa+O(u),\\
 R'(u)&=\int_0^1 v S''(uv)\,dv .
\end{aligned}
$$
Here $H''(s)=f(s)+b_0+O(s)$ and $\rho^2-a\rho^3/\kappa=\rho^3$. The terms in $b_0$ yield a continuous scalar after integration, called $E(m,a)$ including the factor $c$.

In the remaining integrals one may replace $f(S(tz))$ by $f(\rho tz)$ **after integration**, uniformly for bounded $f$. Indeed $z\mapsto S(tz)/t$ differs from $\rho z$ in $C^1$ by $O(t)$ and has speed uniformly bounded below. The pushforwards of a continuous density on $[0,1]$ then differ by $o(1)$ in $L^1$, using the inverse derivative formula on the overlap and the vanishing lengths of the leftover intervals. This applies uniformly to our compact family of densities. For $f(S(tzv))$ use the same argument at scale $tv$ before integrating in $v$. As $a\rho/\kappa=1-\rho$, the result is exactly (2). Finally
$$
 N_1''=\frac{m\sqrt a}{2\sqrt t}+O(\sqrt t),\qquad
 (g_m(q))''=c f+\frac{c^2a^{3/2}}{2\sqrt t}+O(\sqrt t).
$$
This proves (4). All derivatives used here are locally absolutely continuous at first order, extending to the edge by the integrability of the displayed bounds.

## 3. The limiting constant

Use Fourier transform $\widehat h(\xi)=\int e^{-i\xi x}h(x)\,dx$, allowing tempered distributions. Take $(m,a)\in[1/4,1/2]\times[0.7,0.8]$, real $\alpha,\beta$, and a real $f\in L^\infty(0,\infty)$ satisfying $\|f\|_\infty\le1/5$. Define
$$
 g=c(I+T_{m,a})f,\qquad
 p(z)=\alpha z+\beta z^{3/2}+\int_0^z(z-u)g(u)\,du,\qquad
 V(x)=|x|p(x^2/4).
 \tag{5}
$$
Require the gap $\widehat V=0$ on $(-1,1)$. Put
$$
 d(m,a)=\left.\partial_m D\right|_{A}
 =\frac{D(1-a)}{2(m+2c^2a)}>0,\qquad
 K=\sup\frac{|\beta|}{d(m,a)}
 \tag{6}
$$
over these data. For the derivative use $A^2=ma+c^2a^2$ and $D=2A^2/(3\sqrt a)$. The edge coefficients have a smooth inverse in a neighborhood of their range, since $W=(3D/(2A))^2$, $a=A^2/W$ and $m=(W-a)/(1-a)$.

Here $K$ is finite. Test $V$ against a nonzero nonnegative even Schwartz function with smooth Fourier support inside $(-1,1)$ and against the same function at twice the spatial width. Such a function is obtained by squaring an even real function with sufficiently small smooth compact Fourier support. The two integrals vanish. The terms from $\alpha,\beta$ are multiples of the moments of $|x|^3,|x|^4$, which scale by distinct factors. The $O(|x|^5)$ remainder is uniformly bounded after testing. Thus both coefficients are bounded.

To see positivity take $p(z)=z^{3/2}\cos(4\sqrt z)\psi(2\sqrt z)$, where $\psi$ is even real Schwartz, $\psi(0)=1$, with Fourier support in $[-1/2,1/2]$. Then $V=x^4\cos(2x)\psi(x)/8$ has the gap. Also $p''-3/(4\sqrt z)$ is bounded. By (3) we can invert $c(I+T)$ on this remainder, then scale the whole example by a small positive constant to meet the bound on $f$.

## 4. From the data to the gap

Write $M_j=\int v^jP(v)\,dv$ and $\Delta$ for the difference of two stars. Fubini in the Abel integral gives
$$
 \int_0^1 B(t)(1-t)^k\,dt=\frac{\mathrm B(k+1,1/2)}{\pi}M_{2k+2}.
 \tag{7}
$$
Here $\mathrm B$ is the beta function. Set $N=\lfloor L/\log L\rfloor$. For every fixed $0<\gamma<1$, the data inequality implies
$$
 |\Delta M_j|\le e^{-c_\gamma L}\quad(0\le j\le 2\gamma N+2)
 \tag{8}
$$
for some $c_\gamma>0$ and all large $L$. Indeed the monic polynomials generated by $\exp(zv-\sigma^2z^2/2)=\sum H_j(v)z^j/j!$ satisfy $\int H_jY=M_j$. Cauchy's estimate at radius $j/(|v|+\sqrt j)$ gives $|H_j(v)|\le[C(|v|+\sqrt j)]^j$ for $j>0$. On $|v|\le R\sqrt L$ integrating against $\Delta Y$ costs at most $\exp(-L+(j/2)\log L+O_R(j+\log L))$. Outside, use the pre-convolution support and mass to bound $|\Delta Y|\le C e^{-v^2/(8\sigma^2)}$. Absorb the polynomial with half the exponent at cost $(C'\sqrt j)^j$ and take $R$ sufficiently large for the remaining tail. This proves (8), as the masses agree.

Write $t=\sin^2(\theta/2)$. By (7)–(8) all integrals of $\Delta B$ against $\cos(k\theta)$, $0\le k\le\gamma N$, with measure $dt$, are exponentially small in $L$. Indeed $\cos(k\theta)$ is a Chebyshev polynomial in $2(1-t)-1$ with coefficient sum in $1-t$ bounded by $7^k$ by the recurrence.

We recall the two-width test of ZC §6. For $n=\lfloor N/16\rfloor$ and $j=n,2n$ use $J_j=(\sin(j\theta/2)/(j\sin(\theta/2)))^8$. Its degree is $4(j-1)$, with nonnegative cosine coefficients summing to one by the Fejér kernel identity. For $r=1,3/2,2$ we have
$$
 j^{2r+2}\int_0^1 J_j(t)t^r\,dt
 \longrightarrow \int_0^\infty y^r(\sin\sqrt y/\sqrt y)^8\,dy\in(0,\infty)
$$
by substituting $y=j^2t$ and dominating the kernel by $\min(1,y^{-4})$. The first line of (4) holds with a uniform $O(t^2)$ on the whole interval by boundedness. Testing at both widths and multiplying by $n^4$ gives an invertible limiting matrix on $\Delta A,\Delta D/n$, with the two columns scaling by $2^{-4}$ and $2^{-5}$ and right side $O(n^{-2})$. Hence
$$
 N^2\Delta A=O(1),\qquad N\Delta D=O(1),\qquad N(|\Delta a|+|\Delta m|)=O(1).
 \tag{9}
$$

Along any sequence of admissible pairs as $\delta\downarrow0$, take a subsequence with common limiting parameters $m,a$ and $N^2\Delta A\to\alpha$, $N\Delta D\to\beta$. Then $N\Delta m\to\beta/d(m,a)$. Extract a weak-star limit $f$ of $\Delta q''(z/N^2)$ in $L^\infty(0,\infty)$, extending by zero beyond $N^2$. Its norm is at most $1/5$. We claim that
$$
 p_N(z)=N^4\Delta B(z/N^2)\ \longrightarrow\ p(z)
$$
locally uniformly, with (5). Indeed subtract the first two edge terms and differentiate twice in $z$. The scalar terms in (4) cancel in the limit, and (2) passes to weak-star limits because it averages dilations with an $L^1$ kernel continuous in the parameters. More explicitly, at fixed $y>0$ the preadjoint on a test $h$ is $h(\cdot/y)/y$ of unchanged $L^1$ norm. Integrating twice from zero, where the subtracted remainder and its derivative vanish, gives the claim by equicontinuity. We also have $|p_N(z)|\le C(z+z^{3/2}+z^2)$ on its entire domain.

Take any even Schwartz function $\phi$ with smooth Fourier support in $(-1,1)$. Its periodization $\sum_{k\in\mathbb Z}\phi(N(\theta+2\pi k))$ has Fourier coefficients $\widehat\phi(j/N)/(2\pi N)$, hence degree at most $\gamma N$ for some $\gamma<1$. Its integral against $\Delta B\,dt$ times $N^6$ tends to zero. With $x=N\theta$ the limit is
$$
 \frac12\int_0^\infty x\,p(x^2/4)\phi(x)\,dx.
$$
In fact $N^2t\le x^2/4$, $N\sin(x/N)\le x$ on $[0,\pi N]$, and the periodization there is bounded by $C_j(1+x)^{-j}$ for arbitrary $j$. This justifies dominated convergence. Evenness gives the full gap of (5). Taking pairs approaching the supremum in the definition of $\omega$ now proves the upper limit bound $K$.

## 5. Regularizing a limiting profile

For the converse it suffices to approximate the value in (6) by data having all the following properties.

* The parameters are interior, $\|f\|_\infty<1/5$, and the gap contains $(-1-\epsilon,1+\epsilon)$ for some $\epsilon>0$.
* Both $f(e^s)$ and $g(e^s)$ are bounded uniformly continuous functions of real $s$ and tend to zero as $s\to+\infty$.
* The functions $p,p',p''$ decay faster than any power at infinity.

First scale the profile down by a factor arbitrarily close to one. Move the parameters to nearby interior points, keeping $p$ fixed by redefining $f=[c(I+T)]^{-1}g$. Norm continuity from (2)–(3) preserves strict slack. Next average
$$
 p_\lambda(z)=\lambda^{-4}p(\lambda^2 z)
$$
over a smooth probability density in $1+\eta<\lambda<1+2\eta$ with small $\eta>0$. Each dilation replaces $V$ by $\lambda^{-5}V(\lambda x)$, $\beta$ by $\beta/\lambda$, and $f(z)$ by $f(\lambda^2 z)$. Thus the gap expands with arbitrarily small loss in the objective. Averaging is convolution in log scale, so the new $f,g$ are uniformly continuous there. The new $p$ has continuous second derivative for $z>0$.

We give the localization argument since a rapid cutoff could violate the curvature bound. Take an even Schwartz function $\psi$, $0\le\psi\le1$, $\psi(0)=1$, with Fourier support in $[-1,1]$, for instance the normalized square of the inverse Fourier transform of a nonnegative even smooth bump. With $R,M$ large, set
$$
 \chi(x)=\frac1M\int_R^{R e^M}\psi(x/u)\,\frac{du}{u},\qquad
 h(z)=\chi(2\sqrt z).
$$
Multiplication of $p$ by $h$ multiplies $V$ by $\chi$, whose Fourier support is in $[-1/R,1/R]$. The gap remains strictly wider than $(-1,1)$ for large $R$. Both edge coefficients are unchanged. The logarithmic derivatives satisfy
$$
 |zh'(z)|+|z^2h''(z)|\le C/M.
$$
Indeed differentiating the logarithmic average gives endpoint differences divided by $M$. Also $|1-h(z)|\le C\min(1,z/R^2)$ and on $z\le1$, $|h'|+|h''|\le C/R^2$ by even smoothness. Thus
$$
 \left\|(hp)''-\frac{3\beta}{4\sqrt z}-hg\right\|_\infty
 \le C_p(1/M+1/R).
$$
Use $p=O(z^2)$, $p'=O(z)$ for $z\ge1$, the small-$z$ bounds above and $|1-h|/\sqrt z\le C/R$. Further,
$$
 \|T(h f)-hTf\|_\infty
 \le (C/M)\|f\|_\infty\int_0^1|\log y|\,|k_{m,a}(y)|\,dy .
$$
Inverting $c(I+T)$ on the new regular remainder therefore gives $hf+O_p(1/M+1/R)$ in supremum norm. Choose $M,R$ to preserve slack. The new remainder is $hg$ plus
$$
 (h-1)\frac{3\beta}{4\sqrt z}+2h'p'+h''p.
$$
In log scale the latter is continuous with finite limit $2\alpha h'(0)$ at negative infinity and limit zero at positive infinity. Thus the new remainder is uniformly continuous in log scale and tends to zero at positive infinity. The same properties hold for its inverse image by the Neumann series and dominated convergence. The decay of $hp$ and its first two derivatives follows from the Schwartz factor. This proves the approximation assertion.

## 6. Exact finite moment cancellation

Fix regularized data from Section 5. For each sufficiently large integer $N$ we construct $R_N$ on $[0,1]$ with both endpoint values zero, orthogonal in $dt$ to all polynomials of degree below $N$, such that
$$
 R_N'(0)=\alpha/N^2,\qquad
 R_N''(t)=\frac{3\beta}{4N\sqrt t}+g(N^2t)+o(1).
 \tag{10}
$$
The error is uniform for $0<t<1$. In addition $\sup |R_N(t)|/t=O(N^{-2})$ and $\|R_N'\|_\infty=O(N^{-2})$.

Put $\theta=2\arcsin\sqrt t$, $u(t)=\theta^2/4$. Take a smooth cutoff $\zeta(\theta)$ equal to one near zero and vanishing on a neighborhood of $\pi$. Start with
$$
 R_N^0(t)=N^{-4}b(t)p(N^2u(t)),\qquad b(t)=\zeta(\theta)\theta/\sin\theta.
$$
Near zero $u=t+O(t^2)$, $u'=1+O(t)$, $b=1+O(t)$ and both are smooth. The cutoff avoids the other endpoint. The first derivative bound follows from bounded $p,p'$ and the derivative at zero is as required. In the second derivative the terms other than $b(u')^2p''(N^2u)$ are $O(N^{-2})$. The singular part of the latter differs from $3\beta/(4N\sqrt t)$ by $O(N^{-1})$, using $b(u')^2\sqrt{t/u}=1+O(t)$ at zero. The rest differs from $g(N^2t)$ by $o(1)$ uniformly. For $t$ tending to zero use uniform continuity in log scale and $u/t\to1$, and for $t$ bounded away from zero use decay at infinity.

For $0\le j<N$, the cosine moments are
$$
 \int_0^1 R_N^0(t)\cos(j\theta)\,dt
 =\frac1{2N^6}\int_0^{N\pi}\zeta(x/N)V(x)\cos(jx/N)\,dx .
$$
Without the cutoff and with upper endpoint infinity the integral is zero by the gap and evenness. The error is $O_A(N^{-A})$ for every fixed $A>0$, uniformly in $j$, by rapid decay.

Here is an exact correction. On polynomials of degree below $N$ with the $L^2(dt)$ norm we have $\|U\|_\infty\le N\|U\|_2$, by expanding in normalized shifted Legendre polynomials and summing the bounds $2j+1$ for their squares. Each cosine coefficient of $U(\sin^2(\theta/2))$ has magnitude at most $2\|U\|_\infty$. Thus the functional $U\mapsto\int R_N^0 U$ has norm smaller than every inverse power. With $w=t^2(1-t)^2$,
$$
 \int_0^1 w U^2\,dt\ge c_0N^{-4}\|U\|_2^2
$$
since removing a strip of length $1/(4N^2)$ at each endpoint removes at most half the squared norm in total. Solve for a polynomial $Q_N$ of degree below $N$ satisfying $\int w Q_N U=\int R_N^0 U$ for every such $U$. Coercivity, the supremum bound and Markov's polynomial inequality twice give $\|w Q_N\|_{C^2}=O_A(N^{-A})$ for every $A$. Hence $R_N=R_N^0-wQ_N$ has all the asserted properties.

## 7. Realization by two stars

Keep the fixed regularized data. Choose a reference $q_*$ with initial slope $a$, endpoints $0,1$, curvature $1/2$ on a fixed interval $[0,\tau]$ and constant curvature in $(2/5,3/5)$ on the rest. This is possible for small positive $\tau$ by solving $\int_0^1(1-t)q_*''(t)\,dt=1-a$, since $a$ is interior. Let $B_*$ be its transform at $m$. For $\lambda=\pm1/2$ use the target and parameters
$$
 B_{\rm tar}=B_*+\lambda R_N,\qquad
 A_N=A+\lambda\alpha/N^2,\qquad D_N=D+\lambda\beta/N.
$$
Let $(m_N,a_N)$ be the inverse of $(A_N,D_N)$. They stay interior and differ from $(m,a)$ by $O(N^{-1})$. Below, $c_N=\sqrt{1-m_N}$ and $f_N(t)=f(N^2t)$.

The desired output curvature is close to $q_*''+\lambda f_N$. This center stays a fixed positive distance from both curvature bounds for all large $N$. On $[0,\tau]$ use the strict bound on $f$, and elsewhere its decay. Choose a fixed small $b_0>0$ so the entire tube of radius $b_0$ about this center obeys the bounds. In $C^1[0,1]$ let $\mathcal C_N$ consist of $W^{2,\infty}$ functions with the correct endpoints and initial slope $a_N$, satisfying
$$
 \|q''-q_*''-\lambda f_N\|_\infty\le b_0,\qquad
 |q(t)-q_*(t)|\le\eta_N t,
 \quad \eta_N=(N^{-1}+\|f_N\|_{L^1(0,1)})^{1/2}.
$$
We have $\eta_N\to0$ by dominated convergence. The set is nonempty for large $N$ by integrating the center with slope $a_N$ and adding a constant $O(N^{-1}+\|f_N\|_1)$ to the curvature to correct the right endpoint. It is convex and compact by equicontinuity and closedness of the derivative inequalities in distributions. All inputs converge to $q_*$ in $C^1$ uniformly over the set, by compactness of the admissible class in that topology.

Write $\mathcal N_m=N_{0,m}+N_{1,m}$ and consider the map from ZC §8,
$$
 Q=g_{m_N}^{-1}\big(B_{\rm tar}-\mathcal N_{m_N}(q)\big).
 \tag{11}
$$

### A uniform bound on values

For a variation $h$ with zero endpoint values, the derivative of $\mathcal N_m$ is integration of $h(s)$ over $0<s<t$ against
$$
 K_0=\frac c\pi\frac{1-t}{1-s}\frac{\sqrt{(\kappa(t-s)/H(s)-1)_+}}{t-s},
 \qquad K_1=\frac m2\frac{(1-t)(1-q(s))}{(1-s)^2\sqrt{q(s)}} .
$$
Indeed in $\int q'\Phi(s,q(s))\,ds$, integration by parts leaves $-\int h\,\partial_s\Phi\,ds$ at fixed second argument. The upper boundary term vanishes and $h(s)=O(s)$ controls the lower singularity. The endpoint $t=1$ follows by continuity. These formulas apply along the segment between the reference and any input. As $H\ge0.7s$, $q\ge0.7s$ and $1-q\le1.3(1-s)$,
$$
 \frac1{ct}\int_0^t s(K_0+K_1)\,ds
 \le \frac12\sqrt{\kappa/0.7}+\frac{1.3m}{3c\sqrt{0.7}}<0.97 .
 \tag{12}
$$
Use $\int_0^t\sqrt{s/(t-s)}\,ds=\pi t/2$ for the first term. The bound holds even at $m=1/2$.

Changing $m$ by $O(N^{-1})$ at the fixed reference changes (1) by $O(t/N)$, by the growth bounds on $F,wF'$ used above. Thus the argument in (11) differs from $g_{m_N}(q_*)$ by at most $0.97c_N\eta_Nt+O(t/N)\le c_N\eta_Nt$. Since $q_*\ge0.7t$ and $g_{m_N}'\ge c_N$ on the nonnegative axis, the map is defined and $|Q-q_*|\le\eta_Nt$. The endpoints are exact, using $B(1)=5/3$ for every input at $m_N$.

### The edge and curvature tube

All estimates below are uniform in the inputs. Near zero (4), (10) and integration of the bounded regular remainders give
$$
 B_{\rm tar}=A_N t+D_N t^{3/2}+O(t^2),\qquad
 B_{\rm tar}'=A_N+\tfrac32D_N\sqrt t+O(t).
$$
For $N_0$ its second derivative is bounded and the initial derivative is $A_N-c_Na_N$. For $N_1$ the leading term is $\frac23m_N\sqrt{a_N}\,t^{3/2}$ with derivative $m_N\sqrt{a_Nt}+O(t^{3/2})$. Therefore the argument in (11) equals $g_{m_N}(a_N t)+O(t^2)$ with derivative error $O(t)$. It follows that $Q=a_Nt+O(t^2)$ and $Q'=a_N+O(t)$. In particular the new initial slope is exact.

For positive $t$ we have almost everywhere
$$
 g_{m_N}'(Q)Q''=B_{\rm tar}''-N_{0,m_N}''(q)
 -N_{1,m_N}''(q)-\frac{c_N^2(Q')^2}{2\sqrt Q}.
 \tag{13}
$$
The final two subtracted terms together are $3D_N/(4\sqrt t)+O(\sqrt t)$. This cancels the singular term in the target exactly. All remaining terms are bounded near zero. Hence $Q\in W^{2,\infty}$ there by extension of the first derivative.

Consider the joint limit $N\to\infty$, $t\downarrow0$. Equations (4), (10) and (13) give, in essential supremum,
$$
 Q''-q_*''=\lambda g(N^2t)/c - T_{m,a}(q''-q_*'')(t)+o(1).
$$
Here $g$ is the regular curvature in (5). The scalar terms cancel up to $o(1)$ by continuity, the change of $T$ costs $o(1)$ in operator norm, and $g_{m_N}'(Q)\to c$. Since $T$ commutes with dilations, the precise choice of center gives
$$
 Q''-q_*''-\lambda f_N
 =-T_{m,a}(q''-q_*''-\lambda f_N)+o(1).
 \tag{14}
$$
This bounds the output deviation by $b_0/5+o(1)$ near the edge. The two-variable estimate means that on $0<t<\tau_0$ the error is bounded by a term tending to zero with $\tau_0$ plus a term tending to zero with $N$.

On any fixed interval $[t_0,1]$ with $t_0>0$, $R_N\to0$ in $C^1$ and $R_N''\to0$ uniformly by (10) and the decay of $g$. The continuity in Section 2 and (11) give $Q\to q_*$ in $C^1$ there. Subtract the reference equation from (13) to obtain $\|Q''-q_*''\|_{L^\infty[t_0,1]}\to0$, even if $q_*''$ has a jump. Also $f_N\to0$ uniformly there. Choosing the edge interval first and then $N$ large proves preservation of the entire tube.

Consequently (11) maps $\mathcal C_N$ into itself. It is continuous in $C^1$ because (12) first gives uniform convergence of outputs when inputs converge in $C^1$, and the outputs belong to a compact subset of $C^1$. Schauder's theorem yields a fixed point. This proves physical realization for each sign independently.

## 8. Matching the noise scale

The two stars just obtained have transform difference $R_N$. By (7), evenness and common total mass their velocity moments agree through degree $2N+1$. Taylor's theorem applied to $e^{-i\xi v}$ on the support gives $|\widehat{\Delta P}(\xi)|\le (10\pi/3)|\xi|^{2N+2}/(2N+2)!$. Gaussian multiplication and Fourier inversion therefore give, as in ZC §5,
$$
 \|\Delta Y\|_\infty\le
 \frac{C}{2^{N+1}(N+1)!\,\sigma^{2N+3}}
 =\exp(-N\log N+O(N))
$$
for the displayed bound at fixed $\sigma=1/10$. At the same time $N|\Delta m|\to|\beta|/d(m,a)$ by the smooth inverse. For any fixed $\epsilon>0$ take $N=\lceil(1+\epsilon)L/\log L\rceil$. The noise constraint holds for all sufficiently large $L$, so the lower limit of $(L/\log L)\omega(\delta)$ is at least $|\beta|/((1+\epsilon)d(m,a))$. Let $\epsilon\downarrow0$ and use Section 5 to approach the supremum in (6). This matches Section 4 and proves the result.

The conclusion uses precisely the star class, inclination coordinate and common Gaussian in the question. [Takeda](https://arxiv.org/abs/1911.01615) discusses physical limitations of convolution models for stellar lines. [Ma, Wu and Yang, §3](https://arxiv.org/abs/2404.08913) develop moment-matching estimates in a different Gaussian mixture problem. Neither the use of polynomial moments nor the two-sided order estimate of ZC is claimed here as a new result.
