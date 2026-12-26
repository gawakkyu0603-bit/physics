# The four-spot bound for every source radius at least twice the stellar radius

**Yohtaro Soga** (Independent researcher)

## Result and scope

**Theorem.** In [Physics Commons PC-90985](https://github.com/OpenRSI-Foundation/physics-commons/issues/8851), for every real $R\ge 2$ the exact maximum is $M_R=W_R$. Equality among real signed Borel measures of total variation one, zero total mass and zero vector first moment occurs only for the alternating square, up to rotation and polarity.

This is a partial solution. The interval $1<R<2$ remains open here. In particular the theorem settles the case $R=5/2$. Combined with the square enclosure reported in §17 of [Zhang and Cui's fixed proposal note](https://github.com/DelicateNorman/zero-dipole/blob/b173f089783e0c4122447ae1d9b35161c53bf461/proof.md), it gives $0.39731316121914<M_{5/2}<0.39731316121916$. The numerical interval is theirs. Their §7 gives the diameter secant comparison and §11 already proves the result with uniqueness for $R\ge4096$. [Yeates](https://doi.org/10.1093/mnras/stag2221) treated the problem without the vector constraint.

The proof uses a finite exact integer certificate in `check.py`. Its essential ingredient is a bound for a secant through the projections of **any chord**. It allows a term linear in the third point that vanishes upon averaging by the barycenter constraint. A separate estimate of each third point without this term can fail. The Legendre tail is bounded relative to a geometric gap, including arbitrarily close approaches to equality.

## 1. Reduction and the secant

Use probability area $d\omega$ on $S^2$. The full kernel and flux are
$$
 \begin{aligned}
 K(t)&=\sum_{m\ge0}\frac{(2m+1)^2R^{-m}}{m+1+mR^{-2m-1}}P_m(t),\\
 F_R(\mu)&=\int\left|\int K(x\cdot y)\,d\mu(x)\right|d\omega(y).
 \end{aligned}
$$
For orthogonal unit vectors $p,n$, the alternating square is
$$
 \mu_\square=\tfrac14(\delta_p+\delta_{-p}-\delta_n-\delta_{-n}),\qquad
 W_R=F_R(\mu_\square).
$$
Here $P_m(1)=1$. Put $\mu=(P-N)/2$ with probability laws $P,N$ on the sphere of equal Euclidean mean. This admits variation at most one. The maximum is positive by the nonzero degree-two coefficient of the square, so a maximizer cannot waste variation through overlap.

We use two facts from §§3–5 of the proposal note, with details included for clarity.

* A maximum exists by weak compactness and continuity. Fix the sign $\psi(y)$ of a maximizing output. Replacing the absolute value by multiplication by $\psi$ gives a linear objective attaining the same maximum. Encode the pair by a probability on two copies of the sphere labeled $\sigma=\pm1$, with constraints $\mathbb E\sigma=0$, $\mathbb E(\sigma x)=0$. By Carathéodory's theorem we can preserve these four means and the linear objective by finitely many labeled atoms. On a finite support with dependent columns $(1,\sigma,\sigma x)$ perturb the weights in a null direction. Small perturbations of both signs are feasible, so the linear objective stays constant. Move to the endpoints, expressing the original weights as a convex combination of optimal vectors with smaller supports. Iteration gives optimizers with at most five atoms. Neither polarity can have one atom since a unit vector is an extreme point of the ball. Thus after a possible sign exchange one polarity occupies a chord.
* $K$ is strictly convex on $[-1,1]$. Indeed with $h=\log R$, $\nu^2=\lambda+1/4$ set $D(\lambda)=\cosh(h\nu)+\sinh(h\nu)/(2\nu)$. The multipliers after removing $2m+1$ are $D(0)/D(m(m+1))$. This entire function $D$ has order at most $1/2$. Its zeros are $-(a_k^2+1/4)$, with one simple root $a_k h\in((k+1/2)\pi,(k+1)\pi)$ of $\tan(a_k h)=-2a_k$ for each $k\ge0$. To see there are no others, view $D$ as the terminal value of $u''=\nu^2u$, $u(0)=1$, $u'(0)=1/2$. At a zero, integration against $\bar u$ gives $-\nu^2\int |u|^2=\int|u'|^2+1/2$. Hadamard factorization therefore identifies the multiplier as the Laplace transform of the sum of independent exponentials of rates $a_k^2+1/4$. The sum is positive and finite almost surely. Hence $K$ is a mixture of spherical heat kernels. For the probability-normalized heat kernels the Gegenbauer derivative identity gives $\partial_t H_d(\tau,t)=(d+1)e^{-d\tau}H_{d+2}(\tau,t)$. Applying it twice and using heat kernel positivity proves the claim. Interchanges through two derivatives are justified by the exponential multipliers and the polynomial derivative bounds for $P_m$.

Let $P$ occupy $p,q$ and write $c=(p+q)/2$. At each output $y$, let $L_y$ interpolate $K$ affinely at $p\cdot y,q\cdot y$, with the tangent convention if equal. Define
$$
 J(p,q,n)=\frac{\pi}{2}\int|K(n\cdot y)-L_y(n\cdot y)|\,d\omega(y).
$$
Since the means agree,
$$
 F_R(\mu)\le\pi^{-1}\mathbb E_{n\sim N}J(p,q,n).
 \tag{1}
$$
For a square, $p=-q$ and $n$ is perpendicular to $p$. The two residuals for $n,-n$ have the same sign, so equality holds in (1) and the common value of $J$ is $J_*=\pi W_R$.

For distinct $p,q,n$ let the plane of their circle have distance $d\ge0$ from the origin and put $w=1-d^2$. Choose axes in the plane so that, in three-dimensional coordinates,
$$
 p=(\sqrt w\,s,\sqrt w\,b,d),\quad
 q=(-\sqrt w\,s,\sqrt w\,b,d),\quad
 n=(\sqrt w\cos\beta,\sqrt w\,v,d),
$$
where $s=\sqrt{1-b^2}$, $b=\sin\alpha$, $|\alpha|<\pi/2$, $v=\sin\beta>b$. The last inequality fixes the sign of the second axis. Then
$$
 x=1-|c|^2=w(1-b^2),\qquad
 c\cdot(n-c)=wb(v-b),\qquad
 E=(1-w)+(1-v)+b^2.
 \tag{2}
$$
The target inequality is
$$
 J_*-J(p,q,n)-C_R(x)\,wb(v-b)\ \ge\ \delta_R E,
 \qquad \delta_R>0 .
 \tag{3}
$$
Here $C_R$ may depend on the **fixed chord** through $x$. It is independent of $n$ apart from that fixed invariant. This is crucial because $\mathbb E_N c\cdot(n-c)=0$. We only need distinct points since a maximizing pair has disjoint supports in the finite reduction.

## 2. Exact angular formula

Parameterize $y=(\sqrt{1-z^2}\cos\theta,\sqrt{1-z^2}\sin\theta,z)$ with $z$ uniform on $[-1,1]$ and $\theta$ uniform on the circle. By strict convexity the residual has the sign of
$$
 ((n-p)\cdot y)((n-q)\cdot y)
 = w(1-z^2)(v-b)\big[\sin(2\theta-\beta)-b\big].
$$
Write $S=\operatorname{sgn}(\sin(2\theta-\beta)-b)$. Multiplication by $S$ replaces the absolute value **for the complete kernel**. Inversion of $y$ leaves $S$ and the interpolation coefficients unchanged, so only the even part of $K$ survives the integration. This does not require the source measure to be even.

For $j\ge1$ put
$$
 a_j(R)=\frac{(4j+1)^2R^{-2j}}{2j+1+2jR^{-4j-1}} .
$$
Expand the $z$-average of $P_{2j}(dz+\sqrt{w(1-z^2)}\cos\theta)$ in the form $A_{j0}(w)+\sum_{\ell=1}^j A_{j\ell}(w)\cos(2\ell\theta)$. The constant cancels. The coefficients are polynomials of degree at most $j$ in $w$. Explicitly, for $\ell\ge1$,
$$
\begin{aligned}
 A_{j\ell}(w)&=\sum_{h=\ell}^j
 \frac{(-1)^{j-h}}{4^j}\binom{2j}{j-h}\binom{2j+2h}{2j}
 \sum_{i=\ell}^h\binom{2h}{2i}w^i(1-w)^{h-i}Z_{hi\ell},\\
 Z_{hi\ell}&=\frac{2}{4^i}\binom{2i}{i-\ell}
 \sum_{k=0}^i\frac{(-1)^k\binom ik}{2(h-i+k)+1}.
\end{aligned}
\tag{4}
$$
This follows by expanding $P_{2j}$ in powers, then integrating the even powers of $z$ and extracting the cosine coefficient of $\cos^{2i}\theta$.

Let $T_k,U_k$ be the Chebyshev polynomials of the first and second kinds. Define
$$
\begin{aligned}
 B_\ell(b,v)&=\frac{U_{\ell-1}(b)}{\ell}
 \big[(1+U_{2\ell-2}(b))T_\ell(v)-U_{2\ell-1}(b)T_{\ell-1}(v)\big]\\
 &\quad-2(v-b)U_{2\ell-1}(b)
 \sum_{k=1}^{\ell-1}\frac{U_{k-1}(b)T_k(v)}{k},\\
 Q_\ell(b,v)&=(v-b)U_{2\ell-1}(b),\\
 L_\ell(b,v)&=sB_\ell(b,v)+(\arcsin b)Q_\ell(b,v),\\
 D_j(w,b,v)&=\sum_{\ell=1}^j A_{j\ell}(w)L_\ell(b,v).
\end{aligned}
\tag{5}
$$
Then
$$
 J=\sum_{j\ge1}a_j(R)D_j(w,b,v),\qquad
 J_*=\sum_{j\ge1}a_j(R)D_j(1,0,1).
 \tag{6}
$$

Here is a derivation of (5). The ratio of the third projection minus the average endpoint projection to half the endpoint difference is $(\cos\beta+(v-b)\tan\theta)/s$. Thus at frequency $2\ell$ the expression to integrate against $(\pi/2)S$ is
$$
 \cos(2\ell(\theta-\beta))-\cos(2\ell\alpha)\cos(2\ell\theta)
 -\frac{\sin(2\ell\alpha)}{s}(\cos\beta+(v-b)\tan\theta)\sin(2\ell\theta).
$$
The apparent pole is removable. The positive interval of $S$ modulo $\pi$ runs from $(\beta+\alpha)/2$ to $(\beta+\pi-\alpha)/2$. With $\langle f\rangle=(\pi/2)\mathbb E_\theta[Sf]$, direct integration gives
$$
 \langle1\rangle=-\arcsin b,\qquad
 \langle e^{2ik\theta}\rangle=\frac{sU_{k-1}(b)}{k}e^{ik(\beta+\pi/2)}
 \quad(k\ge1).
$$
Use
$$
 \tan\theta\sin(2\ell\theta)
 =(-1)^{\ell-1}+2\sum_{k=1}^{\ell-1}(-1)^{\ell-k-1}\cos(2k\theta)
 -\cos(2\ell\theta)
$$
and $T_m(t)=tU_{m-1}(t)-U_{m-2}(t)$ for $m\ge2$. Substitution gives (5). For example $A_{11}=w/2$ and $L_1=2(v-b)(s+b\arcsin b)$. The original Legendre expansion can be integrated through the secant since the derivative series converges uniformly. Bounds below also show absolute convergence of (6).

## 3. The finite certificate

For $1\le m\le20$ form the following **signed sums**, where the sign was fixed by the full kernel in §2:
$$
 F_m=\sum_{j=1}^m\frac{a_j(2)}{a_1(2)}D_j,\qquad
 f_m=F_m(1,0,1),\qquad h_m=-\partial_b F_m(1,0,1).
$$
Let $r_{m\ell}=\sum_{j=\ell}^m a_j(2)A_{j\ell}(1)/a_1(2)$. Choose
$$
 \begin{aligned}
 \kappa_m&=\frac{22}{7}\sum_{\ell=1}^m\ell r_{m\ell}
 -\frac25 f_m-h_m,\qquad
 g_m=\begin{cases}0&m\le2,\\2/5&m\ge3,\end{cases}\\
 C_m(x)&=h_m+\kappa_m(1-x)(1-g_m x).
 \end{aligned}
$$
The choice $C_m(1)=h_m$ cancels the linear variation at the square. At the opposite end $F_m(1,-1,1)=2\pi\sum_\ell\ell r_{m\ell}$, which motivates the other coefficient. These motivations are independent of the verification.

**Certificate.** For each $m=1,\ldots,20$ throughout $0\le w\le1$, $-1\le b,v\le1$,
$$
 f_m-F_m-C_m(x)wb(v-b)-\frac{E}{500}\ \ge\ 0.
 \tag{7}
$$
The proof of (7) consists of the following rational polynomial check, reproduced by the accompanying Python program.

1. Set $H_\ell=Q_\ell/b$, a polynomial since $U_{2\ell-1}$ is odd. Use $L_\ell=s(B_\ell-H_\ell)+G H_\ell$, $G=s+b\arcsin b$. For $d_k=\binom{2k}k/[4^k(2k-1)]$ use
$$
 s_8=1-\sum_{k=1}^8d_k b^{2k},\qquad
 G_8=1+\sum_{k=1}^8\frac{d_k}{2k-1} b^{2k}.
$$
   By the binomial series and $G'=\arcsin b$, the remaining coefficients of $s$ are all negative and those of $G$ all positive. Evaluating at $b=1$ gives the valid replacements, with $0\le u,t\le1$,
$$
 s=s_8-u\,s_8(1)b^{18},\qquad
 G=G_8+t\,[11/7-G_8(1)]b^{18}.
$$
   Indeed $G(1)=\pi/2<11/7$. The two parameters can range independently for a sufficient check. Since $s$ and $G$ have vanishing first derivatives at zero, $f_m,h_m$ use just the constant and linear terms in $b$ of the weighted $B_\ell$ at $w=v=1$.
2. Express the left side of (7) as $Z+uZ_s+tZ_g$. Each coefficient is a polynomial of degrees at most $(20,80,20)$ in $(w,b,v)$. Use these Bernstein degrees on the two boxes $[0,1]\times[-1,0]\times[-1,1]$ and $[0,1]\times[0,1]\times[-1,1]$. On $[a,c]$ the Bernstein coefficient of index $k$ of the monomial $z^j$ in degree $n$ is
$$
 \sum_{i=0}^{\min(j,k)}
 \binom ji\,a^{j-i}(c-a)^i\frac{\binom ki}{\binom ni}.
$$
   This follows from the binomial expansion after setting $z=a+(c-a)\xi$ and the Bernstein representation of $\xi^i$.
3. For each coefficient of the tensor product and each prefix, check $Z+\min(0,Z_s)+\min(0,Z_g)\ge0$ coefficientwise. The Bernstein basis is nonnegative and sums to one. This proves (7) for the full boxes, including the square where the left side must vanish.

The check consists of $20\cdot21\cdot81\cdot21=714420$ inequalities per box. Both boxes pass. The program clears common **positive** denominators before its matrix products. All coefficient operations use Python integers or rational fractions in object arrays. No root isolation, angular quadrature or mesh assumption enters the certificate.

## 4. Changing the radius and bounding the tail

Define $d_j(R)=[a_j(R)/a_1(R)]/[a_j(2)/a_1(2)]$ for this section only. For $R\ge2$ these numbers are nonincreasing in $j$, with $d_1(R)=1$. In fact the logarithmic derivative of $a_{j+1}(R)/a_j(R)$ with respect to $\log R$ is at most
$$
 -2+(4j+5)R^{-4j-5}<0.
$$
Take the convex combination of (7) with weights $d_m(R)-d_{m+1}(R)$ for $m<20$, and $d_{20}(R)$ for the last term. This gives the same bound with the radius-$R$ sum through $20$, normalized by $a_1(R)$, and the correspondingly averaged correction.

We claim the following gap estimate for each remaining degree:
$$
 \big|D_j(1,0,1)-D_j(w,b,v)
       +\partial_b D_j(1,0,1)\,wb(v-b)\big|\le220j^4 E.
 \tag{8}
$$

First $\sum_{\ell=1}^j|A_{j\ell}(w)|\le1$. Indeed at a fixed orientation of the two latitudes, the spherical harmonic addition theorem writes $P_{2j}$ of the dot product as an inner product of two unit vectors indexed by magnetic order $m=-2j,\ldots,2j$. Rotating in azimuth multiplies component $m$ by $e^{im\theta}$. Cauchy–Schwarz bounds the sum of the absolute Fourier coefficients by one, preserved by averaging over $z$. Combining the two orders $\pm2\ell$ into a cosine gives the stated inequality.

By $|T_k|\le1$, $|U_k|\le k+1$, formula (5) gives
$$
 \|B_\ell\|_\infty\le4\ell+8\ell(\ell-1)\le8\ell^2,\qquad
 \|Q_\ell\|_\infty\le4\ell,\qquad
 \|D_j\|_\infty\le15j^2 .
$$
Here all bounds are on the full boxes. The Markov polynomial inequality in $w,v$, of degree at most $j$ in each, gives
$$
 |\partial_w D_j|\le30j^4,\qquad |\partial_v D_j|\le15j^4 .
$$
For the remaining variable write $\alpha=\arcsin b$. At $w=v=1$ the expression is a trigonometric polynomial of degree at most $3j$ and norm at most $8j^2$ plus $\alpha$ times one of degree at most $2j$ and norm at most $4j$. This follows by substituting $b=\sin\alpha$, $s=\cos\alpha$ into (5). By the trigonometric Bernstein inequality the first derivative at zero is bounded by $28j^3$, and throughout $|\alpha|\le\pi/2$ the second derivative is bounded by
$$
 (3j)^2 8j^2+2(2j)4j+(\pi/2)(2j)^2 4j\le114j^4 .
$$
For the classical inequalities used here see [Kalmykov, Nagy and Totik, §1](https://sat.net.technion.ac.il/files/2021/04/19.pdf).

Taylor's formula at zero, $|\alpha|\le\pi|b|/2$ and $|\alpha-b|\le b^2$ now give (8). In detail, the last inequality follows from the positive higher coefficients of $\arcsin b$ on $[0,1]$ and oddness. Also
$$
 |\alpha-wb(v-b)|\le 2b^2+(1-w)+(1-v).
$$
Thus the coefficient on $b^2$ is at most $57(\pi/2)^2 j^4+56j^3<220j^4$, and the other coefficients at most $30j^4+28j^3$.

By monotonicity of $d_j(R)$ the sum of the normalized errors in (8) is bounded by $T E$ where
$$
 T=\sum_{j=21}^\infty
 \frac{220j^4(4j+1)^2\,2^{-2j}}{(2j+1)a_1(2)}
 \le\frac{212837829596994207375}{178003502402391750213632}<\frac1{500}.
$$
The rational bound uses the first term and the geometric ratio upper bound $\tfrac14(22/21)^4(89/85)^2$. This is also checked by the program. Add (8), with each term weighted by $a_j(R)/a_1(R)$, to the normalized finite estimate in its lower-bound direction. After multiplication by $a_1(R)$ we obtain (3) with $\delta_R=a_1(R)(1/500-T)$. The correction is $a_1(R)$ times the finite averaged correction minus $\sum_{j>20}a_j(R)\partial_b D_j(1,0,1)$, which converges absolutely. In particular it still depends only on the chord and radius.

## 5. Equality and arbitrary measures

Integrating (3) over $N$ eliminates the correction by (2). Together with (1) this proves the claimed upper bound for the sparse maximizers and hence for all measures. The square attains it. For equality with a chord we must have $E=0$ for every opposite atom of positive mass. Then $p=-q$ and every $n$ is perpendicular to $p$. Equality in (1) requires all residual signs $\operatorname{sgn}((n\cdot y)^2-(p\cdot y)^2)$ to agree almost everywhere. If $n,n'$ are not on one diameter, choose $y$ proportional to $n+\lambda p$ with $|n\cdot n'|<\lambda<1$. The two signs differ on a neighborhood. Thus each polarity occupies one diameter and the common mean forces both splits to be equal.

Finally fix the test sign $\psi$ of an arbitrary maximizing pair as in §1. Every optimal sparse square for this linear objective has output sign $\psi$ almost everywhere, since its output is nonzero off two great circles. That sign uniquely determines the signed square. Its two separating great circles have normals proportional to $p+n,p-n$, which recover the unordered diameters, and the sign assigns their polarities. More explicitly, a point on just one separating circle sees both signs in every neighborhood. Coincidence almost everywhere therefore forces the same union of separating circles. All finite optimal pairs for $\psi$ are consequently identical by the convex decomposition in §1. To compare the original pair with this square, include any one additional continuous test function of the labeled atom when applying Carathéodory's theorem. The resulting finite pair is still optimal for $\psi$ and matches that additional mean. Since continuous functions distinguish probability measures on the compact labeled space, the original pair is the square as well.

## Reproduction

Run `python check.py` in the directory containing the certificate. The recorded run used Python 3.14 and NumPy 2.4.2. The proof uses a mathematical derivation and a finite exact-arithmetic computation. It has not been formalized in a proof assistant.
