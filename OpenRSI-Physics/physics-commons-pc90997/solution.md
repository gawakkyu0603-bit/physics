# Spectral concentration and a strict relaxation gap for loss-optimal perfect transfer

**Yohtaro Soga** (Independent researcher)

## Partial result for Physics Commons PC-90997

Xinglang Zhang and Zhiqing Cui [asked in #8964](https://github.com/OpenRSI-Foundation/physics-commons/issues/8964) whether a chain with asymptotically optimal first-order loss has a unique limiting transfer time in units of $\pi n$. Here the sender and receiver are protected, the other sites lose excitations at equal rates, the Jacobi matrix of the chain has spectral diameter at most one and the readout must give perfect transfer when loss is absent.

I use the reduction in [their fixed research note](https://github.com/DelicateNorman/protected-chain-loss/blob/762e2c7df18c0e118078870764ec91f0bd941712/proof.tex), pp. 2–10. On the integers let $A(x)$ be the maximum of $\sum_j p_j^2$ over probability laws whose characteristic function vanishes at $2\pi x<|\theta|\le\pi$. Take $0<x<1/2$ and set $A(0)=0$. Their result gives the limiting cost and all possible limiting optimal time ratios as
$$
 C_\infty=\min F,\qquad F(x)=\frac{1-2A(x)}{\cos(\pi x)},\qquad
 \tau=\sec(\pi x)\quad(x\in\arg\min F).
$$
It places the minimizers in $(.14,.252)$ and gives $.875<C_\infty<.88454$. In particular I rely on their exclusions outside this bandwidth interval and on their asymptotic realization theorem. I do not claim those results.

**Theorem.** The following bounds hold:
$$
 0.882594<C_\infty<0.883836,\qquad
 0.16425<x<0.20325\quad(x\in\arg\min F).
$$
Thus the limiting optimal times are confined to the open interval with endpoints $\sec(.16425\pi)$ and $\sec(.20325\pi)$, approximately $1.14969$ and $1.24537$.

The proof gives four structural results.

1. Every maximizing law is an adjacent product of two samples of a single real bandlimited function. Its factor has only simple half-integer zeros with spacings at least two. Along near-optimal chain sequences the endpoint law concentrates at one cluster centered asymptotically halfway along the energy grid.
2. A continuous weighted convolution problem on a fixed interval has a unique nonnegative even normalized maximizer at every $.14\le x\le .25$.
3. This continuous upper bound for concentration is strictly unattainable by the integer law throughout that closed interval. Thus even an exact computation of the relaxed optimizer would leave a lattice constraint to resolve.
4. Every globally optimal law has tail probability bounded above and below by positive multiples of the reciprocal radius. In particular its first absolute moment diverges.

The uniqueness of the minimizing **bandwidth** is open here. All finite numerical inequalities used in this note are verified in [check.py](check.py) by ball arithmetic. The derivation below does not use estimates from floating-point optimization.

## 1. Adjacent products and concentration

Fix $0<x<1/2$. A maximizing law exists. The separated-profile argument on p. 5 of the cited note applies to a maximizing sequence, grouping sites by bounded differences after ranking them by mass and taking subsequences. At least one mass stays positive since $\sum p_j^2\le\max p_j$ and squares of sinc samples give positive feasible purity. Each translated limiting profile has the required bandwidth by weak $\ell^2$ convergence. If the nonzero profiles have masses $m_l$, the limiting purity is at most $A(x)\sum_l m_l^2$, since ranks beyond $K$ contribute at most $1/(K+1)$. As $\sum_l m_l\le1$, a single profile has mass one. It attains the maximum.

The same reasoning on pp. 4–5 and 8 of the note has a physical consequence. For a near-minimizing chain sequence, pass to a subsequence with $n/D\to\cos(\pi x)$, where $D$ is the actual grid span in units of $\pi/T$. The cited reduction gives $x$ minimizing, $T/(\pi D)\to1$ and purity tending to $A(x)$. There is again only one profile, with mass one, hence convergence in $\ell^1$ after centering and passing to a subsequence. A largest site has scaled location tending to $1/2$. Indeed, at any limiting location $a$ the cited local symbol confines the profile to
$$
 4a(1-a)\cos^2(\theta/2)\ \ge\ \cos^2(\pi x).
$$
If $a\ne 1/2$, this forces a smaller band $x'<x$ or rules out any nonzero profile. The smaller band would give $A(x')=A(x)$ and therefore $F(x')<F(x)$, a contradiction. By subsequence extraction these concentration and location claims apply to every sequence, without requiring the profile shape to be unique.

**Product lemma.** For every optimizer $p$ at fixed $x$, there is a real function $g$ such that
$$
 p_j=g(j-1/2)g(j+1/2),\qquad
 g(t)=\sqrt{x}\int_I G(u)e^{2\pi i xut}\,du,\qquad I=[-1/2,1/2],
 \quad G\in L^2(I).
 \tag{1}
$$

To prove this, fold $p$ modulo $N$ as on p. 10 of the cited note. Write $k=\lfloor Nx\rfloor$. The maximum $A_N$ over all nonnegative cyclic laws with modes $-k,\ldots,k$ tends to $A(x)$. The lower bound follows by folding. For the upper bound apply the separated-profile argument on these cycles using cyclic distance. The limits have the stated bandwidth. Indeed after shifting, write a cyclic law as $\sum_{s=-k}^k c_s e^{2\pi i sj/N}$ with $|c_s|\le1/N$ by normalization. The measures with masses $c_s$ at $s/N$ have bounded variation and support in $[-x,x]$. A weak limit has Fourier coefficients given by the profile, which is summable. Uniqueness of Fourier coefficients of measures gives the bandwidth assertion. Rank truncation now works just as on the line.

Decompose the folded law into a convex combination of cyclic vertices. Its mean squared distance to the vertices under this combination is at most $A_N-A(x)$ by the variance identity. Choose one vertex $q^{(N)}$ at most this squared distance away. At each fixed integer $j$, $q_j^{(N)}\to p_j$.

For large $N$, $0<k<N/2$. The adjacent-zero argument on p. 10 of the note writes each vertex as a positive multiple of a product of $k$ paired sine factors. Splitting the pairs at their midpoints gives
$$
 q_j^{(N)}=g_N(j-1/2)g_N(j+1/2),\qquad
 g_N(t)=b_N\prod_{\nu=1}^k \sin\frac{\pi(t-a_\nu-1/2)}N
$$
for integer pair starts $a_\nu$ and real $b_N$. In the expansion with frequencies $s/N$, $s=-k/2,-k/2+1,\ldots,k/2$, denote the coefficients by $d_s$. Their squared norm is controlled because
$$
 1=N\sum_s |d_s|^2\cos(2\pi s/N)\ \ge\ N\cos(\pi x)\sum_s |d_s|^2 .
$$
The orthogonality identity uses frequency differences, valid also for odd $k$. The measures with masses $d_s$ at $s/N$ have bounded variation and support in $[-x/2,x/2]$. Every weak limit has an $L^2$ density. Pair against continuous tests, use Cauchy–Schwarz with the last bound, and pass to the Riemann integral of the squared test function. The limiting functional is bounded on $L^2$. Taking a subsequence and rescaling its density gives (1).

In fact, every complex zero of $g$ is simple and lies on $\mathbb Z+1/2$, and distinct zeros have distance at least two. The spectral measures above have uniformly bounded support and variation, so their transforms converge uniformly on compact subsets of the complex plane by equicontinuity and pointwise convergence. The limit is not identically zero by (1). All the zeros of $g_N$ are the points $a_\nu+1/2$ and their translates by multiples of $N$, with spacing at least two since the cyclic pairs are disjoint. A small circle around any zero of $g$, with no zero on the circle, must enclose the same number of zeros of $g_N$ counting multiplicities for large $N$, by Rouché's theorem. Taking arbitrarily small circles proves the claims. Thus the integer zeros of $p$ occur in disjoint adjacent pairs.

**Rigidity of the zero set.** Among maximizers, the integer zero set determines the law uniquely. Indeed the entire function $g(t-1/2)g(t+1/2)$ has exponential type at most $2\pi x$, and all its complex zeros are precisely the integer zeros of the law, each simple. By [Hadamard factorization](https://people.reed.edu/~jerry/311/hadamard.pdf), two such functions with the same zeros have quotient $e^{at+b}$. The quotient is real on the real line and positive at every nonzero sample, so $a$ is real. If $a\ne0$, exchange the functions to take $a>0$. Then their sample laws satisfy $q_j=e^{aj+b}p_j$. This gives $\sum_j p_j e^{aj}<\infty$. The Laurent series $\sum_j p_j z^j$ is holomorphic on $1<|z|<e^a$ and continuous up to the unit circle. Its boundary value is zero on an open arc by the bandwidth constraint. Schwarz reflection across the arc followed by the identity theorem would make it identically zero, contrary to unit mass. Thus $a=0$ and normalization fixes the constant.

## 2. The continuous bound

Write $w_x(u)=\cos(2\pi xu)$, and extend spectral functions by zero off $I$. The density in (1) satisfies $G(-u)=\overline{G(u)}$. The product $g(t-1/2)g(t+1/2)$ is integrable, with continuous Fourier transform supported on $[-x,x]$. Its integer samples are summable by Cauchy–Schwarz and Parseval for each shifted factor. Fourier series at zero and Parseval, with no aliasing, give
$$
 1=\int_I w_x |G|^2,\qquad
 A(x)=x\int_{-1}^1 w_x(v)|(G*G)(v)|^2\,dv.
 \tag{2}
$$
For the second identity, integrate $g(t-1/2)^2g(t+1/2)^2$ over the real line and take the transform of each square. The two translations produce the cosine. The formulas apply to any product with a nonnegative unit-mass sample sequence, with its purity in place of $A(x)$.

When $.14\le x\le .25$, $w_x$ is nonnegative on $[-1,1]$. Replacing $G$ by $|G|$ yields
$$
 A(x)\le xM_x,\quad M_x=\sup_{\|f\|_2=1}\mathcal J_x(f),\qquad
 \mathcal J_x(f)=\int_{-1}^1 w_x(v)(G_f*G_f)^2(v)\,dv,
 \quad G_f=f/\sqrt{w_x}\ \text{on }I,
 \tag{3}
$$
where $f$ is real and even. We can restrict to $f\ge0$. All unqualified norms and inner products of $f$ use Lebesgue measure on $I$.

Let $T_x$ be the symmetric four-linear form of $\mathcal J_x$. It averages over the three pairings the weighted inner products of two convolutions. For even real $a,b$,
$$
 \|\sqrt{w_x}(G_a*G_b)\|_2 \le \|a\|_1\|b\|_2.
 \tag{4}
$$
Indeed Minkowski's inequality and evenness give the inner squared integral $\int_I w_x(s+t)G_b(t)^2\,dt=w_x(s)\|b\|_2^2$. Thus $|T_x(a,b,c,d)|\le\prod\|a\|_2$, and for nonnegative unit $f$, $\langle f,1\rangle\ge\sqrt{\mathcal J_x(f)}$.

An alternative expansion takes the transform of the product of the two translates before squaring. It gives
$$
 \mathcal J_x(f)=\int_{-1}^1\left(\int_{s,t\in I,\ s+t=v}
 f(s)f(t)K_x(s,t)\,ds\right)^2dv,\quad
 K_x(s,t)=\frac{\cos(\pi x(s-t))}{\sqrt{w_x(s)w_x(t)}} .
 \tag{5}
$$
The inner integration uses $t=v-s$. This formula follows from Plancherel as in (2), using evenness to remove the imaginary part. Each kernel is increasing in the nonstrict sense and convex as a function of $x$. In fact $K_x=\sqrt{1+Y^2}$ with
$$
 Y=\sin(cx)\left(\cos(ax)\cos(bx)\right)^{-1/2},\qquad
 a=2\pi s,\quad b=2\pi t,\quad c=|a+b|/2 .
$$
Both factors are nonnegative and increasing. The second factor has second derivative divided by itself at least $(a^2+b^2)/2\ge c^2$, compensating the second derivative of the sine. Consequently $M_x$ is increasing and convex, by using nonnegative $f$. Also $0\le\partial_x\log K_x\le\pi$ by differentiating the cosine quotient. Polarizing the positive kernel expression and using (4) on absolute values gives
$$
 \|T_x-T_y\|\le e^{2\pi|x-y|}-1
 \tag{6}
$$
for the multilinear norm on even real functions.

## 3. A global localization argument

Let $y=k/4000$ be a nearest grid point to $x$ within the range $560\le k\le1000$. Put $e=.0008$, so (6) is bounded by $e$. At each such $y$ we use a nonnegative even unit reference $f_0$, specified in Section 4. In this section write $J=\mathcal J_y(f_0)$ and $j=\mathcal J_x(f_0)$. The following are the inputs certified there:
$$
 .699<J<.732,\quad \langle f_0,1\rangle\ge\mu>.991,\qquad
 |T_y(f_0,f_0,f_0,h)|\le R<.00016
$$
for all even unit $h\perp f_0$. Writing $G=G_{f_0}$ and $H=G_h$ at bandwidth $y$, we have
$$
 \int(G*H)^2\le d_0<.084,\qquad
 \int w_y (G*G)(H*H)\le d_2<.118 .
$$
Set
$$
 D=(2d_0+d_2)/3+e,\qquad
 B=\sqrt{d_0J}+e(1+\sqrt{d_0/J}),\qquad
 a_0=\mu\sqrt{J-e}-\sqrt{(1-\mu^2)(1-J+e)} .
$$
The checker verifies
$$
 a_0>.75,\quad
 2(J-e)-6D-4B\sqrt{1-a_0^2}/a_0>.11,\quad
 2(J-e)-6D-4B\cdot .04>.77.
 \tag{7}
$$

To see why these numbers suffice, take a nonnegative even unit maximizing sequence for $M_x$. Write each term as $a f_0+b h$ with $b\ge0$, $a^2+b^2=1$ and $h$ as above. Pass to any converging subsequence of the coefficients and use $a,b$ also for their limits. By (4), the limiting lower bound on the inner product with the constant one is $\sqrt{J-e}$. Resolving both vectors along that constant gives $a\ge a_0$.

Let $m=M_x-j\ge0$. We have $T_x(f_0,f_0,h,h)\le D$. For the cubic term,
$$
\begin{aligned}
 |T_x(f_0,h,h,h)|
 &\le e+\sqrt{d_0 M_y}\\
 &\le B+\tfrac12\sqrt{d_0/J}\,m .
\end{aligned}
$$
Here Cauchy–Schwarz uses $0\le w_y\le1$, and $M_y\le J+m+2e$ by (6). Put $\rho=R+e$ or use $\rho=R$ at a grid point. Expand the quartic, use the above bounds and $\mathcal J_x(h)\le M_x$, and pass to the limit:
$$
 a^2\left(1+b^2-2b^3\sqrt{d_0/J}/a\right)m
 +a^2 b^2\left(2j-6D-4B b/a\right)\le4a^3 b\rho .
 \tag{8}
$$
The first parenthesis is at least one since $a>.75$ and $d_0/J<.121$. The second exceeds $.11$ by (7), so $b/a\le4\rho/.11<.04$. It now exceeds $.77$, giving $b/a\le4\rho/.77<.005$. Completing the square in (8) yields
$$
 M_y\le J+6R^2\quad\text{at each grid point}.
 \tag{9}
$$
In particular, all nonnegative even maximizing sequences eventually lie within distance $.006$ of $f_0$.

**Uniqueness in (3).** On that unit-sphere cap the shorter great-circle arc joining any two points remains inside it, by the lower bound on the inner product with $f_0$. At any point $v$ of the cap, $\mathcal J_x(v)\ge J-e-4(.006)>.67$. If $u$ is an even unit tangent vector at $v$, then $|\langle u,f_0\rangle|\le.006$. Project $u$ off $f_0$ to obtain $u'$. Since $T_x$ has norm at most one,
$$
 T_x(v,v,u,u)\le T_x(f_0,f_0,u',u')+4(.006)
 \le D+.024<.121 .
$$
Along the unit-speed arc the second derivative is $12T_x(v,v,u,u)-4\mathcal J_x(v)<-1$. The midpoint value is therefore at least the mean of the endpoint values plus the squared arc length divided by eight. The arc between nonnegative functions stays nonnegative. Two members far enough out in any maximizing sequence must thus be arbitrarily close. Completeness gives an optimizer and the same midpoint test proves uniqueness among nonnegative even unit functions.

## 4. Finite certificate for the reference estimates

Here are the integration formulas implemented in [check.py](check.py). Use the even polynomial $P(z)=a+bz^2+cz^4$ on $[-1,1]$ from the table in the script, interpolating the three rational coefficients linearly between the abscissas. The table is a choice of trial functions. Its origin in a numerical search plays no role in verification. Put
$$
 W(z)=\cos(\pi yz),\quad N=\int_0^1 W P^2,\qquad
 f_0(u)=\sqrt{w_y(u)}P(2u)/\sqrt N,\qquad m_0=\int_0^1 P^2 .
$$
Define the even autocorrelation $L$ on $[-2,2]$ by
$$
 L(r)=\tfrac12\int_{r-1}^1 P(r-z)P(z)\,dz\quad(0\le r\le2).
$$
Thus $(G*G)(u)=L(2u)/N$, where $G$ is as in Section 3. The two quartic values with and without the weight are $J=\int_0^2 W L^2/N^2$ and $J_0=\int_0^2 L^2/N^2$. Define
$$
 B_0(z)=\tfrac12\int_{-1}^1 P(v)W(z-v)L(z-v)\,dv .
$$
Pairing the cubic with a test vector orthogonal to the reference allows subtraction of $J f_0$. Therefore a valid residual bound is
$$
 R\ \ge\
 \left(\frac{1}{.7N^3}\int_0^1(B_0-JNW P)^2\,dz\right)^{1/2},
$$
since $w_y>.7$ on $I$.

The two quadratic forms bounded by $d_0,d_2$ have kernels on $I^2$
$$
 \frac{L(2(s-t))}{N\sqrt{w_y(s)w_y(t)}}
 \quad\text{and}\quad
 \frac{w_y(s-t)L(2(s-t))}{N\sqrt{w_y(s)w_y(t)}} .
$$
The first is a Gram kernel of translates of $G$, adjusted by the denominator. For the second, tensor the feature vectors with $(\cos(2\pi ys),\sin(2\pi ys))$. They are positive semidefinite. On the even subspace average each feature vector at $s$ and $-s$. Its integrated squared norm bounds the sum of the quadratic forms on any orthonormal pair by Bessel's inequality. Taking the pair $f_0,h$ gives the following sufficient upper bounds:
$$
\begin{aligned}
 d_0 &\ge \int_0^1\frac{m_0+L(2z)}{2NW(z)}\,dz-J_0,\\
 d_2 &\ge \int_0^1\frac{m_0+W(2z)L(2z)}{2NW(z)}\,dz-J.
\end{aligned}
$$

The script uses Arb with 224 bits. On $|z|\le2$, replace $W$ by its Taylor polynomial $C$ through degree 24, with uniform error at most $\epsilon=10^{-18}$ by the degree-25 remainder formula. For $0\le z\le1$ use $t=1-C+\epsilon$, so $0\le1-W\le t<.3$. Then
$$
 \sqrt{W}\ge1-t/2-t^2/6,\qquad
 W^{-1}\le1+t+t^2+t^3+t^4+t^5/.7 .
$$
The first follows by squaring and the second by the geometric series. These bound $\mu$ from below and both quadratic expressions from above. The checker adds the errors for $N,J$ explicitly. To evaluate $B_0$ it averages $\int_0^{1+z}P(z-r)C(r)L(r)\,dr$ at $z$ and $-z$. Since $0<P<2$, $L\le4$, $.99<N<1.01$ and $J<.732$, the polynomial approximation error in $B_0-JNW P$ is bounded by $(8+.732\cdot1.01\cdot2)\epsilon$. The final additive $20\epsilon$ in $R$ includes the normalization. Polynomial antiderivatives evaluate all these integrals.

For grid interpolation, put $U_k=J+6R^2$ from (9). On $[k/4000,(k+1)/4000]$ the line $\ell$ joining $U_k,U_{k+1}$ majorizes $M_x$ by convexity. The script checks $U_{k+1}>U_k$. For a proposed cost lower bound $c_*$, the second derivative of
$$
 1-2x\ell(x)-c_*\cos(\pi x)
$$
is bounded above by $c_*\pi^2$. Positivity follows if both endpoints exceed $c_*\pi^2/(8\cdot4000^2)$. The checks give $c_*=.882594$ throughout and $.883836$ for $x\le657/4000$ or $x\ge813/4000$ in this range.

Finally for $.25\le x\le .252$, equation (2) still holds. Use $w_x(v)\le w_{.25}(v)$ on $[-1,1]$, then replace $G$ by $|G|$. On $I$ the ratio $w_{.25}/w_x$ is at most $\cos(.25\pi)/\cos(.252\pi)$, by direct differentiation. Thus
$$
 A(x)\le .252\,U_{1000}\left(\frac{\cos(.25\pi)}{\cos(.252\pi)}\right)^2 .
$$
The final edge check gives $F(x)>.883836$ even with denominator $\cos(.25\pi)$.

## 5. A trial with 33 spectral zeros per period

Let $d=182$, and take the 33 residues
$$
 S=\{0\}\cup\{11i+6,11i+11:0\le i<16\}.
$$
Set $x=33/d$, $R(t)=\prod_{s\in S}\sin(\pi(t-s)/d)$, and $g(t)=R(t)/t$, filling in $g(0)=R'(0)$. The set is closed under reflection modulo $d$, so $R$ is odd and $g$ is even. The zeros of $g$ are all integers, except that zero itself is not a zero. Consequently the samples $q_j=g(j)g(j+1)$ are nonnegative. The factor $\sin(\pi t/d)/t$ is bandlimited to $[-1/(2d),1/(2d)]$ in cycles per unit, and multiplying by 32 sines puts $g$ within $[-x/2,x/2]$. It is square integrable. Thus $q$ is summable and its normalization is feasible by the same Fourier calculation as (2).

For a check without truncation, set $y=\pi/d$. The residues $0,-1$ contribute only at $j=0,-1$, each equal to $R'(0)R(1)$. For $1\le k\le d-2$, put
$$
 r_k=R(k)R(k+1),\qquad S_k=y(\cot(ky)-\cot((k+1)y)).
$$
The total mass and squared mass in residue $k$ are
$$
 r_k S_k,\qquad r_k^2\left[y^2(\csc^2(ky)+\csc^2((k+1)y))-2S_k\right].
$$
Indeed the numerator $R(j)R(j+1)$ is periodic and the denominator is $j(j+1)$. Partial fractions, the standard cotangent expansion and its derivative give the formulas. The checker obtains
$$
 .88383576060<
 \frac{1-2\sum_j q_j^2/(\sum_j q_j)^2}{\cos(\pi x)}
 <.88383576061.
$$
Together with Section 4 and the prior bandwidth exclusion this proves the stated cost and speed bounds.

## 6. Why the bound in (3) is strict

Fix $.14\le x\le .25$. Suppose equality holds. Take a maximizing law and its factor in (1). Then $f=\sqrt{w_x}|G|$ is the nonnegative even unit maximizer in (3). Write $U=|G|$. Variation on the even unit sphere gives
$$
 M_x w_x U=U*L\quad\text{on }I,\qquad L=w_x(U*U).
 \tag{10}
$$
Indeed $f$ is also a global maximum among signed even functions. In (10), all spectral factors under convolutions are extended by zero. The variational equation first holds almost everywhere. It supplies a continuous representative on the closed interval since $L$ is continuous and compactly supported. This representative is strictly positive. If $U$ is positive in an interior interval, it is also positive in its reflection. Taking the sum of two points in that interval minus a third and using (10) expands the interval wherever the result lies in $I$. The weight on the sum of two interior points is positive. Repetition reaches the whole interior, and each endpoint is also obtained with three interior points.

For clarity, $U$ is $C^1$ up to each endpoint from within. For the zero extension, write (10) as $U=a(U*L)$ with $a=\mathbf1_I/(M_x w_x)$ on its support and zero elsewhere. Its translation difference obeys
$$
 \|\Delta_h U\|_1\le C |h|+\|a\|_\infty\|\Delta_h(U*L)\|_1 ,
$$
because $a$ has bounded variation and $U*L$ is bounded. Approximate $L$ by a smooth compactly supported $K$ with $\|a\|_\infty\|K-L\|_1<1/2$. Differentiating the $K$ factor bounds its part by $O(|h|)$, and placing the translation difference on $U$ in the remainder lets us absorb half of the left side. Hence $U$ has bounded variation, by testing its bounded $L^1$ difference quotients on smooth functions. Its derivative measure convolved with the continuous $L$ is continuous, giving the asserted regularity in (10).

Equality in replacing $G$ by $|G|$ requires the phase of $G(s)G(t)$ to depend only on $s+t$ for almost all pairs in $I^2$, by equality in the triangle inequality for each convolution and positivity of the weight in the interior. Thus $G(u)=\sigma e^{-2\pi i x b u}U(u)$ for some real $b$ and $\sigma=\pm1$. Here are details. For almost every sufficiently small $h$, compare the pairs $(s+h,t)$ and $(s,t+h)$ by Fubini. For the unit phase $\psi$ this gives $\psi(s+h)/\psi(s)$ constant almost everywhere on $I\cap(I-h)$. This constant has a continuous representative in $h$ by averaging the ratio over a fixed interior subinterval, using continuity of translations in $L^1$. The local multiplicative identity follows first almost everywhere, then everywhere by continuity, so the constant is an exponential. After removing it the phase is constant almost everywhere on overlapping short intervals. Hermitian symmetry makes that constant real.

Integration by parts and the Riemann–Lebesgue lemma now give
$$
 g(t)=\sigma\sqrt{x}\left[
 U(1/2)\frac{\sin(\pi x(t-b))}{\pi x(t-b)}
 +o(1/|t|)\right].
$$
Therefore $b+k/x$ must approach the half-integer lattice in distance as $k\to+\infty$. Otherwise two consecutive half-integers bracketing such a zero along a subsequence would have opposite signs of $g$, since the sine values are bounded away from zero there. This contradicts (1). Taking consecutive differences forces $d=1/x$ to be an integer, then $b\in\mathbb Z+1/2$. The only possibilities are $d=4,5,6,7$.

But at $t=b+d$ and $b+d+1$, the signs of $g$ are opposite. To check this, the reference at the nearest grid point $y$ has
$$
 \int_0^1 P(z)\cos(\pi x jz)\,dz
 \begin{cases}
 >.04& j=d,\\
 <-.04& j=d+1 .
 \end{cases}
$$
The script verifies these inequalities with the degree-38 cosine polynomial and remainder at most $(5\pi/4)^{40}/40!<10^{-18}$, allowing $2\cdot10^{-18}$ for the integral error since $0<P<2$. Normalizing by $\sqrt N$ preserves absolute values above $.039$. The actual $U=f/\sqrt{w_x}$ is within $.01$ in $L^1(I)$ of $P(2u)/\sqrt N=f_0/\sqrt{w_y}$. Indeed $\|f-f_0\|_2<.006$ by Section 3, $w_x,w_y>.7$ on $I$, and $|\partial_x w_x|\le\pi$. Thus the two Fourier integrals have opposite signs even for $U$. This again contradicts (1), proving
$$
 A(x)<xM_x\qquad(.14\le x\le .25).
$$
The gap is uniformly positive on this interval by continuity of $M_x$ and upper semicontinuity of $A$ from the profile argument. This result does not give an explicit size for that gap. Determining how it varies with $x$ is a remaining difficulty in deciding the uniqueness of the optimal readout time.

## 7. Every globally optimal law has a tail of order $1/R$

Here the bandwidth $x$ must minimize $F$, and $p$ may be any law achieving $A(x)$, in particular any unit-mass limiting profile from Section 1. Write $P=A(x)$ and $c=C_\infty$. For this $p$ and $x$ there are positive constants $c_1,c_2$ such that, for all sufficiently large $R$,
$$
 \frac{c_1}{R}\le \sum_{|j|>R}p_j\le\frac{c_2}{R}.
 \tag{11}
$$
Consequently $\sum |j|^\alpha p_j$ is finite for $0<\alpha<1$ and infinite for $\alpha\ge1$. In particular the absolute first moment must diverge. This statement concerns the limiting law. It gives no uniform rate of tail convergence for finite chains.

The question of shrinking support while keeping a function positive definite has precedents in work of [Mavroudis](https://doi.org/10.1007/s13373-013-0039-x) on uniform approximation in Euclidean space. The argument below uses a quantitative estimate on the circle in the norm of absolutely summable Fourier coefficients.

Use frequencies in cycles and $\widehat p(t)=\sum_j p_j e^{-2\pi ijt}$. Global optimality implies
$$
 A(y)\le \frac{1-c\cos(\pi y)}{2}
 \quad\text{with equality at }x .
 \tag{12}
$$
The right side has strictly positive derivative at $x$. For small $h>0$, put
$$
 m(h)=\sum_j p_j\min\{h^2j^2,1\}.
$$

**Increasing the bandwidth.** With $\operatorname{sinc}(s)=\sin(\pi s)/(\pi s)$ continued at zero, let $v_j=\operatorname{sinc}^2(hj)$ and $d=\sum p_j(1-v_j)$. The sequence $p_jv_j/(1-d)$ is admissible at $x+h$ since $v$ has bandwidth $h$. We have $d\to0$, and $d$ is comparable to $m(h)$ since $1-\operatorname{sinc}^2(s)$ is comparable to $\min(s^2,1)$ on the line. Fix $K$ such that $p_j\le P/4$ for $|j|>K$. Then
$$
 \sum p_j^2(1-v_j^2)\le O_K(h^2)+(P/2)d .
$$
It follows that $A(x+h)\ge [P-(P/2)d-O_K(h^2)]/(1-d)^2$. Comparison with (12) gives $d=O(h)$, hence $m(h)=O(h)$.

**Decreasing the bandwidth.** We construct a law of bandwidth $x-h$ within $\ell^1$ distance $O(m(h))$ of $p$. For a smooth function $\chi$ of compact support in $(-2,2)$ equal to one on $[-1,1]$, write $K$ for its inverse Fourier transform on the line. The sequence $K_h(j)=hK(hj)$ has periodic transform equal to the periodization of $\chi(t/h)$, by taking Fourier coefficients. Let
$$
 b_j=p_j e^{-2\pi i xj},\qquad r=b*K_h
$$
using discrete convolution. Thus $e^{2\pi i xj}r_j$ extracts the edge at frequency $x$, with $r$ itself of bandwidth $2h$.

We claim $\|r\|_1=O(m(h))$. Both $\sum b_l=0$ and $\sum b_l e^{-2\pi i hl}=0$ by continuity at the edge and vanishing beyond it. Hence we can use
$$
 r_j=\sum_l b_l
 \left[K_h(j-l)-K_h(j)
  -\frac{e^{-2\pi i hl}-1}{2\pi i h}K_h'(j)\right],
 \qquad K_h'(u)=h^2K'(hu).
$$
The bracket has $\ell^1$ norm $O(\min(h^2l^2,1))$ in $j$. Indeed $\sum_j |K_h^{(k)}(j-u)|=O(h^k)$ uniformly in real $u$ for $k=0,1,2$, by rapid decay. For $h|l|\le1$, Taylor expansion with integral remainder bounds the error in replacing the first difference by $-lK_h'(j)$ by $O(h^2l^2)$ in $\ell^1$. The exponential coefficient differs from $-l$ by $O(hl^2)$. For $h|l|>1$ use the triangle inequality and the bound $O(1/h)$ on the coefficient. Summation proves the claim.

Assume $\chi$ real and even. Subtracting $2\operatorname{Re}(e^{2\pi i xj}r_j)$ from $p_j$ removes the outer $h$ of both edges, at the risk of negative entries. To restore positivity let $L$ be the inverse Fourier transform of a smooth function supported in $(-3,3)$ equal to one on $[-2,2]$. Then $r=r*L_h$ with $L_h(j)=hL(hj)$. Choose $B$ so large that
$$
 W(s)=B\big(\operatorname{sinc}^2(s)+\operatorname{sinc}^2(s-1/2)\big)
 \ \ge |L(s)|.
$$
This is possible since the sum is positive and bounded below by a positive multiple of $(1+s^2)^{-1}$ by the sine and cosine numerators. The samples $W_h(j)=hW(hj)$ have bandwidth $h$ by the triangular transform of squared sinc, and uniformly bounded $\ell^1$ norm. Therefore
$$
 p_j-2\operatorname{Re}(e^{2\pi i xj}r_j)+2(|r|*W_h)_j
$$
is nonnegative by the reproducing identity. For all sufficiently small $h$ the two edge windows are disjoint, do not wrap around the circle, and $h<x-h$. Thus this corrected sequence has bandwidth $x-h$. Its $\ell^1$ distance to $p$ is $O(m(h))$, and normalization to mass one preserves this order.

Purity changes by at most twice the $\ell^1$ distance between probability laws. Hence $P-A(x-h)\le O(m(h))$, whereas (12) gives $P-A(x-h)\ge c_0 h$ for some $c_0>0$. We conclude $a h\le m(h)\le b h$ for suitable positive constants $a,b$ at small $h$.

Finally $\sum_{|j|>R}p_j\le m(1/R)$. For $0<\eta<1$,
$$
 m(\eta/R)\le\eta^2 m(1/R)+\sum_{|j|>R}p_j .
$$
Choose $\eta$ with $b\eta<a$ to obtain the lower bound in (11). The moment statements follow by integrating the tail.

As an example, the trial on p. 9 of Zhang and Cui's note at $x=1/6$ cannot be globally optimal. [Reflection](https://dlmf.nist.gov/5.5#E3) of one gamma factor in their formula gives $p_j=O(|j|^{-7/3})$ by the [gamma ratio asymptotic](https://dlmf.nist.gov/5.11#E12). That trial has finite absolute first moment. The necessary tail condition does not rule out an optimizer at the same bandwidth with a different law.
