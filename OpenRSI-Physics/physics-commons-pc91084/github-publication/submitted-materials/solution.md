# A global bound for the swallowtail integral and optimal quantum-walk phase tuning

**Result.** The answer to [PC-091084](https://github.com/OpenRSI-Foundation/physics-commons/issues/9438) is **yes**. The proof below is computer-assisted. Its finite part is [check.cpp](check.cpp), with a [reproduction script](check.py) and [run record](log.md). The numerical lower and upper bounds concern the **unnormalized** amplitude.

Write
$$
 P(x)=x^5/5+a x^3/3+b x^2/2+cx,\qquad
 J=\int_{\mathbb R}e^{iP(x)}\,dx=2\pi F(a,b,c),\qquad I=|J|^2.
$$
We will prove the following implication, with $\tau=15995/4096=3.905029296875$.
$$
 \begin{gathered}
 P'\text{ has four distinct real roots},\qquad |J|\ge\tau\\
 \Longrightarrow\quad
 (a,b,c)\in K=[-15/4,-25/8]\times[-3/8,3/8]\times[7/8,3/2].
 \end{gathered}
 \tag{1}
$$
In addition $I_{bb}<0$ throughout $K$, and $|J|>\tau$ at a trial point. The substitution $x\mapsto-x$ conjugates the integral on reversing the sign of $b$. Thus every global maximum in $K$ has $b=0$.

**Attribution.** The reduction to this integral, the criterion of four real stationary points, and the first local peaks are due to X. Zhang and Z. Cui, [Optimal distant transfer in a quantum walk, 26 December 2026](https://github.com/DelicateNorman/quantum-walk-front-phase/blob/64738310e236064035885241de001e4d04db4173/proof.pdf), §§2–9, here denoted ZC. The proofs of the relevant reductions are recalled in §§1 and 6 below. The contribution here is the global comparison (1), including the unbounded regions, and a concavity certificate over the whole remaining box. A single local maximum on the symmetry plane would be insufficient since ZC also report asymmetric local maxima. We use neither the numerical peak certificates of ZC nor their diameter cutoff.

## 1. Why four roots suffice

For any fixed $u>0$ we can shift the contour to $\mathbb R+iu$. At real part $\pm R$ and height $0\le y\le u$ the magnitude is at most $\exp(-yR^4/2)$ for large $R$, so the vertical ends vanish. Differentiating on the shifted line is justified by quartic decay on compact subsets of the real controls. The integral tends to zero as the controls escape to infinity. Indeed let $\rho=\max(|a|^{1/2},|b|^{1/3},|c|^{1/4})$ and scale $x=\rho t$. The normalized phase $P(\rho t)/\rho^5$ has controls in a compact set with maximum modulus one. Its derivative cannot have a quadruple zero, since a monic quartic with zero cubic term and a quadruple zero must be $t^4$. On a fixed large compact interval a finite subdivision and the van der Corput bounds of orders one to four give $O(\rho(\rho^5)^{-1/4})$. One can make the subdivision along a subsequence converging in normalized controls, which suffices for the decay assertion. On the two tails the normalized derivative is positive, monotone and bounded below, giving $O(\rho^{-4})$ by integration by parts. Thus the positive trial value in §4 ensures existence of a nonzero global maximum.

Here is the argument of ZC §§6–7 for the root criterion. At a nonzero local maximum put $M(v)=\int v e^{iP}\,dx/J$ on the shifted contour and $H=\operatorname{Re}M$. For real polynomials $q$ of degree at most three, perturbation by $tq$ gives
$$
 \operatorname{Im}M(q)=0,\qquad H(q^2)\ge H(q)^2.
$$
The identity $M(P'v)=iM(v')$ extends the first equality through degree four and gives $H(P'v)=0$ for $\deg v\le5$. The positive semidefinite form $H(fg)$ on representatives of degree at most three therefore admits reduction modulo $P'$. Multiplication by $x$ modulo $P'$ is symmetric and preserves the nullspace, so induces a self-adjoint operator on the positive definite quotient. Its spectral measure at the unit vector $1$ represents $H$ on degrees zero to three and by division on degrees up to nine. It has $m\le4$ positive atoms, all distinct real roots of $P'$.

If $m\le2$, take a monic quadratic $q$ vanishing on the atoms. Then $M(q)=M(q^2)=M(qx)=0$, $H(q^4)=0$, and the vanishing quadratic term in the intensity forces its cubic term $\operatorname{Im}M(q^3)/3$ to vanish. Expanding the perturbation by $tq+\lambda t^2x$, the coefficient of $t^4$ in intensity divided by the original intensity is
$$
 \lambda\operatorname{Im}M(q^2x)-\lambda^2(H(x^2)-H(x)^2).
$$
The first moment factor equals one since $q^2x-xP'$ has degree at most four. Small positive $\lambda$ contradicts maximality. If $m=3$, let $q$ be the monic cubic on the atoms and write $P'=(x-d)q$. Here $M(q)=0$, so even a nonzero imaginary part of $M(q^2)$ contributes nothing at cubic order in the intensity. Again the vanishing quadratic term forces $\operatorname{Im}M(q^3)=0$. Yet
$$
 R=(q(x)^2-q(d)^2)/(x-d),\qquad
 \operatorname{Im}M(q^3)=H(R').
$$
At an atom $r\ne d$, $R'(r)=q(d)^2/(r-d)^2$. If $d$ is an atom, $R'(d)=q'(d)^2>0$. Hence $H(R')>0$ in either case. This proves $m=4$.

## 2. Splitting the integral into five pieces

Let $g=(g_1,g_2,g_3)$ be the three consecutive gaps of the ordered roots. If $p=g_1/2,\ q=g_3/2,\ t=(p+q+g_2)/2$, the roots are $-t\pm p,t\pm q$. In particular
$$
 a=-2t^2-p^2-q^2,\qquad b=2t(p^2-q^2),\qquad c=(t^2-p^2)(t^2-q^2).
 \tag{2}
$$
Reflection exchanges the outer gaps. The proof bounds $|J|$ by the sum of the absolute values of its integrals over the two exterior rays and the three intervening intervals. This discards interference between pieces, yet retains enough cancellation within each piece to prove (1).

### 2.1. Exterior rays

At either extreme root use the three distances $A,B,C$ to the other roots, in increasing order. On the right, with the phase at the root subtracted, the phase at displacement $z$ is
$$
 G(z)=ABCz^2/2+(AB+AC+BC)z^3/3+(A+B+C)z^4/4+z^5/5.
$$
On the left the corresponding phase at displacement $-z$ is $-G(z)$. Rotate to $z=(1+2i/3)x$ on the right, and its conjugate on the left. The connecting arcs vanish as their radius $R$ grows. Indeed the rotation angle $\alpha=\arctan(2/3)<\pi/5$, all coefficients are nonnegative, and $\sin(5\theta)\ge c_0\theta$ on $0\le\theta\le\alpha$ for some $c_0>0$. Each exterior absolute value is bounded by
$$
 \frac{\sqrt{13}}3\int_0^\infty e^{-Q(x)}\,dx,\quad
 Q(x)=\frac23ABCx^2+\frac{46}{81}(AB+AC+BC)x^3
 +\frac{10}{27}(A+B+C)x^4+\frac{122}{1215}x^5.
 \tag{3}
$$
This bound decreases with every gap, so the lower corner of a gap box suffices.

For the quadrature in `tail` choose dyadic $s$ satisfying $Q(s)\le1\le Q(2s)$. Use the trapezoid rule on $[0,8s]$ with step $s/32$ and overcount the last half endpoint. Let $Q(\lambda)=1$ and $f=e^{-Q}$. Integration by parts gives
$$
 \int_0^\infty |f''|\le 2\int_0^\infty Q'' e^{-Q}
 \le 2\left(Q'(\lambda)+\frac4\lambda\int_\lambda^\infty Q'e^{-Q}\right)
 \le \frac{18}{s}.
$$
Here $Q''\le4Q'/x,\ \lambda Q'(\lambda)\le5$. The trapezoid error is at most the squared step times $\|f''\|_1/8$, by the interpolation error kernel on each subinterval. Past $8s$ use $Q(x)\ge(x/(2s))^2$, giving a tail at most $s e^{-16}/4 < 2^{-24}s$. At a nonnegative lower bound $v$ for $Q$, the code uses $(1+v/65536)^{-65536}\ge e^{-Q}$ with outward rounding. At a negative lower bound it uses one.

### 2.2. Intervals between roots

Let the chosen gap have length $h$. Parameterize it by $x\in[0,1]$ measured from the outermost root for either outside gap and from the left endpoint for the middle gap. The distances to the two other roots have endpoint values $(p,q)$ and $(r,s)$ in this coordinate. These letters are local to this paragraph. For the outside gap with adjacent gap $a_0$ and far gap $b_0$ the pairs are
$(a_0+h,a_0),(a_0+b_0+h,a_0+b_0)$.
For the middle gap with left and right gaps $a_0,b_0$ they are
$(a_0,a_0+h),(b_0+h,b_0)$.
After a constant shift and possible conjugation the interval amplitude has modulus $h|A(c)|$, where
$$
 \begin{split}
 A(c)&=\int_0^1 e^{i\phi_c(x)}dx,\qquad \phi_c(x)=\sum_{j=1}^3 c_j F_j(x),\\
 (c_1,c_2,c_3)&=h^3(pr/20,(ps+qr)/30,qs/20),\\
 F_j(0)&=0,\qquad F_j'(x)=5\binom4j x^j(1-x)^{4-j}.
 \end{split}
 \tag{4}
$$
Indeed the derivative of the unsigned phase change is $h^3x(1-x)[p(1-x)+qx][r(1-x)+sx]$. Each $F_j$ increases from zero to one. Each coefficient is nondecreasing in every gap. Denote the total phase length by $T=\sum c_j$, and use subscripts $-,+$ for the lower and upper corners.

**Short phase length.** When $T_+\le3<\pi$,
$$
 |A(c)|^2=\int_0^1\!\int_0^1
 \cos(\phi_c(x)-\phi_c(y))\,dx\,dy\le |A(c_-)|^2.
$$
Every absolute phase difference is at least its lower-corner value and at most three. This bound keeps the cancellation of the interval even when the box is wide.

**Intermediate phase length.** Use $m=(c_++c_-)/2$ and center each phase by subtracting half its total. Since $|F_j-1/2|\le1/2$, the centered phases differ by at most $(T_+-T_-)/4$. Thus
$$
 |A(c)|\le |A(m)|+(T_+-T_-)/4.
 \tag{5}
$$
The code uses this when the short estimate does not apply, $T_+\le32$ and $T_+-T_-\le4$. Both bounds are multiplied by $h_+$. The trivial bound $h_+$ is always available for a bounded gap.

**Long phase length, including unbounded boxes.** Suppose $T_-\ge4$. For actual gaps, change from spatial distance to phase distance $v\in(0,T)$. The measure has density $w(v)=1/|P'|$. In the spatial variable $\log|P'|=\sum_k\log|x-r_k|$ is strictly concave between roots and tends to minus infinity at both ends. Thus every superlevel set of $w$ consists of end intervals or the whole interval. On an interval of length $\ell$ the absolute integral of $e^{iv}$ is at most $\min(\ell,2)$. For a superlevel set this bounds its absolute integral by the measure of its intersection with $[0,2]\cup[T-2,T]$, since $T\ge4$. Integrate in the level parameter by the layer-cake identity and Fubini, using $\int w=h$. The resulting bound is the sum of the **spatial lengths** needed to accumulate two radians at the two ends.

At a fixed spatial distance $u$ from either endpoint, up to the lower-corner gap length, all four root distances are nondecreasing in the gaps. The two endpoint distances are $u,h-u$, and the other distances are sums of these with adjacent gaps. Thus the two spatial lengths are bounded above at the lower corner, even when some gap has no upper limit. The routine `width` uses twelve bisections for $\phi_{c_-}(x)=2$, retaining an upper endpoint only on a certified comparison, and multiplies by the lower-corner gap length. Even if an inconclusive comparison moves the lower endpoint past the true crossing, the right endpoint remains an upper bound because it starts at one and can only be decreased when the new bound is certified. Reversing the coefficients gives the other end because $1-F_j(1-x)=F_{4-j}(x)$. The argument also allows lower-corner coincidences of roots by continuity whenever $T_-\ge4$.

## 3. Finite quadrature for (4)

Composite Simpson quadrature with $N=32$ for $T\le4$, otherwise $N=128$, gives a bound on $|A|$ by the modulus of the quadrature plus
$$
 \frac{u^4+6u^2v+3v^2+4uw+z}{180N^4},\qquad
 (u,v,w,z)=(3T,20T,120T,360T).
$$
Indeed these numbers bound the first four derivatives of $\phi_c$ in modulus. For the first derivative each quartic Bernstein polynomial in (4) has maximum at $j/4$ and is at most $27/64$. For the next three derivatives use first, second and third finite differences of its Bernstein coefficients, bounded respectively by $1,2,3$, and the falling factorials of four. The numerator bounds the fourth derivative of $e^{i\phi_c}$ in modulus. The usual real Simpson error estimate applies after projecting the complex error onto its own direction. The grid nodes are dyadic.

## 4. Trial value and concavity

Let $J_k=\int_{\mathbb R+i/4} z^k e^{iP(z)}\,dz$. Then
$$
 I_{bb}=-\tfrac12 D,\qquad
 D=\operatorname{Re}(\overline{J_0}J_4)-|J_2|^2.
 \tag{6}
$$
We compute $J_0,J_2,J_4$ by a shifted trapezoid rule, following the idea in ZC §9 with a different grid. For $z=x+iu,\ r=|x|,\ 1/8\le u\le3/8$, throughout $K$,
$$
 -\operatorname{Im}P(z)=u[-r^4+(2u^2-a)r^2-bx-c+au^2/3-u^4/5]
 \le u(-r^4+5r^2+1).
$$
For $r\le4$ the integrand is bounded by $5^4 e^3$. For $r\ge4$ it is bounded by $(r+1)^4 e^{-r^4/12}$, with logarithmic derivative below $-1$. Thus the absolute integral on each such horizontal line is less than $200000$. Shifting up or down by $1/8$ bounds its Fourier transform at frequency $\xi$, in cycles per unit length, by $200000 e^{-2\pi|\xi|/8}$. Poisson summation for the rapidly decaying integrand gives error at most $400000/(e^{16\pi}-1)$ for infinite trapezoid step $1/64$. On the quadrature line $u=1/4$, the tail bound improves to $(r+1)^4 e^{-r^4/6}$ for $r\ge4$. The omitted samples beyond $|x|\le4$ contribute less than $1250e^{-42}$ by the decreasing integral test. The sum of both errors is below the $2^{-24}$ padding on each real and imaginary component in `moments`.

At $(a,b,c)=(-3.390625,0,1.22265625)$ the real part of $J_0$ exceeds $3.90523136>\tau$. The routine `curvature` bisects all three coordinates of the nonnegative-$b$ half of $K$ until the lower bound in (6) is positive. It covers the entire half box in 5664 leaves, with $D>0.0089$ in every leaf. Symmetry covers the other half. In particular $I$ is strictly concave in the single variable $b$ on every such segment, which suffices here.

## 5. Exhaustion and arithmetic

The cover starts from all eight products of $[0,8]$ and $[8,\infty)$. The lower endpoint 8 in `visit` denotes a whole ray. Only finite coordinates are bisected. With common dyadic side length in the finite coordinates, a first lower endpoint strictly below the third means $g_1\le g_3$ throughout that product, so reflection permits skipping it. Ties on common faces are covered by the reflected products, and equal gaps can always be assigned identical dyadic intervals.

For a bounded product the code first tests inclusion in $K$ by interval evaluation of (2). Otherwise it adds both bounds (3) and the three bounds in §2.2. In products with unbounded coordinates only the long-phase and trivial finite-gap bounds are used for the interior pieces. Every infinite gap has lower endpoint 8, enough for $T_-\ge4$ on its own interval by (4). Every product whose sum is below $\tau$ is excluded. All other products are subdivided. Exceeding the depth limit aborts verification.

On the recorded run the terminal counts were 1505 by symmetry, 5160 by inclusion in $K$, and 41328 by the amplitude bound. The largest excluded upper bound was below $3.905022<\tau$, with maximum depth eleven. This proves (1). In conjunction with §§1 and 4 it proves that every global maximum has $b=0$.

The checker uses real intervals and rectangular complex intervals. Its assumptions are IEEE 754 binary64 arithmetic with correctly rounded basic operations and square root, nearest rounding, gradual underflow, and the specified build flags. No transcendental function library enclosures are needed.

- `up` pads a rounded result $x$ by $2^{-50}|x|+2^{-95}$, rounded in binary64, and `dn` uses negation. This dominates the two rounding errors of the original operation and the final addition, each at most about $2^{-53}|x|$ in the normal range. More explicitly, writing $u=2^{-53}$, the computed positive pad is at least $(1-u)(8u|x|+2^{-95})$. The addition loses at most $u(|x|+\mathrm{pad})+2^{-1075}$, leaving more than the original error $2u|x|+2^{-1074}$. Very small or subnormal products in the pad are harmless because of the absolute term. The alternative `ONE_ULP` build directly takes the adjacent representable number in the outward direction. Both builds check for invalid, overflow and division-by-zero exceptions.
- `init` encloses $e^{ik/64}$ by Taylor degree 19 at $ik/32768$, $0\le k/32768\le5/8$, with component error at most $1/20!<2^{-60}$, and nine squarings. Negative indices use conjugation. For the residual real interval $r=x-k/64$, `phase` uses $1+ir-r^2/2$ with component error $\max |r|^3/6$. Any chosen table index in range works.
- `realexp` uses Taylor degree 13 at an argument divided by 256, checked to have modulus at most $1/2$, then eight squarings. The series error before squaring is at most $2(1/2)^{14}/14!<2^{-49}$.
- All comparisons used for exclusion are made on bounds. All dyadic subdivisions, grid coordinates and threshold constants are exact. The displayed decimals summarize the checks.

Run `python3 -B check.py --both` with Python 3 and g++ on Linux or WSL to reproduce both builds. The two runs share the analytic estimates and subdivision algorithm. This is an interval computation with inspectable source, without formal proof-assistant verification.

## 6. Returning to the walk

For completeness, this is the localization argument of ZC §§2–5 in the conventions of the question. Set $\epsilon=(6/n)^{1/5}$ and define
$$
 U=(8\sin k-\sin2k)/6,\quad V=5/4-4\cos k/3+\cos(2k)/12,\quad W=(2\sin k-\sin2k)/3.
$$
Up to constants the following are admissible phases for arbitrary real controls.
$$
 \Phi=n(k-U)+aW/\epsilon^3+bV/\epsilon^2+cU/\epsilon .
 \tag{7}
$$
Here $1-U'=\frac23(1-\cos k)^2$, $V'=U$, and the leading terms of $k-U,W,V,U$ are respectively $k^5/30,k^3/3,k^2/2,k$. The integral of $e^{i\Phi}$, divided by $2\pi\epsilon$, tends to $F$ locally uniformly in the controls. On $|k|\le L\epsilon$ this follows by scaling and Taylor expansion. On the complement, for fixed bounded controls and sufficiently large $L$, the main derivative dominates and is bounded below by a constant times $\epsilon^{-5}k^4$. Since $\Phi''$ has at most four zeros per period, the monotone first derivative estimate bounds the tail after division by $\epsilon$ by $O(L^{-4})$. The canonical tail obeys the same bound. Consequently the trial point in §4 gives a positive lower bound for $P_n^*/\epsilon^2$.

Take any asymptotically optimal sequence, and work along an arbitrary subsequence. Normalize the phase by $N=\max(n,|z_1|,|z_2|)$, passing to convergent normalized coefficients. The limiting derivative is a nonzero trigonometric polynomial of degree at most two. Without a quadruple zero the finite-subdivision oscillatory estimate from §1 would bound the original amplitude by $O(N^{-1/4})=o(\epsilon)$, a contradiction. A quadruple zero, translated to zero, forces the derivative to be a multiple of $(1-\cos k)^2$, by multiplication by $e^{2ik}$ and root counting. Its nonzero mean gives a positive limiting $n/N$. Thus the phase divided by $n$ converges up to constants to $k-U$. Since the limiting fifth derivative is nonzero at zero, a further translation tending to zero puts the fourth derivative exactly at zero. The two sine modes and the single allowed cosine combination then give (7), with
$$
 \epsilon^2 a\to0,\qquad \epsilon^3 b\to0,\qquad \epsilon^4 c\to0 .
$$

If the controls escaped, take a subsequence with $\rho\to\infty$ as in §1. Then $\epsilon\rho\to0$. On $|k|\le L\epsilon\rho$, put $k=\epsilon\rho t$ and divide the phase by $\rho^5$. Along a further subsequence this converges through five derivatives to a normalized quintic as in §1, which yields $O_L(\rho^{-1/4})$ for the amplitude divided by $\epsilon$ there. On the rest of the period the three derivative errors in (7) together are bounded by a constant times
$$
 \rho^2\epsilon^{-3} k^2+\rho^3\epsilon^{-2}|k|+\rho^4\epsilon^{-1}.
$$
Choosing $L$ large makes the main derivative dominate. The same monotone estimate now gives $O_L(\rho^{-4})$ after division by $\epsilon$. This would contradict the trial value. The controls therefore have a convergent subsequence. By the compact-control limit and comparison against every fixed trial in (7), its limit maximizes $|F|^2$.

Finally write the harmonics of $\Phi-nk$ as $u_j\cos(jk)+v_j\sin(jk)$. Then $u_1=-4b/(3\epsilon^2)$, $u_2=b/(12\epsilon^2)$, $v_1=-4n/3+O(\epsilon^{-3})$, $v_2=n/6+O(\epsilon^{-3})$. Translating by $-b\epsilon^3/6+O(\epsilon^5)$ to cancel the first cosine coefficient leaves the second cosine coefficient $-b/(4\epsilon^2)+O(1)$. Its absolute value divided by the second harmonic magnitude is $\Delta$, since the first harmonic is purely sine. Hence
$$
 n^{3/5}\Delta=6^{3/5}|b|/4+O(\epsilon^2).
$$
The limiting $b$ is zero by (1) and (6). Every subsequence admits this extraction, so $n^{3/5}\Delta\to0$ for the full sequence.
