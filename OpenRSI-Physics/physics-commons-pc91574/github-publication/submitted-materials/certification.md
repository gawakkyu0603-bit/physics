# Certified evaluation of the constant

This supplies an algorithm for the characterization in [Eq. (1)](proof.md). It uses finite rational tests, possibly very large ones. Its termination for every requested tolerance is part of the argument. We distinguish the two directions because a feasible sandwich may touch both bounds at the origin.

For a rational $c>0$ we describe two certificate searches.

* The lower search certifies $C>c$ and succeeds whenever $C>c$.
* The upper search certifies $C\le c$ and succeeds whenever $C<c$.

Run all searches at rational $c$ in parallel by successive finite stages. Start with the proved bounds $0\le C\le9/8$ and keep the strongest certified endpoints. For any positive rational tolerance stop when the interval is shorter. Strict rational comparisons exist as close to $C$ as desired on both sides. The behavior of either search at equality is immaterial.

## 1. Lower certificates by finite linear systems

Try positive rational $u$ with $v=u+2c$. If $C>c$, some real $u_0$ has $V(u_0)>u_0+2c$. Since $V$ is nondecreasing, any sufficiently close rational $u>u_0$ still has $V(u)>v$. It suffices to detect nonexistence of a sandwich at each fixed rational pair.

Write $F(z)=\sum_{j\ge0}a_j z^j$. The coefficients are real, $a_0=1$, odd coefficients vanish, and Cauchy's estimate on the circle of radius $j$ gives
$$
 |a_j|\le (8/j)^j\qquad(j\ge1).
$$
At stage $m$ consider coefficients through degree $m$. For each sample point with rational real and imaginary parts choose a fixed rational $R\ge\max(1,|z|)$. If $q=8R/(m+1)<1$, the tail at the point is bounded by
$$
 E_m(R)=q^{m+1}/(1-q).
$$
Use the first $m$ tests of each of the following enumerations, skipping a test while $q\ge1$.

* For rational real $s$ impose $g_u(s)\le F(s)\le g_v(s)$ on the partial sum, relaxing each side outwards by $E_m(R)$.
* For rational complex $z,\lambda$ with $|\lambda|\le1$ impose $\operatorname{Re}(\lambda F(z))\le e^{2|\operatorname{Im}z|}$ on the partial sum, relaxing the upper bound by $E_m(R)$. Here $z$ is unrestricted and the condition on the modulus concerns $\lambda$ alone.

Round the square roots and exponentials outwards by at most $1/m$ using rational arithmetic. Bisection for square roots and the exponential series with a geometric tail after its ratios drop below $1/2$ suffice. The resulting finite rational linear system includes the coefficient constraints. Infeasibility can be checked, for example, by eliminating one variable at a time by all pairs of lower and upper bounds.

A feasible entire function supplies feasible truncations. Conversely, if arbitrarily large stages have feasible coefficient lists, extend those lists by zeros and extract a coordinatewise convergent subsequence by the fixed coefficient bounds. The bounds give locally uniform absolute convergence of the limiting series and locally uniform convergence along this subsequence. Each fixed sample constraint passes to the limit. Density and continuity give the real sandwich and the full complex growth bound. This proves that failure of a sandwich always has a finite certificate.

## 2. Explicit functions for the upper search

A certificate for a rational interval $[l,h]$, $0\le l<h$, uses a rational $v>h$ with $v-l\le2c$ and a single $F\in\mathcal E$ with $g_h\le F\le g_v$. It then gives $V(u)-u\le2c$ for every positive $u$ in that interval. By (4) of the proof with $\delta=2c$, it suffices to cover $[0,U(2c)]$ by finitely many certified intervals.

Enumerate the following functions with rational parameters. Write
$$
 K_R(s)=\left(\frac{\sin(s/R)}{s/R}\right)^2,\qquad
 G(s)=d\frac{\operatorname{Si}(s)}s,\qquad
 \operatorname{Si}(s)=\int_0^s\frac{\sin t}{t}\,dt,
$$
$$
 Q(s)=\sum_{j=0}^k b_j\cos(\lambda_j s),\qquad
 F(s)=K_R(s)Q(s)+(1-K_R(s))G(s).
 \tag{6}
$$
Take $R>0$, $d>0$, $\lambda_j\ge0$, $\sum b_j=1$, and $\max(1,\lambda_0,\ldots,\lambda_k)+2/R<2$. Removable singularities are filled by continuity. These are even entire functions. The growth of $G$ is bounded by $d e^{|\operatorname{Im}s|}$ by writing $\sin t/t=\int_0^1\cos(rt)\,dr$ and integrating along a segment. The analogous bound for $K_R$ has exponent $2/R$. Once the inequalities on the real line are verified, $F$ belongs to $\mathcal E$ by the growth observation in the proof.

Here are finite tests that succeed whenever
$$
 \sqrt h<d\pi/2<\sqrt v,\qquad
 \frac{F(s)-g_h(s)}{s^2}>0,\qquad
 \frac{g_v(s)-F(s)}{s^2}>0
 \quad(s\in\mathbb R)
 \tag{7}
$$
with continuous values at zero.

**Tail.** Put $M=\sum|b_j|$. For $s\ge N>0$,
$$
 \left|sF(s)-d\pi/2\right|
 \le \frac{2d+R^2 M}{N}
       +\frac{R^2d}{N^2}\left(\frac\pi2+\frac2N\right),
 \qquad
 0\le\sqrt w-sg_w(s)\le\frac{w^{3/2}}{2N^2}.
$$
Indeed $|\operatorname{Si}(s)-\pi/2|\le2/s$ by integration by parts. For the limiting integral one may insert $e^{-\epsilon t}$, use $\sin t/t=\int_0^1\cos(rt)\,dr$ and integrate to obtain $\arctan(1/\epsilon)$. The tail is bounded by $2/s$ uniformly in $\epsilon>0$ by monotonicity of $e^{-\epsilon t}/t$. Use $K_R(s)\le R^2/s^2$ for the displayed estimate. Increase integer $N$ and rational precision until these bounds certify the two inequalities on $[N,\infty)$. For instance the alternating series for $4\arctan(1)$ encloses $\pi$.

**Compact interval.** On $[0,N]$ verify strict positivity of both divided differences in (7) by rational interval subdivision. The following formulas avoid subtracting nearly equal quantities at zero. Use
$$
 \frac{F-1}{s^2}=K_R\,\frac{Q-1}{s^2}
                    +\frac{1-K_R}{s^2}(G-1),\qquad
 \frac{1-g_w}{s^2}=\frac{1}{\sqrt{w+s^2}(\sqrt{w+s^2}+\sqrt w)}.
$$
Expand each cosine in $Q$ after subtracting its constant term. Use
$$
 K_R(s)=\sum_{j\ge0}\frac{2(-1)^j(2s/R)^{2j}}{(2j+2)!},
 \qquad
 G(s)=d\sum_{j\ge0}\frac{(-1)^j s^{2j}}{(2j+1)(2j+1)!}.
$$
For $(1-K_R)/s^2$ omit the constant term, negate and lower powers by two. The tails admit rational bounds from the first omitted absolute majorant at $N$ times two once the majorant ratios are at most $1/2$ thereafter. Use interval arithmetic on the truncated polynomials, add the tails and enclose the positive square roots by rational bisection. Try all truncation orders, precisions and uniform mesh sizes by increasing finite stages. Strict positivity on the compact interval ensures success. Indeed first make the uniform truncation and arithmetic errors small compared with the positive minimum. For fixed truncations, interval overestimation on the finite expressions tends to zero with the mesh size and increased precision.

## 3. Completeness of the upper search

We show that the explicit family is sufficiently rich. Suppose
$$
 0<h<u_1\le v_1<v,\qquad
 g_{u_1}\le F_0\le g_{v_1},\qquad
 |F_0(z)|\le e^{\tau|\operatorname{Im}z|}\quad(\tau<2),
$$
where $F_0$ is even, entire and real on the real line. There is a function (6) satisfying (7).

Choose positive rational $d$ so that $\sqrt h<d\pi/2<\sqrt v$. Then $G$ lies strictly between $g_h$ and $g_v$ for all sufficiently large $|s|$. The margins on either side of $F_0$ are bounded below by a positive constant times
$$
 m(s)=\frac{s^2}{(1+|s|)^3}.
$$
Indeed the differences $g_{u_1}-g_h$ and $g_v-g_{v_1}$ have strictly positive ratios to $m$ both at zero by Taylor expansion and at infinity by their leading terms. The same margin estimate holds for $G$ outside some fixed compact interval.

Choose $\beta$ with $\max(1,\tau)<\beta<2$. For sufficiently large rational $R$ with $\beta+2/R<2$, the function $K_RF_0+(1-K_R)G$ still has two-sided margins at least $\eta m(s)$ for some $\eta>0$. Outside that compact interval this follows by convex combination. Inside, $1-K_R(s)=O(s^2/R^2)$ uniformly, so the change from $F_0$ is small relative to $m(s)$.

We next approximate $F_0$ by even trigonometric polynomials $Q$ with rational coefficients and rational frequencies at most $\beta$, $Q(0)=1$, and $|Q(s)|\le2$ on all of $\mathbb R$. They can be chosen converging locally uniformly with their first two derivatives. To prove this, apply Section 2 of the proof on $[-L,L]$ for integers $L\to\infty$ with degree at most $\lfloor\beta L\rfloor$. Compose the approximating even polynomial with $L\sin(s/L)$. On the real axis its modulus is at most $1+o(1)$ and it converges to $F_0$ on compact intervals. Its frequencies are integer multiples of $1/L$ bounded by $\beta$, and evenness gives a cosine expansion. Round its finitely many coefficients to rationals with total error tending to zero and correct the constant term to give value one at zero. These polynomials have modulus at most two on the real axis for large $L$. The growth observation applied to half of each polynomial gives a common bound $2e^{\beta|\operatorname{Im}z|}$. Normal family compactness and uniqueness from the real limit now give locally uniform complex convergence and convergence of derivatives.

Replacing $F_0$ by such a $Q$ inside the mixture preserves strict margins. For fixed $R$, the change is at most $3R^2/s^2$ for large $|s|$, which is less than $\eta m(s)/2$ beyond a fixed threshold independent of $Q$. On the remaining compact interval it is at most $s^2\sup|Q''-F_0''|/2$ since the values and first derivatives at zero agree. This is less than $\eta m(s)/2$ for sufficiently accurate approximation, away from zero, with the corresponding strict inequalities after division at zero. This proves the claimed existence.

Finally let $c>C$. Partition $[0,U(2c)]$ into finitely many rational intervals $[l,h]$ of length strictly less than $2(c-C)$. For each choose $u_*>h$ sufficiently close to $h$ that
$$
 V(u_*)\le u_*+2C<l+2c.
$$
Take an attaining function for $V(u_*)$ and evaluate it at $rs$, $r<1$ sufficiently close to one. This gives exponent $\tau=2r<2$ and bounds with $u_1=u_*/r^2>h$ and $v_1=V(u_*)/r^2<l+2c$. Choose a rational $v$ strictly between $v_1$ and $l+2c$. The construction above gives a finitely certifiable function (6) for this interval. Enumerating all rational intervals and candidates with all finite test parameters eventually finds a finite cover, which can be checked with rational comparisons. The enumeration does not require knowing $C$, the minimizing functions or any convergence rates. This finishes the certified evaluation argument.
