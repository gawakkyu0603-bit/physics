# A contrast-dependent obstruction to sharp neutral coatings

**Yohtaro Soga** (Independent researcher)

## 1. A necessary excess

For [PC-91060, proposal #9405](https://github.com/OpenRSI-Foundation/physics-commons/issues/9405) define
$$
 L_N=2H_N-H_{2N},\quad A_N=\frac{N}{2N-1},\quad
 B_N=\frac{N^2}{(2N-1)(2N-3)}\qquad(N\ge2).
$$
Zhang and Cui [ZC] established the integrated-cost bound $S\ge L_N$ and exhibit a trial excess below $0.01653$ at $N=40$. I prove the following additional restriction for **every** finite neutral coating of order $N\ge2$, at all $x>0$. Here $K$ bounds both the conductivity and resistivity, $S=\int_0^1(\sigma+\sigma^{-1})\,dt/2$ in log radius, and $D=S-L_N$.
$$
 \boxed{\left(A_N+2x^2D\right)\left(2D+B_N/x^4\right)
       \ \ge\ \frac{1}{3K^2}.} \tag{1}
$$
In particular $C_N>L_N$, including at the infimum. The asymptotic consequence is
$$
 \liminf_{N\to\infty}K_N^2(C_N-L_N)\ge\tfrac13,\qquad
 \liminf_{N\to\infty}(\log N)^2(C_N-L_N)\ge\tfrac1{12}. \tag{2}
$$
This rules out convergence faster than the inverse square of the logarithm. Whether the excess vanishes remains open.

The proposal already includes the transfer representation, polynomial approximation, spectral cost and comparison for stable factors. The steps added here retain a quantitative convexity remainder, test two Poisson kernels against it and use a differential inequality for the impedance at the inner boundary.

## 2. Spectral error budget

Let $P,Q$ denote the sums of the first and second columns of the exact outward transfer from $t=0$ to $1$ for
$$
 u'=z v/\sigma,\qquad v'=z\sigma u .
$$
Neutrality gives $P(-j)=0$ for $1\le j\le N$. Write
$$
 w(y)=|P(iy)|^{-2},\qquad
 w_N(y)=\prod_{j=1}^N\frac{j^2}{j^2+y^2},\qquad \psi(v)=v-1-\log v .
$$
Then
$$
 D\ \ge\ \frac1\pi\int_0^\infty w_N(y)\psi(w(y)/w_N(y))\,\frac{dy}{y^2}. \tag{3}
$$
Here is the passage from [ZC, §§2–5] to (3). Use their shear-product polynomials $P_m,Q_m$, normalized at zero, with $w_m=|P_m(iy)|^{-2}$. Their spectral formulas give
$$
 D=\frac1\pi\int_0^\infty
 \left[w_N\psi(w_m/w_N)+(1-w_N)\log(w_N/w_m)\right]\frac{dy}{y^2}.
$$
These are the same cost formulas as in the proposal with the convexity remainder shown explicitly. In the second term, each normalized stable linear or real conjugate-pair factor of $P_m$ contributes nonnegatively to the weighted log integral before subtracting the reference polynomial. Indeed its squared modulus minus one is either nonnegative or changes sign once from negative to positive. Its unweighted log integral against $dy/y^2$ is positive by the log formula of [ZC, §3]. Weighting by the increasing $1-w_N$ preserves nonnegativity.

Retain just the factors near $-1,\ldots,-N$, using disjoint small conjugation-invariant disks containing no other zeros of $P$. Local uniform convergence and Rouché's theorem give the limits $(1+z/j)^{d_j}$ with $d_j\ge1$. Their log integrals converge by dominated convergence since the roots stay in compact sets strictly to the left of the imaginary axis, with uniform $O(y^2)$ behavior of the paired logs near zero and $O(\log(2+y))$ at infinity. One copy of each limiting factor accounts for the entire reference subtraction. Thus the second integral has nonnegative lower limit. Fatou's lemma on the first term proves (3). The identity $\Re(\bar u v)=0$ along the imaginary axis for initial data $(1,0)$ and invertibility ensure $P(iy)\ne0$.

For a finite layered coating $m(z)=Q(z)/P(z)$ is bounded analytic in the right half-plane, including bounded continuous boundary values on the imaginary axis. To see the bound, impose the terminal condition $v(1)=-u(1)$ and transport inward. With $p=-v$ the ratio $u(0)/p(0)$ is $m(z)$. In each layer of conductivity $k$ use the reflection variable $(ku-p)/(ku+p)$. It starts strictly inside the disk at the outer end and is multiplied by $\exp(-2zh)$ across thickness $h$ inward. Changing $k$ is a fixed real disk automorphism. After finitely many layers all values remain in a compact subdisk for $\Re z\ge0$, giving the assertion. The determinant and parity give $\Re m(iy)=w(y)$ as in [ZC, §2]. Hence the half-plane Poisson formula yields, for $s=x^2>0$,
$$
 g(s):=x m(x)=\frac2\pi\int_0^\infty\frac{s}{s+y^2}w(y)\,dy,\qquad
 g'(s)=\frac2\pi\int_0^\infty\frac{y^2}{(s+y^2)^2}w(y)\,dy .
$$
Boundedness of $w$ justifies differentiation locally at positive $s$.

## 3. Two tests of the error

For $0\le h<1$, $\psi(v)\ge hv+\log(1-h)$ by minimizing over $v>0$. Use $h=y^2/(s+y^2)$ in (3). The bound $-\log(1-h)\le y^2/s$ gives
$$
 g(s)\le 2sD+A_N .
$$
Here $\frac2\pi\int_0^\infty w_N\,dy=A_N$ by [ZC, §§4–5]. Now take $h=y^4/(s+y^2)^2$. Since $-\log(1-h)\le h/(1-h)\le y^4/s^2$,
$$
 g'(s)\le 2D+B_N/s^2.
$$
Indeed $\frac2\pi\int_0^\infty y^2w_N\,dy=N^2(A_{N-1}-A_N)=B_N$, using the same formula with $A_1=1$.

## 4. A differential restriction at the insulating end

Consider again the auxiliary inward solution, for real $x>0$, normalized by $u(0)=1$. With $p=-v$ it satisfies
$$
 u'=-xp/\sigma,\qquad p'=-x\sigma u,\qquad p(1)=u(1),\qquad Y=p(0)=1/m(x).
$$
In these equations primes on the state variables denote spatial derivatives. Both components stay positive by inward propagation from positive equal terminal values. Thus $u\le1$. Integration by parts gives
$$
 F(s)=Y/x=1/g(s)
 =\int_0^1\left(\sigma u^2+s^{-1}\sigma (u')^2\right)dt+u(1)^2/x .
$$
The right side is stationary in $u$ for variations vanishing at zero. This follows from $(\sigma u')'=s\sigma u$, flux continuity and $\sigma u'(1)=-xu(1)$. The solution varies smoothly with $s>0$ by finite matrix multiplication and normalization. Therefore
$$
 -F'(s)=\frac1{x^2}\int_0^1\frac{p^2}{\sigma}\,dt+\frac{u(1)^2}{2x^3}.
$$
Since $-p'=x\sigma u\le x\sigma$ and $1/\sigma\ge\sigma/K^2$,
$$
 -F'(s)\ge \frac{Y^3-u(1)^3}{3x^3 K^2}
               +\frac{u(1)^2}{2x^3}\ge\frac{F(s)^3}{3K^2}.
$$
The last step uses $u(1)\le1$ and $K\ge1$. Thus $g(s)g'(s)\ge1/(3K^2)$. Combining this with §3 gives (1).

## 5. Consequences

Since $0\le D\le(K+K^{-1})/2-L_N$, replacing $D$ by the upper endpoint in (1) preserves the inequality. Taking feasible contrasts down to $K_N$ gives (1) with $K_N$ and $D_N=C_N-L_N$. Vanishing $D_N$ is impossible by taking $x$ large. Put $x=K_N^{2/3}$ and $q=K_N^2D_N$. Then
$$
 (A_N+2qK_N^{-2/3})(2q+B_N K_N^{-2/3})\ge1/3 .
$$
As $K_N\to\infty$ by the lower bound in [ZC], every finite subsequential limit of $q$ is at least $1/3$. The two-sided leading estimate $K_N\sim2\log N$ of [ZC] gives (2).

For example the trial of [ZC, §12] implies $K_{40}<7.075$. Using (1) at $x=4$ gives $D_{40}>0.00458$ by rational comparison. This complements the upper bound $D_{40}<0.01653$ in that note.

## 6. Sharper finite comparison

The following refinement arose in independent internal review. Put
$$
 G(r)=\frac2\pi\int_0^\infty\frac{r^2}{r^2+y^2}w_N(y)\,dy
 =\sum_{j=1}^N b_j\frac{jr}{r+j},\qquad
 b_j=\prod_{k\ne j,\,1\le k\le N}\frac{k^2}{k^2-j^2}.
$$
This follows by partial fractions in $y^2$ and integration, including coincident parameters by continuity. For the first test use $\log(1+q)\le q-q^2/[2(1+q)]$, $q=y^2/s$, by differentiation. In the second test retain $h/(1-h)=y^4/[s(s+2y^2)]$. Integrating as in §3 gives
$$
 g(s)\le 2sD+\frac{A_N+G(x)}2,\qquad
 g'(s)\le 2D+\frac{A_N-G(x/\sqrt2)}{2s}.
$$
Use $N=40$, $x=7/2$ and the upper estimate $7.075$ for $K_{40}$ from §5. Decreasing the argument $x/\sqrt2$ to $707x/1000$ increases the right side since $G$ increases by its integral formula. At $D=0.00474$, the product of these two upper estimates times $3(7.075)^2$ lies strictly between $0.9991$ and $0.9992$ by rational substitution (check.py). It must reach at least one for the actual excess, by §4 and passage to the infimum. Hence
$$
 0.00474<C_{40}-L_{40}<0.01653 .
$$

## References and verification

- [ZC] X. Zhang and Z. Cui, [The conductivity cost of neutral coatings](https://github.com/DelicateNorman/neutral-coating-contrast/blob/21635d2a6edbb0ca807dea9f2ebd88e0b2105106/proof.tex), §§1–5 and 10–12, linked in [#9405](https://github.com/OpenRSI-Foundation/physics-commons/issues/9405).
- The companion calculation checks the elementary moment, test-function and finite-order arithmetic. The inequalities for the continuum system are proved analytically. OpenAI Codex assisted with research, proof development, writing and verification.
