# Two or three neutral sites at every period

**Theorem 3.** The comparison for [PC-91553](https://github.com/OpenRSI-Foundation/physics-commons/issues/15693) is strict outside translations of $B_{T,k}$ whenever $T-k\le3$. This holds for all admissible periods.

The cases of at most one hole are immediate. Use the notation of [the second proof](holes.md), but now work at the specific parameter $\lambda=\lambda_B=\rho(P_{BB})\in(0,1)$ with no large-period approximation. Write $R=(\lambda I-P)^{-1}$. It exists because $p(1)=1$, $p(-1)<0$, and nonreal roots of unity give nonreal multipliers. In particular $\det(\lambda I-P)<0$ by conjugate pairing.

For any hole set $H$ with complement $A$, Jacobi's complementary minor identity gives

$$
 \det(\lambda I-P_{AA})=\det(\lambda I-P)\det R_{HH}.
$$

If $\det R_{HH}>0$ then $\lambda_A>\lambda$, since the real characteristic polynomial at $\lambda$ is negative and is positive far to the right. For the balanced holes $\det R_{HH}=0$, and $R_{HH}$ has a positive null vector by the same extension of the Perron vector as in (7) of the second proof.

Put $a=(1-\lambda)/(1+\lambda)$ and $\beta=1-a^2$. The computation of (9) there is exact at all $0<\lambda<1$. Thus on the directed nonzero distances $1\le d<T$,

$$
 R_d=-\beta^{-d}f(d),\qquad
 f(d)=\frac{2}{(1+\lambda)^2}
 \left[
 \frac{2a\beta^{T-1}}{1-\beta^T}
 -\frac1\pi\int_0^\infty
 \frac{\sqrt s}{s+a^2}\frac{(\beta/(1+s))^d}{(1+s)(1-(1+s)^{-T})}\,ds
 \right].
 \tag{13}
$$

The function $f$ is strictly increasing and strictly concave on $d\ge0$ by the integral. Also $R_0=1/(1+\lambda)-f(0)$, and $R_d$ is strictly decreasing over the integer distances $0,\ldots,T-1$ by the separate negative pole and positive cut terms. Write $D=R_0$.

## 1. Two holes

We have $D>0$, since otherwise the matrix for the balanced holes could not annihilate a positive vector. Its two off-diagonal entries are then negative, so $f$ is positive at both central roundings of $T/2$. For any other unordered pair of gaps $d,T-d$ the larger gap still gives a positive value of $f$. If the smaller gives a nonpositive value, the product $f(d)f(T-d)$ is nonpositive. Otherwise strict concavity of $\log f$ on its positive interval shows that the product is strictly smaller than at the two central roundings. Thus $D^2-\beta^{-T} f(d)f(T-d)$ is strictly positive for unbalanced holes. This proves the claim for two holes.

## 2. Three holes

For $T\le14$ we invoke the finite certificate of [Zhang and Cui, §4](https://github.com/DelicateNorman/periodic-dyck-adsorption/blob/671e94659a0cc499d4d8e39bc13a0258c06354e3/proof.md). For $T\ge15$ we prove $f(1)>0$ below. It follows that all off-diagonal entries are negative, and again the balanced null vector gives $D>0$.

Let $d_1,d_2,d_3$ be the cyclic gaps between holes, with sum $T$. Expanding the determinant gives

$$
 \det R_{HH}
 =D^3-D\beta^{-T}\sum_{i=1}^3 f(d_i)f(T-d_i)
 -\beta^{-T}\prod_{i=1}^3 f(d_i)
 -\beta^{-2T}\prod_{i=1}^3 f(T-d_i).
 \tag{14}
$$

The function $f(d)f(T-d)$ is strictly concave on $[1,T-1]$ by the product rule, since $f>0$, $f'>0$ and $f''<0$. Both $\log f(d)$ and $\log f(T-d)$ are strictly concave there as well. Each sum or product in (14) is therefore maximized at the most equal integer gaps, strictly unless the three gaps differ by at most one. With three gaps all permutations of these roundings are cyclic shifts because at least two entries agree. Such gaps give balanced holes. The determinant vanishes for them and is strictly positive for all other configurations.

## 3. The sign at unit distance

First we bound $a$ for the balanced configuration. The lower bound by equal real gaps from ZC yields

$$
 \lambda\ge L(T/(T-3)),\qquad L(x)=\sum_{j\ge1}K(jx).
$$

The beta integral gives log convexity of $L$ by Hölder and $L(1)=1$. Also

$$
 -L'(1)=\frac2\pi\int_0^1 \frac{-u^{1/2}\log u}{(1-u)^{3/2}}\,du
 =4(1-\log 2).
$$

For the integral, integrate $-u\log u$ against the differential of $2\sqrt{u/(1-u)}$. The remaining integral is $2\int_0^1(1+\log u)\sqrt{u/(1-u)}\,du=\pi(2-2\log 2)$ by differentiating the beta integral at $(3/2,1/2)$, or by $u=\sin^2\theta$. Applying the supporting line to $\log L$ gives

$$
 a=\tanh(-\tfrac12\log\lambda)
 \le\frac{6(1-\log2)}{T-3}<\frac{37}{20(T-3)}=:a_*.
$$

For the last inequality it suffices to retain the terms through degree five in $2\operatorname{arctanh}(1/3)=\log 2$.

In (13) at $d=1$, divide the bracket by $\beta$. Bound the integral using $(1-(1+s)^{-T})^{-1}\le1+1/(Ts)$ by Bernoulli's inequality. The two resulting integrals without the $1/T$ factor in the second are

$$
 \frac1\pi\int_0^\infty\frac{\sqrt s}{(s+a^2)(1+s)^2}\,ds=\frac1{2(1+a)^2},
 \quad
 \frac1\pi\int_0^\infty\frac{ds}{\sqrt s(s+a^2)(1+s)^2}
 =\frac{2+a}{2a(1+a)^2}.
$$

These follow by $s=u^2$ and partial fractions. Multiplying by $aT$ gives the sufficient inequality

$$
 \frac{(T+1)a+2}{2(1+a)^2}
 < \frac{2T a^2\beta^{T-2}}{1-\beta^T}. \tag{15}
$$

The left side increases for $a\le a_*$ since $(T-3)-(T+1)a>0$. The right side decreases in $a$, as it equals $2T\beta^{T-2}/\sum_{j=0}^{T-1}\beta^j$ and the weighted mean of $j$ with weights $\beta^j$ is at most $(T-1)/2<T-2$. Thus it suffices to check $a=a_*$.

Put $u=T-3$, $b=37/20$. At $a=b/u$, Taylor bounds through degree three in $a^2$ for $(1-a^2)^{T-2}$ and $(1-a^2)^T$ give

$$
 \beta^{T-2}\ge P/u^6,\qquad
 (1-\beta^T)/(Ta^2)\le Q/u^4,
$$

where

$$
 \begin{aligned}
 P&=(u^2-(T-2)b^2)u^4+
       (T-2)(T-3)b^4(u^2/2-(T-4)b^2/6),\\
 Q&=u^4-(T-1)b^2(u^2/2-(T-2)b^2/6).
 \end{aligned}
$$

The Taylor remainders have the asserted signs by the nonnegative fourth derivatives. The sufficient polynomial inequality

$$
 4(u+b)^2 P-u^3(b(T+1)+2u)Q>0
$$

follows because all nine coefficients in ascending powers of $T-15$ are positive. The [exact rational check](check.py) computes them by finite multiplication. This proves (15), hence $f(1)>0$, completing Theorem 3.
