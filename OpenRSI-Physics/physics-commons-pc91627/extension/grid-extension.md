# A smaller computation from low-order joint probabilities

For [PC-91627](https://github.com/OpenRSI-Foundation/physics-commons/issues/15868) we use [the relative grid estimates](proof.md), in particular (3), (4) and (7). We give an additional bound on the distribution of the number of missed observations, relative to the probability of missing none. It permits a finite approximation using only small subsets of a fine time grid.

The [earlier solution, #16066](https://github.com/OpenRSI-Foundation/physics-commons/issues/16066), already gives monotonicity, existence and an asymptotic equivalent by moment recursion and positive quadrature. Its explicit word table goes to order proportional to $T^{2/(1+\log_4\zeta)}$, with exponentially small relative error in $T$. Here we target a vanishing relative error at a slower rate and reduce the number of table entries for that purpose. The comparison concerns the displayed constructions, without any lower bound on possible algorithms. This argument does not decide positivity of the asymptotic exponential rate.

## 1. Statement

Use $p=(\sqrt5-1)/2$, $r=1-p$, $\zeta=4r$. Let $T\ge1$ and choose an integer $b\ge1$. Set

$$
 m=\lceil128 b T^2\rceil,\qquad
 h=\lceil\log_\zeta m\rceil,\qquad \delta=T/m.
$$

Measure the depth-$h$ output at times $0,\delta,\ldots,m\delta$ in units where the final bits refresh at rate $\zeta^{-h}$. The grid proof uses the probability $A_m(T)$ of success at all these times. We give an explicit $B_b(T)$ from algebraic approximations to joint success probabilities involving at most

$$
 D+2,\qquad D=O\big(T\log m+\sqrt m(1+\log b)\big)
$$

times at once. The approximation satisfies

$$
 \frac{(1-5T^2/m)e^{-5rT^2/m}}{1+1/(4b)}
 \ \le\ \frac{q(T)}{B_b(T)}
 \ \le\ \frac{e^{5rT^2/m}}{1-1/(4b)}.                     \tag{1}
$$

For rational $T$ given with $L$ input bits, the output is an exact algebraic number in $\mathbb Q(\sqrt5)$. The bit cost is at most $\exp(O((D+2)\log m))\operatorname{poly}(L+m)$. In particular $b=\lceil\log_2(2T)\rceil$ gives an asymptotic equivalent with relative error $O(1/\log(2T))$, at bit cost

$$
                   \exp(O(T\log^2(2T)))\operatorname{poly}(L).
$$

The full grid table at this precision in the grid proof has $\exp(\Theta(T^2\log(2T)))$ entries. Both costs can be large.

## 2. How many observations can fail?

Keep the endpoints mandatory. Let $P_j$ denote the probability of success at both endpoints and failure at exactly $j$ of the $m-1$ interior points. Thus $P_0=A_m(T)$. We will prove the uniform estimate

$$
 \frac{P_j}{P_0}\le
 \exp\!\left(1280\frac{T^2}{m}+138\,T\sqrt{\frac jm}\right),
 \qquad 1\le j<m.                                           \tag{2}
$$

The argument works at every finite depth in its scaled time units, regardless of the size of $P_0$.

**Filling one gap.** Condition on any finite collection of successful samples including the two ends of a gap of duration $s$. The conditional chance of filling in all the missing grid observations in that gap is at least

$$
                       \exp[-10\min(s^2,s)].                \tag{3}
$$

Indeed for $s\le1/\sqrt{10}$ a failure requires at least two changes. By (7) of the grid proof we have probability of success at least $1-5s^2\ge e^{-10s^2}$. For larger $s$, positive association bounds the conditional probability below by the unconditioned one, at least $p e^{-rs}$ by (4) of that proof. This is enough since $-\log p+rs\le 10\min(s^2,s)$ for $s\ge1/\sqrt{10}$. To see association, at successive times each refreshed bit has a conditional success probability increasing in its previous value. Independent uniforms realize the observations as increasing functions of independent random variables, and the gate functions are increasing too.

**Thinning.** Keep each interior point independently with probability $u\in[64\delta,1/2]$. For any fixed retained set, apply (3) successively in its gaps, always conditioning on all previously imposed successes. The probability of success at the retained points and endpoints divided by $P_0$ is at most

$$
 \exp\!\left(\sum_i X(g_i)\right),\qquad
 X(g)=10\min(\delta^2g^2,\delta g),
$$

where the gap lengths $g_i$ are in grid steps. We claim that the expectation of this bound is at most $\exp(\lambda m)$ with $\lambda=640\delta^2/u$.

Let $G$ be geometric on $1,2,\ldots$ with success probability $u$. As $10\delta\le u/4$, we have $e^{10\delta}\le 1+u/2$ and $t=(1-u)e^{10\delta}\le1-u/2$. Hence

$$
 \begin{aligned}
 E(e^{X(G)}-1)
 &\le 10\delta^2 E[G^2 e^{10\delta G}]\\
 &=10\delta^2 u e^{10\delta}\frac{1+t}{(1-t)^3}
 \le 320\delta^2/u^2,\\
 E(1-e^{-\lambda G})
 &=\frac{e^\lambda-1}{u+e^\lambda-1}
 \ge\frac{\lambda}{u+\lambda}\ge320\delta^2/u^2 .
 \end{aligned}
$$

The last inequality uses $\lambda\le u$. Since $(e^{X}-1)e^{-\lambda G}\le e^X-1$, this proves $E e^{X(G)-\lambda G}\le1$. It also holds with $G$ replaced throughout the latter expectation by $\min(G,N)$ for every integer $N\ge1$. In fact $\lambda\le10\delta$, so the exponent is nonpositive up to $g=\lambda/(10\delta^2)$ and nondecreasing thereafter. A cutoff below that point leaves an integrand at most one. A later cutoff can only decrease it. Now generate the gaps successively by independent geometric variables truncated to the number of steps remaining. Induction on that remaining number proves the claim.

Alternatively conditioning first on the set of failed observations, we obtain

$$
                \sum_{j=0}^{m-1} (1-u)^j P_j
                 \le P_0\exp(640 T^2/(mu)).
$$

Choose $u=\min(1/2,64T/\sqrt{mj})$, admissible since $m\ge128T$. Using $-\log(1-u)\le2u$ proves (2). In the capped case $j\le128 T\sqrt{j/m}$, and in the other case the two exponents add up to $138 T\sqrt{j/m}$.

## 3. A polynomial filter for zero failures

Let $C_d(\cos t)=\cos(dt)$ denote the Chebyshev polynomial. For each integer $s\ge0$ with $a_s=2^s<m$ set

$$
 d_s=\lceil100 T\rceil+
       \left\lceil\sqrt{m/a_s}\right\rceil
       (8+\lceil\log_2 b\rceil+s),
 \qquad D=\sum_s d_s.
$$

Use the product polynomial

$$
 R(x)=\prod_s
 \frac{C_{d_s}((m+a_s-2x)/(m-a_s))}
      {C_{d_s}((m+a_s)/(m-a_s))}.
$$

We have $R(0)=1$, and each factor has modulus at most one on $[0,m]$, by the cosine formula and $C_d(\cosh t)=\cosh(dt)$. On $[a_s,m]$ its modulus is at most $2e^{-2d_s\sqrt{a_s/m}}$, because the inverse hyperbolic cosine at the normalizing argument is $2\operatorname{arctanh}\sqrt{a_s/m}$. Also $\lceil\sqrt{m/a_s}\rceil\le2\sqrt{m/a_s}$. Summing the geometric series with and without the factor $s$ gives the asserted bound on $D$.

Put $\epsilon=1/(8b)$. For $a_s\le j<2a_s$ with $j<m$,

$$
 2d_s\sqrt{a_s/m}
 \ge 1280 T^2/m +138 T\sqrt{j/m}+\log(4/\epsilon)+2\log a_s .
$$

Indeed $200>138\sqrt2$, $1280 T^2/m\le10$, and $16+2\lceil\log_2 b\rceil+2s\ge10+\log(32b)+2s\log2$. By (2), $|R(j)|P_j\le \epsilon P_0/(2a_s^2)$. Each such dyadic range has at most $a_s$ indices, giving

$$
              \left|\sum_{j=0}^{m-1} R(j)P_j-P_0\right|
                   \le\epsilon P_0.                         \tag{4}
$$

A uniform absolute approximation to the indicator of zero failures would have to be very precise to justify this step. The count bound (2) instead permits a different error tolerance at each scale.

## 4. Computing the answer

For $t$ a variable let $U(t)=R(m-1-t)$, and set $c_l=\Delta^l U(0)$ with $\Delta U(t)=U(t+1)-U(t)$. At integer $t=0,\ldots,m-1$ we have the Newton expansion $U(t)=\sum_{l=0}^{\min(D,m-1)}c_l\binom{t}{l}$. Thus the sum on the left of (4) before subtraction is

$$
 \sum_{l=0}^{\min(D,m-1)} c_l
 \sum_{\substack{S\subseteq\{1,\ldots,m-1\}\\|S|=l}}
        v_{\rm out}(S\cup\{0,m\}).                           \tag{5}
$$

Here $v_{\rm out}$ is the grid table after the $2h$ transforms in (1) of the grid proof. The identity follows by counting the $l$-subsets of successful interior points, while imposing both endpoint successes. Explicitly start with $v(\varnothing)=1$ and

$$
 v(\{i_1<\cdots<i_k\})=
 p\prod_{\ell=1}^{k-1}(p+r w^{i_{\ell+1}-i_\ell}),
 \qquad w=e^{-\delta/\zeta^h}.
$$

Iterate $v(S)\leftarrow\sum_{J\subseteq S}(-1)^{|J|}v(J)^2$ simultaneously $2h$ times. Every entry uses only its subsets. Throughout it suffices to keep sets of size at most $D+2$.

**Algebraic output.** Define $B_b(T)$ by (5) with $w$ replaced in the initialization by the Taylor polynomial for $e^{-x}$ at $x=\delta/\zeta^h$ through degree $2m$. This modification changes (5) by at most $\epsilon P_0$. In fact the replacement $\widehat w$ lies in $[0,1]$ by alternating terms and differs from $w$ by at most $1/(2m+1)!\le2^{-2m}$. The modified table describes a genuine stationary sampled process. In each grid step each bit independently keeps its value with probability $\widehat w$ and otherwise redraws from Bernoulli $p$. Couple it to the original step process by common initial values, uniforms and redraws. The probability of any discrepancy is bounded by $4^h m 2^{-2m}$. The statistic is $R(j)$ multiplied by the indicator of both endpoint successes, of modulus at most one. Its expectation changes by at most

$$
      2\cdot4^h m 2^{-2m}\le 8m^5 2^{-2m}
           \le 2^{-m}\le \epsilon p e^{-rT}\le\epsilon P_0.
$$

Here $\zeta^4>4$, $m\ge128$, $T\le m/128$, $b\le m$, and the elementary estimates $8m^5\le2^m$ and $16m\le2^{m/2}$ hold on this range. This coupling avoids amplifying the rounding error by the coefficients in (5). Together with (4) we have $|B_b(T)/A_m(T)-1|\le2\epsilon$, proving (1) by (3) of the grid proof.

**Cost.** The entries needed are bounded in number by $(m+2)^{D+2}$. Each direct subset transformation per entry has at most $2^{D+2}$ terms. For rational input one can compute $h$ by algebraic comparisons, and all remaining rounded integer parameters by rational or integer comparisons. The coefficients of $R$ are rational and can be computed by the three-term Chebyshev recurrence. Their bit lengths are polynomial in $m$ as $D$ is polynomial in $m$ and the arguments have integer numerators and denominators of size $O(m)$ before powers are taken. The same holds for the finite differences. Represent elements of $\mathbb Q(\sqrt5)$ in the basis $1,\sqrt5$ with common rational denominators. A common denominator for the initial entries has polynomial bit length in $L+m$ by the Taylor formula and the bound $m$ on the sum of exponents in a product. It is squared at each of the $2h$ transforms. The maximum numerator bit length at most doubles plus $O(m)$ per transform, since at most $2^{m+1}$ terms are summed and the multiplication table of the basis is fixed. As $4^h\le4m^4$, all these lengths remain polynomial. The final linear combination can also use a common denominator from the polynomial coefficients and final grid table, with only polynomially many extra bits to sum the terms. This proves the stated bit bound.
