# A threshold comparison for integrated noise in a binary Glauber ring

**Yohtaro Soga** (Independent researcher)

## 1. Result

For [PC-91038, proposal #9268](https://github.com/OpenRSI-Foundation/physics-commons/issues/9268), write $0<a<b<1$ for the two values of $\tanh J_i=p_i$, and $k$ for the number of $b$ bonds in the ring of $n\ge3$ spins. Use continuous-time rate-one equilibrium heat-bath dynamics and the normalized integrated magnetization correlation time $\tau$ of the proposal. Let $w^*$ be the lower mechanical word of slope $k/n$, as in the question.

**Theorem.** If $2k\le n$ then $\tau(w)\ge\tau(w^*)$ throughout the strength triangle. Equality holds only for rotations. At any composition the same conclusion holds under the explicit sufficient test of §5, in particular for every $b\le 9/20$.

The [note by Zhang and Cui](https://github.com/DelicateNorman/binary-glauber-noise/blob/ec544a0f5862f4f9e46bdfba462e830a74db3ce6/proof.tex) (ZC) proves the integrated assertion at equal counts, up to size 19, at sufficiently high temperature and at small contrast for fixed rings. Their all-size spectral-gap theorem concerns another objective. We rely on ZC §§1–2 for the exact covariance formula and the mechanical-word characterization. The new comparison turns two one-sided responses into separate affine-control problems and uses a weighted path estimate for the normalization.

## 2. One-sided responses

Extend the bonds periodically. Define $P_{ih}=\prod_{j=0}^{h-1}p_{i+j}$ and
$$
 F_i=\sum_{h\ge0}P_{ih},\qquad B_i=\sum_{h\ge0}P_{i-h,h},
 \qquad U_i=F_i+B_i-1,\qquad G=\sum_i U_i.
$$
All sums over sites are over one period. The series converge absolutely. We have $B_{i+1}=1+p_i B_i$, $F_i=1+p_i F_{i+1}$ and $\sum F_i=\sum B_i$. Our $U$ is ZC's $U$ divided by $1-\prod_i p_i$ by summing full turns. For $c(p)=(1+p^2)/(1-p^2)$, $c_i=c(p_i)$, ZC (1) becomes
$$
 2G\tau=\sum_i c_i(U_i^2+U_{i+1}^2).
$$
Put
$$
 S=c(a)+c(b),\quad D=\frac4{(1-a^2)(1-b^2)}-1,\quad
 K=\sum_i\sum_{h\ge1}P_{ih}\sum_{j=0}^{h-1} c_{i+j}.
$$
We claim
$$
 G(\tau+D)=S\sum_i(F_i^2+B_i^2)+2K. \tag{1}
$$
Indeed $U_i=B_i+p_i F_{i+1}$ and $U_{i+1}=p_i B_i+F_{i+1}$. The cross terms yield $4K$ by marking one bond of each interval with its multiplicity. For either value of $p$ we have $c(p)(1+p^2)=2S+D(p^2-1)$ by interpolation in $p^2$. Summing the $D$ terms uses $\sum_i(p_i^2-1)B_i^2=\sum_i(1-2B_i)$ and its reversed counterpart, giving $-2DG$. This proves (1).

Write $\delta$ for the value at $w$ minus the value at $w^*$. Let $T=\sum_i F_i$, so $\delta G=2\delta T$. Then
$$
 \delta K\ge K_0\delta T,\qquad K_0=2c(a)+2b\frac{c(b)-c(a)}{b-a}. \tag{2}
$$
To see this, let $r=b/a$. For each $h\ge2$ the contribution at a site to $K-K_0 T$ is
$$
 a^h r^j\left[h c(a)-K_0+(c(b)-c(a))j\right],
$$
where $j$ counts strong bonds on the interval. The forward second difference at $j\ge0$ is the positive factor $a^h r^j(r-1)^2$ times $(h-2)c(a)+(c(b)-c(a))j$. Lengths zero and one have fixed totals. At fixed length, $w^*$ puts all counts at the two consecutive integers bracketing the mean. Integer convexity proves (2). Strict convexity of $r^j$ alone gives $\delta T>0$ unless $w$ is a rotation, as in ZC §2.

It now suffices to prove both inequalities
$$
 \delta\sum F_i^2\ge\lambda\delta T,\qquad
 \delta\sum B_i^2\ge\lambda\delta T,\qquad
 \lambda>\frac{\tau(w^*)+D-K_0}{S}. \tag{3}
$$

## 3. A scalar control comparison

Assume $0<k<n$, since constant words are trivial. Write $A=1/(1-a)$, $Z=1/(1-b)$. The states $B_i$ lie in $[A,Z]$. In the balanced word, the states just before a $b$ step are no larger than those before an $a$ step. Indeed at any length $h$ the preceding $h$-bond count before a $b$ cannot exceed that before an $a$, by balance at length $h+1$. The claim follows term by term. Thus a threshold $t$ equal to the largest pre-$b$ state implements the word, choosing $b$ below $t$ and $a$ above. A tie will cost the same in the argument below.

Define $p(x)=b$ for $x\le t$, $p(x)=a$ otherwise. Put $T_p x=1+px$. For the orbit $x_0=x$, $x_{j+1}=T_{p(x_j)} x_j$, let $L_j$ be the product of the first $j$ multipliers, $L_0=1$. Suppose that uniformly for starting points in $[A,Z]$,
$$
 \sum_{j\ge0} L_j^2\le R.
$$
We show that the two response inequalities in (3) hold whenever
$$
 \lambda\le 2[(1+a/b)A-(a/b)R]. \tag{4}
$$

Take $f(x)=x^2-\lambda x$ and set
$$
 W(x)=\sum_{j\ge0} L_j f'(x_j),\qquad V(x)=\int_A^x W(u)\,du.
$$
The bounded measurable series converges uniformly by $b<1$. The primitive is Lipschitz. Since $W(x)=f'(x)+p(x)W(T_{p(x)}x)$, each $f(x)+V(T_p x)-V(x)$ is constant on its respective threshold branch by absolute continuity, extending to the closed branch.

We prove that $V(T_b x)-V(T_a x)$ is nondecreasing. Compare the two orbits starting at the same $x$, with first multipliers $b$ and $a$ respectively, and following the threshold thereafter. Denote their states by $X_j^+,X_j^-$ and their products by $P_j^+,P_j^-$. At all $j\ge1$ the ratio of products is either $r=b/a$ or $1$. In fact
$$
 X_j^\pm=P_j^\pm\left(x+\sum_{i=1}^j 1/P_i^\pm\right).
$$
Assuming the ratio assertion through $j$, a current ratio $r$ implies $X_j^+\ge X_j^-$ term by term, while a ratio $1$ implies the reverse. The nonincreasing multiplier rule proves the next ratio assertion, and the first ratio is $r$.

Write $\Delta_j=P_j^+-P_j^-\ge0$. Subtraction yields
$$
 P_j^+ X_j^+-P_j^- X_j^-=(1+a/b)\Delta_j X_j^+
 -(P_j^-)^2\sum_{i=1}^j\frac{\Delta_i}{P_i^+P_i^-}.
$$
Here a nonzero $\Delta_i$ implies $P_i^-/P_i^+=a/b$. Sum over $j\ge1$, exchange the nonnegative double sum and bound its inner forward tail by $R$ starting at $X_i^-$. Therefore
$$
 b W(T_b x)-a W(T_a x)\ge
 \left(2[(1+a/b)A-(a/b)R]-\lambda\right)\sum_{j\ge1}\Delta_j\ge0.
$$
This proves the required monotonicity by integration.

Add a fixed price $\pi=V(T_a t)-V(T_b t)$ to each $b$ step. Now $f(x)+V(T_p x)-V(x)+\pi {\bf1}_{p=b}$ has the same constant on the two preferred branches, and is at least that constant on every step by the monotonicity just proved. Summing around the ring cancels the potential and fixes the total price. The balanced word attains equality. This proves the $B$ comparison. Reversal preserves balance, so the same proof applies to $F$ with its own threshold.

## 4. At most half strong bonds

Now $2k\le n$. Before a $b$ step, every preceding $h$-bond count is at most $\lceil(h+1)/2\rceil-1=\lfloor h/2\rfloor$. Thus
$$
 t\le t_0=\frac{1+a}{1-ab},\qquad U_0=1+b t_0=\frac{1+b}{1-ab}.
$$
Put $L=1+at$ and $H=1+bt$. The interval $[A,H]$ is invariant under the threshold rule. Set $\alpha=1+(a+1/(1+a))H$. On this interval $J(x)=\alpha-x$ satisfies
$$
 J(x)\ge1+p(x)^2 J(T_{p(x)} x).
$$
Indeed this requires $\alpha\ge1+(p+1/(1+p))x$. At $p=a$ use $x\le H$. At $p=b$ use $x\le t$ and $t/H\le t_0/U_0=(1+a)/(1+b)$ together with the decrease of $(1+p+p^2)/(1+p)^2$ on $(0,1)$. Extend $J$ as a constant above $H$ with value $J(H)$. For $x>H$ only $a$ is used and the right side does not increase. Iteration gives $R=\alpha-A$ as a valid uniform bound.

Here we strengthen (4) by replacing $A$ inside its square bracket by
$$
 Y=\frac{L+bA}{1+b}.
$$
Indeed the proof uses only a lower bound on the average of $X_j^+$ with weights $\Delta_j$. After $X_j^+$ first reaches $L$, it stays at least $L$ since both allowed branches preserve this lower bound. If $X_1^+\ge L$ we are done. Otherwise let $m$ be the first index reaching $L$, which is finite since $L\le t<Z$. Through index $m$ the plus trajectory uses only $b$ and the minus trajectory uses $a$ followed by $b$ steps, since before reaching $L$ both states are below $t$. Thus $\Delta_j=(1-a/b)b^j$ there. The weighted average of $X_j^+=Z-b^j(Z-x)$ over $1\le j\le m$ is
$$
 Z-b(Z-x)\frac{1+b^m}{1+b}
 =\frac{Z(1-b^{m+1})+bx(1+b^m)}{1+b}
 \ge \frac{L+bA}{1+b},
$$
by $Z(1-b^{m+1})+b^{m+1}x=1+bX_m^+\ge X_m^+\ge L$.

Write $h=a+1/(1+a)$ and $R_0=1+h-A$. Since $Y\ge A\ge R_0$,
$$
 (1+a/b)Y-(a/b)R=Y+(a/b)(Y-R_0)-aht
 \ge (1+a)\frac{1+at+A}{2}-a(R_0+ht).
$$
The last expression decreases with $t$. At $t=(1+a)A\ge t_0$ it is $(2+a^2+a^4)/(2(1-a^2))$. We may therefore take $\lambda=2/(1-a^2)$.

Finally $w^*$ has no consecutive strong bonds. Its site weights $c_{i-1}+c_i$ are at most $S$. At least one ray out of each site begins with $a$ and then has response at most $t_0$, including the initial unit. The other has response at most $U_0$, by the alternating upper bounds for all prefix counts. Therefore $\tau(w^*)/S\le(t_0+U_0-1)/2$. Direct simplification yields
$$
 \frac{\tau(w^*)+D-K_0}{S}
 \le\frac{(1+a)(1+b)}{2(1-ab)}+\frac1S-\frac{2ab}{1-a^2 b^2}
 \le 1+1/S+\frac{2a^2 b^2}{1-a^2 b^2}<\frac2{1-a^2}.
$$
The last inequality uses $(1-a)(1-b)\ge0$. This proves (3).

## 5. General sufficient test

At any composition use $R=1/(1-b^2)$ and $\tau(w^*)\le c(b)(2Z-1)$. Thus (3) follows whenever
$$
 2[(1+a/b)A-(a/b)/(1-b^2)]>
 \frac{c(b)(2Z-1)+D-K_0}{S}.
$$
For $b\le9/20$, the left side is at least 2 since $b/(1-b^2)<1$ and $A-1=aA$. The right side is bounded above by
$$
 \frac{(1+b^2)(1+b)}{2(1-b)}+\frac{1-b^2}{2}
 =\frac{1+b^3}{1-b}<2.
$$
This gives a size-independent positive range. The test is sufficient only. The general strong-majority case remains open here.

OpenAI Codex assisted with the analysis, verification and writing. The argument is analytic. The companion checks test identities and finite examples.
