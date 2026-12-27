# Critical moments suffice for cone survival under weak inward drift

**Yohtaro Soga** (Independent researcher)

## 1. Statement and method

The answer to [PC-91072, proposed by Xinglang Zhang and Zhiqing Cui in #9480](https://github.com/OpenRSI-Foundation/physics-commons/issues/9480), is **yes**. Take the open convex proper cone in dimension $d\ge2$ with $C^2$ spherical boundary in the question. Use the given lattice laws with common positive definite covariance $\Sigma$, weak convergence, limiting killed irreducibility, inward means $m_j\to0$, $m_0=0$, and uniform integrability of
$$
 |Z_j|^2\log(2+|Z_j|)+|Z_j|^p.
$$
For every fixed starting cone lattice point $x$, with the question's surface-$L^2$ normalization of the positive angular eigenfunction, the survival probability satisfies
$$
 \mathbb P_{j,x}(\tau=\infty)
 \sim 2^{1-p}\pi^{d/2} V(x) h(m_j)/\Gamma(p+d/2).
$$

[Zhang and Cui, *Weak drift and survival in a cone*](https://github.com/DelicateNorman/cone-persistence/blob/acea1c7d2d63011416a204aac5a5ff029e456682/proof.md), abbreviated ZC, already prove the conclusion for a uniform moment strictly above $\max(p,2)$. We retain their moving Brownian normalization. We replace the path coupling by a one-step comparison averaged over survivors. On histories containing an earlier large jump we compare changes of survival values using a power **below** $p$ when $p\ge2$. On the remaining histories a stopped moment estimate allows any fixed polynomial weight. Reverse half-space survival makes the Taylor errors summable at small boundary distances.

Use the linear change $\Sigma^{-1/2}$ throughout the proof. Thus $C$ below is the transformed cone, the lattice is transformed as well, covariance is identity, and $h(y)=|y|^p\phi(y/|y|)$ with $p(p+d-2)$ the principal angular Dirichlet eigenvalue on the transformed section. We have $p\ge1$. Suppress $j>0$, retain only rows with $|m|\le1$ sufficiently small, and write $Z$ for a raw transformed step. Constants in $\lesssim$ may depend on the family, cone, lattice and start, uniformly in these rows. Extend survival functions by zero outside the cone.

## 2. Brownian estimates

Write $f(y)$ for infinite Brownian survival with drift $m$. For a fixed interior unit vector $e$ set
$$
 b_n=nm+\sqrt n\,e,\quad F_n=f(b_n),\quad f_0=f(e)>0 .
$$
Here $f_0$ depends on the row. ZC §§4–6 give the following inputs, using the Brownian cone kernel of Bañuelos and Smits and a bridge. When $|y||m|$ is small enough and $y\in C$,
$$
 f(y)\asymp h(y)h(m),\qquad
 \frac{f(y)}{h(y)h(m)}\to 2^{1-p}\pi^{d/2}/\Gamma(p+d/2)
 \quad(|y||m|\to0).
$$
Also $F_1\asymp f_0$, and for $t\ge n\ge1$,
$$
 F_n\le F_t\lesssim (t/n)^{p/2}F_n,\qquad
 f(nm+\sqrt n\,v)\lesssim F_n(1+|v|)^p. \tag{1}
$$
The exact exponent follows from the centered Brownian event in ZC §6 with fixed covariance. As in ZC §9, if $|v|\le K$ and the scaled starting point $\sqrt n\,m+v$ has clearance at least $\epsilon>0$ inside $C$, then $f(nm+\sqrt n\,v)\gtrsim_{K,\epsilon} F_n$ by following a Brownian tube toward $b_n+\sqrt n\,e$, with added drift helping.

Set $a=\sqrt n\,m$, $A=|a|$, $D=\operatorname{dist}(a,\partial C)$, $u(z)=f(\sqrt n\,z)$. Then $u$ is Brownian survival with drift $a$. A supporting half-space with inward unit normal $l$ satisfying $l\cdot a=D$ gives
$$
 u(z)\le\min(1,2D(l\cdot z)_+).
$$
For $A\le1$, $F_n\gtrsim D A^{p-1}$ by the small-product bound at a sufficiently small fixed multiple of $e$, using cone monotonicity and the angular Hopf bound. For $A>1$, $F_n\gtrsim\min(1,D)$.

To see the latter estimate, use the unit-time Brownian bridge from $a+e$ to $a$ (ZC §5). If $D$ exceeds a fixed small constant use a fixed tube. Otherwise the nearest boundary point has norm at least $1/2$. There is an interior tangent ball of fixed radius there by compactness, $C^2$ regularity and dilation. The endpoint $a$ is on its inward radius at distance $D$ from the sphere. By cone monotonicity reduce the starting point to $a+\epsilon e$. This point has fixed positive clearance in the ball for small fixed $\epsilon$ and sufficiently small $D$, since the inward normal has uniformly positive dot product with $e$. The probability of bridge containment in the ball is at least a constant times $D$ by the Dirichlet heat kernel divided by the free density. Indeed the ball kernel is smooth up to its terminal spatial boundary at time one, positive inside and has strictly positive inward derivative by the parabolic Hopf lemma, uniformly over the compact set of starting points after translation.

Let $\beta=3/4$, $q=\max(1,p-\beta)$. We need two estimates. For $z=a+v\in C$, $M=1+|v|$, $t=\operatorname{dist}(z,\partial C)$, and $k=0,1,2,3$,
$$
 |D^k u(z)|\lesssim F_n M^B \min(t,1)^{\beta-k}, \tag{2}
$$
with some finite $B$. For $A\le1$ and $|w|\le M$ we also have
$$
 |u(z+w)-u(z)|\lesssim F_n M^q |w|^\beta. \tag{3}
$$

For (2), for $0<t<1$ the nearest supporting normal $l'$ satisfies $l'\cdot a\le t+|v|$. At points in the forward cylinder $(z+\xi+sa)$, $|\xi|\le t/4$, $0\le s\le t^2/16$, the projected height is at most $C M t$. Brownian survival in this half-space to time one is at most $C M^2 t$, by the reflection formula with drift. The terminal value has fourth norm at most $C F_n M^p$ by (1) at time $(2+s)n$, which accounts for all deterministic drift. Hölder and the Markov property give (2) for the value on this cylinder. At $t\ge1$ use the same cylinder with radius scale one and (1) alone. Interior heat estimates give the derivatives at the base with cost $\min(t,1)^{-k}$, since $u(z+\xi+sa)$ solves the backward heat equation there and the cylinder stays inside by cone order.

For (3) set $r=M/(1+AM)$, $J=F_n M^p/(1+AM)^{p-1}$. Within any fixed multiple of $M$ of $z$, $u\lesssim J$ by (1) if $AM\le1$, and by the half-space bound and $F_n\gtrsim DA^{p-1}$ otherwise. At such points the terminal value after time $r^2$ also has fourth norm $O(J)$ by the same bounds and $Ar\le1$. The cylinder proof now at scale $r$ gives value and gradient estimates at every interior point in this region with distance $t'$ to the boundary,
$$
 |D^k u|\lesssim J r^{-\beta}\min(t',r)^{\beta-k},\qquad k=0,1 .
$$
For a displacement shorter than $r/3$, use the value estimate if either endpoint is within twice the displacement of the boundary, and the gradient estimate on the segment otherwise (an exterior endpoint forces the first case for the interior endpoint). For longer displacements the value bound suffices. This proves (3) since $Jr^{-\beta}\lesssim F_n M^q$.

## 3. Stopping and earlier large jumps

Put $Y_l=(X_l-lm)/\sqrt l$, $U_l=\mathbb E[f(X_l);\tau>l]$ and
$$
 H_N=1+\max_{1\le l\le N}\frac{F_l}{f_0}
 \mathbb E[(1+|Y_l|)^q;\tau>l].
$$
Take $n\le l\le2n$, $l\le N$. Call a history good to time $l$ when every step through $l$ has norm at most $\sqrt n$, denoting its event by $G_l$. For each sufficiently large fixed $Q>\max(2,p)$,
$$
 \mathbb E[(1+|Y_l|)^Q;\tau>l,G_l]\lesssim_Q H_N f_0/F_n .\tag{4}
$$

Indeed $T=\tau\wedge l$ has
$$
 \mathbb E T^s\lesssim_s (H_N f_0/F_n)n^{p/2}
 \sum_{i=1}^{2n} i^{s-1-p/2},\qquad s\ge1,
$$
by (1) and summation of tails, including time zero. Let $\xi$ be the truncated raw step recentered by its expectation. Replacing $Z-m$ by $\xi$ on good paths changes their sum by at most $O(\sqrt n)$ since $\mathbb E|Z|^2$ is bounded. For the sum $S_T$ of recentered truncated steps,
$$
 \mathbb E|S_T|^Q\lesssim_Q \mathbb E T^{Q/2}+\mathbb E T\,\mathbb E|\xi|^Q .
$$
For clarity, Taylor's inequality for the power function, bounded second moments and predictable stopping bound the left side by a constant times $\mathbb E[T\max_{i\le T}|S_i|^{Q-2}]+\mathbb E T\,\mathbb E|\xi|^Q$. Apply Hölder and Doob to absorb the first term up to a multiple of $\mathbb E T^{Q/2}$. The first bound is thus sufficient for (4): for $p>2$ use $\mathbb E|\xi|^Q\lesssim n^{(Q-p)/2}$, for $p<2$ use $O(n^{(Q-2)/2})$, and for $p=2$ divide this last bound by $\log(2+n)$ using the logarithmic moment.

The complementary bound is
$$
 \mathbb E[(1+|Y_l|)^q;\tau>l,G_l^c]\lesssim
 (H_N f_0/F_n)\,b(n),
$$
$$
 b(n)=n^{-q/2}\mathbb E[|Z|^q;|Z|>\sqrt n]
 \sum_{i=1}^{2n}(n/i)^{p/2}. \tag{5}
$$
Sum over a large step at time $i\le l$. Retain survival only through $i-1$. The centered sum before it is controlled in the weighted $q$ moment by $H_N$ and (1), using the fixed start if $i=1$. The future centered sum has unconditional $q$ norm $O(\sqrt n)$ by the ordinary moment inequality for independent sums, since $q\le\max(2,p)$. Both contributions, including the constant, are multiplied by the large-step probability, bounded by the truncated moment factor in (5).

Uniformly in the row, $\sum_{k\ge K} b(2^k)\to0$ as $K\to\infty$. Indeed the sum over $i$ is $O(n^{\max(p,2)/2})$ with one extra logarithm at $p=2$. Interchange expectation and summation and use $q<\max(2,p)$. The resulting bound is a constant times the assumed uniform moment tail beyond $2^{K/2}$.

## 4. Boundary averaging

For $n\le l\le2n$, $l\le N$, write $z=X_l/\sqrt n$, $M=1+|(X_l-lm)/\sqrt n|$, $t=\operatorname{dist}(z,\partial C)$ on survivors. Formula (2) is applicable with these variables up to fixed factors by using time $l$ instead of $n$. Specifically in (2) one uses $X_l/\sqrt l$, and spatial derivatives and distances in the two scalings differ only by bounded factors. For every fixed $B\ge0$ and $n^{-1/2}\le s\le1$ we claim
$$
 \mathbb E[M^B;\tau>l,G_l,t\le s]\lesssim_B
 (H_N f_0/F_n)s^{1+\beta}. \tag{6}
$$

First, a centered projected walk with steps $-v\cdot(Z-m)$ for any unit $v$, from height $h\ge0$, stays nonnegative through $L$ steps with probability
$$
 \lesssim \min\{1,((1+h)/\sqrt L)^{7/8}\}.
$$
Here is a uniform proof. For an integer scale $b$ and $h=\sqrt b\,u$, the killed expectation after $(R-1)b$ steps of one plus the resulting height divided by $\sqrt{Rb}$ is bounded by $R^{-7/16}(1+u)$ for a sufficiently large fixed integer $R$ and all sufficiently large $b$. For Brownian motion the probability term is $O(u/\sqrt R)$ by reflection and the height term is $u/\sqrt R$ by stopping. Choose $R$ with slack. The bound transfers on compact $u$ ranges by the functional central limit theorem, including $u=0$ since the Brownian minimum has no atom at the threshold. Uniformity follows by applying the triangular-array theorem along any sequence, with unit variance, uniform integrability of squared steps giving Lindeberg, and bounded second moments of scaled endpoints giving convergence of the weighted expectations. For $u$ large compared with the chosen $\sqrt R$ use the unconditional bound $2+u/\sqrt R$. Iterate from $b=\max(b_0,\lceil h^2\rceil)$ to the last scale at most $L$, enlarging constants when $L<b$. This proves the assertion.

For a specified terminal lattice point $y\in C$ at scaled clearance $\le s$, reverse the last $\lfloor l/3\rfloor$ steps. Survival requires the reversed path to stay in the supporting half-space nearest $y$. The reversed projected drift is nonpositive, so the preceding estimate gives $O(s^{7/8})$. Retain survival in the first third, costing $O(H_N f_0/F_n)$. The middle third has maximal atom $O(n^{-d/2})$. In fact the limiting lattice law has $d+1$ affinely independent atoms whose row probabilities stay bounded below. In original lattice coordinates the squared characteristic modulus is at most $1-c\sum_i(1-\cos(\theta\cdot v_i))$, with independent integer differences $v_i$ from the first atom. Fourier inversion gives the bound by integration on the torus, since the integer change pushes Haar measure to Haar measure. Independence of the three segments thus bounds the probability at $y$ by
$$
 C (H_N f_0/F_n)n^{-d/2}s^{7/8}.
$$

In the scaled ball $M\le K$, $K\ge1$, there are $O(n^{d/2}K^{d-1}s)$ such points. Enlarge by lattice cells of diameter $O(n^{-1/2})$ and use that the cone boundary is a Lipschitz graph in direction $e$ with uniformly bounded slope. Indeed along each parallel line the cone is an upper ray and translating by a sufficiently large multiple of $e$ dominates any transverse displacement in cone order. Combining this count with (4) gives on each dyadic shell $M\asymp K$ the smaller of $C K^{d-1}s^{15/8}$ and $C_Q K^{-Q}$ times the mass factor. Interpolating with exponent $14/15$ on the former and choosing $Q$ sufficiently large to sum after multiplying by $K^B$ gives (6).

## 5. The block comparison

Let $n\le r\le2n$ and take $N\ge r$. All following estimates use this same $N$. We prove
$$
 |U_r-U_n|\lesssim H_N f_0\,[b(n)+c(n)],
 \quad
 c(n)=n\,\mathbb E\!\left[
 \left(\frac{1+|Z|}{\sqrt n}\right)^{5/2};\,|Z|\le\sqrt n
 \right]
 + n\,\mathbb E\!\left[
 \left(\frac{|Z|}{\sqrt n}\right)^{\max(p,2)};\,|Z|>\sqrt n
 \right].
 \tag{7}
$$
The dyadic tails of $c(n)$ tend uniformly to zero. For the first term sum the geometric series for each step size, giving a bound by a constant times $(1+|Z|)^2$, and use uniform integrability and convergence on bounded sizes. For the second use the decaying geometric factor when $p>2$, and otherwise count at most $O(\log(2+|Z|))$ terms on the tail.

On histories bad at $n$, conditional on survival up to $n$ and $Y_n=v$, the expected absolute change to the killed value at $r$ is at most $C F_n (1+|v|)^q$. For $A>1$ this follows from $F_n\gtrsim\min(1,D)$ and the supporting half-space upper bound of §2, since both projected starting and mean terminal heights in scaled units are at most $2D+|v|$. For $A\le1$ stop the scaled path at the first exit or at $r$, using its actual exit position where $u=0$. The scaled displacement $w$ has bounded moment of order $\max(2,p)$ by the martingale maximal inequality for centered sums and bounded scaled total drift. Use (3) when $|w|\le1+|v|$ and (1) otherwise. Thus (5) controls the earlier bad histories.

For good starts at $n$, discard paths at their first subsequent step of norm $>\sqrt n$. This loses at most $C H_N f_0 c(n)$ in the terminal expectation. Indeed, just before each such step use (4) with a weight at least $p$. By (1) at time $r$, the cost divided by $F_n$ is bounded in conditional expectation given the history and the step by a constant times $M^p+(|Z|/\sqrt n)^p$, now using $Z$ for that step. The remaining centered sum scaled by $\sqrt n$ has bounded $p$ moment. Sum over at most $n$ steps.

It remains to telescope the killed, truncated evolution from $n$ to $r$. We detail a single step from $l$ to $l+1$. Average on $\{\tau>l,G_l\}$, measuring costs in units $H_N f_0$. In coordinates scaled by $\sqrt n$ the function is $u$ of §2, the step $h=Z/\sqrt n$ and the Gaussian comparator $h'=(m+\mathcal N(0,I))/\sqrt n$. The Gaussian path is run for one original time unit with continuous killing. Its expected terminal value equals $u(z)$. First bound the cost of replacing it by its zero-extended endpoint without continuous killing. If the centered Gaussian path supremum in original units is $L$, a crossing requires $t\le(1+L)/\sqrt n$. By (2) the endpoint value for an interior endpoint is at most $C F_n (M+1+L)^B ((1+L)/\sqrt n)^\beta$ after increasing $B$. Use (6) for the starting point and (4) if the width exceeds one, then integrate over $L$, whose moments are finite. The result is $O(n^{-5/4})$ in the indicated units.

From each endpoint expression subtract the **same** Taylor polynomial in the displacement, evaluated at the corresponding raw displacement, even when the walk step is discarded. Use the quadratic Taylor polynomial at $z$ if $t\ge n^{-1/2}$ and zero otherwise. Its expectations cancel by matching moments. For a fixed displacement $h$ with $|h|\le1$ put $s=\max(n^{-1/2},|h|)$. The integrated absolute remainder in the same units is $O(s^{5/2})$:

- On $t\le 2s$, the endpoint and constant terms cost $O(s^{1+2\beta})$ by (2), (4) and (6), since any interior endpoint has clearance at most $3s$. For derivative orders $k=1,2$, sum over dyadic layers $t\asymp v$ from $n^{-1/2}$ up to $2s$. Each costs $O(s^k v^{1+2\beta-k})$, summable with the same bound.
- On $2s<t\le1$ the third derivative estimate along the segment costs $O(s^3 v^{1+2\beta-3})$ per dyadic layer including its mass, again summable to $O(s^{5/2})$. At $t>\max(1,2s)$ use $O(s^3)$ after averaging.

For discarded walk steps $|h|>1$ only the polynomial is subtracted. The identical derivative summation through thickness one, and (4) for larger thickness, give integrated cost $O(|h|^2)$. Gaussian displacements above one contribute exponentially little including the endpoint by (1) and (4). Applying the small-displacement bound also to the Gaussian, the one-step total is $O(c(n)/n)$ in the stated units. This proves (7).

## 6. Closing the estimates

We claim
$$
 H_N\lesssim 1+\max_{l\le N} U_l/f_0.
$$
For each large $n\le N$ split the expectation defining $H_N$ at time $n$. Bad histories contribute $O(b(n))H_N$ by (5). Here $b(n)$ tends uniformly to zero also off the dyadic subsequence, by the direct estimate in (5) and uniform integrability. On good histories $M>K$ costs $O(K^{q-Q})H_N$ by (4). For $M\le K$ and $t<\epsilon$ the cost is $O_K(\epsilon^{1+\beta})H_N$ by (6) for $n$ large enough. Everywhere else use the interior comparison in §2. Choosing $K$ large, $\epsilon$ small and the starting index large absorbs the total coefficient of $H_N$ below $1/2$. The finitely many earlier indices are uniformly controlled by (1) and the step moments.

Starting at a large fixed dyadic index, telescope (7) on successive dyadic blocks and the final partial block to any $l\le N$. By uniform summability, the resulting coefficient of $H_N$ in the bound on $\max U_l/f_0$ can be made arbitrarily small. The starting values are uniformly bounded by (1) and the step moment. Absorption proves $\sup_{N,j}H_N<\infty$ for the retained rows. Thus $U_n/f_0$ converges as $n\to\infty$ uniformly in these rows.

For each fixed drift row, on infinite survival the strong law sends $X_n$ arbitrarily far inside the cone, hence $f(X_n)\to1$ by the Brownian strong law and cone addition as in ZC §11. Bounded convergence identifies the row limit with the desired probability divided by $f_0$. For fixed $n$, lattice convergence on finite sets, the small-product formula and uniform integrability of the $p$th powers using (1) give
$$
 \lim_{j\to\infty} U_n/f_0=\mathbb E_{0,x}[h(X_n);\tau>n]/h(e).
$$
By [Denisov and Wachtel, Theorem 2](https://arxiv.org/pdf/2112.10244) this tends to $V(x)/h(e)$, positive under the given irreducibility (see also ZC §2). Interchanging limits and using §2 for $f_0$ proves the theorem. The covariance was fixed throughout. No angular lower bound has been used.

OpenAI Codex assisted with source and issue searches, derivation, drafting, checks and independent review. The proof is analytic. The auxiliary finite checks illustrate the power counting and a solvable limiting case.
