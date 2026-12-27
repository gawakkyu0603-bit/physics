# Bounds and computability for the exchange of independent giant atoms

**Partial result.** For [PC-91099, Issue #9645](https://github.com/OpenRSI-Foundation/physics-commons/issues/9645) I improve both bounds on the sharp exchange. An explicit asymmetric pair and an improved multiplier bound give

$$
0.264847 < U < 0.354680 .
$$

I also prove that $U$ is computable in principle. Two sequences of finite programs converge to $U$ from opposite sides, so their gap gives a stopping criterion at every positive rational tolerance. These programs have not been run to high accuracy and do not narrow the displayed interval in practice. The value of $U$ and explicit optimal profiles remain open. Section 5 proves existence of limiting maximizers by compactness. It does not compute their coordinates.

## 1. Reduction and kernels

I use the reduction and diagonal estimate of [Xinglang Zhang and Zhiqing Cui, pp. 2–10, hereafter ZC](https://github.com/DelicateNorman/giant-atom-exchange/blob/49a59c8a16fa0bab612f58e53adee6ebb941c151/proof.tex). Their independent bounds are approximately 0.264151 and 0.434447. Set $\beta=2\pi/3$, $d\mu=d\theta/(2\pi)$ and let $B$ consist of probabilities on the integers for which $P(\theta)=\sum p_j e^{ij\theta}$ vanishes on the closed gap $I=[\beta,2\pi-\beta]$. Then

$$
U=\sup_{p,q\in B}|J(p,q)|,\qquad
J(p,q)=\sum_{j,k}p_jq_k\sin\big(\pi|2j-2k-1|/2\big).
$$

Specifically, ZC pp. 3–4 treat separated local limits after arbitrary common translations. Pages 5–7 give the converse for each fixed profile, by moving its spectrum inward and correcting the finite polynomial while preserving its factor $(1+z)^m$. Applying the converse separately at the same orders and with the same center gives a pair on $0,\ldots,2m$ with **all** required alternating moments zero. The exchange is continuous in the two probability vectors in $\ell^1$ by the unit kernel bound. These results are inputs to the identification with the physical limit.

For the infinite problem we use two real kernels

$$
K(d)=3\int_I e^{id\theta}d\mu,\qquad
c_d=\int_{-\beta}^{\beta}\frac{2e^{-id\theta}}{1+e^{i\theta}}d\mu .
$$

For a summable nonnegative sequence the gap condition is equivalent to $K*p=0$ by Fourier uniqueness and continuity. Also $J=\sum p_jq_k c_{k-j}$ on $B$. Indeed the signed sine sum over $j$ is $2\sum_{j\le k}(-1)^{k-j}p_j$ because $P(\pi)=0$. This tends to zero at both ends and its sum with the previous value is $2p_k$. The convolution with $c$ solves the same recurrence and decays at both ends, giving equality.

We have $|K|\le1$, $|c|\le2$, and for $d\ne0$,

$$
|K(d)|\le1/|d|,\qquad |c_d|\le4/|d|.
$$

The first follows from $K(d)=(-1)^d\sin(\pi d/3)/(\pi d/3)$, the second by parts since the multiplier and its derivative have modulus at most two. The entries are effectively computable, for instance $c_{-d-1}=c_d$, $c_0=2/3$ and $c_d+c_{d-1}=2\sin(d\beta)/(\pi d)$ for $d>0$.

## 2. Finite lower programs and designs

Use $N=9m'^2$ for integers $m'\ge1$, independently of the physical order $m$. On the cyclic group of size $N$ form the polytope of probabilities $a$ whose discrete Fourier transform vanishes at all grid frequencies in $I$. Its coefficients are real algebraic after separating real and imaginary parts. List all vertices. For each vertex take the **lift**

$$
p_j=a_{j\bmod N}\left(\frac{\sin(\pi j/N)}{\pi j/N}\right)^2 ,
$$

with factor one at zero. Its Fourier series is exactly the periodic piecewise linear interpolant of the discrete transform at the grid points $2\pi k/N$. Indeed the periodic tent of height $N$ and half-width $2\pi/N$ has Fourier coefficients equal to the squared sinc factor. Translate and weight these tents by the discrete transform divided by $N$ and use finite Fourier inversion. As both gap endpoints are grid points the interpolant is zero throughout the gap. Normalization follows at zero and positivity is immediate.

Let $L_N$ be a nonnegative rational lower approximation to the largest absolute exchange over pairs of lifted vertices, within $1/N$. Compute certified lower and upper intervals for each pair to width less than $1/N$, retaining the pair with largest lower endpoint (ties by lexicographic order). For example truncate symmetrically, use computable coefficient intervals and bound the omitted exchange by one minus the product of retained masses. This procedure terminates since both masses tend to one. Fix any deterministic interval routine for these steps and intersect all bounds with $[0,1]$ after taking absolute values. Bilinearity gives the same exact maximum on the whole polytope as on vertex pairs.

Periodize any fixed $p\in B$ modulo $N$. Its discrete transform samples $P$, so this vector is feasible. Lifting the periodization converges coordinatewise to $p$ and hence in $\ell^1$ by unit mass. Apply this to both inputs of any fixed pair. Thus $L_N\to U$ with $L_N\le U$ for every $N$. This is an inner approximation by genuinely band-limited probabilities.

## 3. Finite upper programs

Write $h=\sqrt N$. Let $w_j=1$ for $|j|\le N$, decrease it linearly to zero at $N+h$ in absolute index, and keep it zero thereafter. Put $D=\sum w_j$. Replace $K,c$ on $[-8N,8N]$ by rationals $\widetilde K,\widetilde c$ within $1/(4N)$ entrywise, for example by dyadic interval refinement. Let $R_N$ be the rational polytope on $[-4N,4N]$ defined by

$$
p_j\ge0,\qquad \sum p_j\le1,\qquad
\left|\sum_j p_j\widetilde K(i-j)\right|\le 1/N\quad(|i|\le2N).
$$

Every translated restriction of a probability in $B$ qualifies, since the discarded tail contributes at most $1/(2N)$ to each test. For $p,q\in R_N$ let $x_j=w_jp_j$, $y_j=w_jq_j$, $X=\sum x_j$, $Y=\sum y_j$. Define

$$
T_N=\max_{p,q\ {\rm vertices\ of}\ R_N}
\frac{2|\sum_{j,k}x_j y_k\widetilde c_{k-j}|}{X+Y},\qquad
H_N=T_N+\frac1{4N}+\frac{10}{h}.
$$

Set $0/0=0$. The inequalities with either sign after clearing the denominator extend to all of $R_N\times R_N$ by separate affinity. Replacing the rational kernel by $c$ costs at most $1/(4N)$ in the ratio because $2XY\le X+Y$.

Apply this inequality to the restrictions around every integer center of any fixed pair in $B$. Sum before taking the absolute value, then divide by $D$. The total denominator is $2D$, and the resulting exchange has each coefficient $c_d$ multiplied by

$$
b_d=\frac{\sum_i w_i w_{i+d}}D\in[0,1].
$$

All sums converge absolutely. If $|d|\le h$, the overlap of the plateaus gives $b_d\ge(2N+1-h)/(2N+1+2h)$. Otherwise $|c_d|\le4/h$. Hence $|c_d|(1-b_d)\le10/h$ for every $d$. This proves $U\le H_N$.

## 4. Why the outer bound is sharp

Consider maximizing pairs for $T_N$ extended by zero, along a subsequence realizing the upper limit, and take further subsequences so the masses tend to $X_*,Y_*$. We may use the true $c$ up to a vanishing error. If either mass tends to zero, the ratio tends to zero by $|c|\le2$. Assume both limits are positive.

Fix $\epsilon>0$ and mark indices where $x_j\ge\epsilon$. There are at most $1/\epsilon$. Pass to a subsequence with fixed count and with each difference of marked indices either fixed or tending to infinity in modulus. Choose one marked center in each bounded-distance class. At every fixed offset from each center take simultaneous coordinate limits of $p,q$ and of the weights, passing to a diagonal subsequence. The limiting weight is constant in each class because the slope is at most $1/h$.

The unweighted limits satisfy the gap equations at every offset. Indeed the centers are within $N+h$ of zero, so each fixed test eventually occurs. Outside distance $M$ from that test the contribution of the true kernel is at most $1/M$ by the mass bound. Inside it the finite sum passes to the limit, with rational errors tending to zero. Hence the local limits of $x,y$ are zero or multiples of members of $B$. Call their masses $\alpha_i,\eta_i$ in class $i$. Disjointness of all fixed-width windows for large $N$ gives $\sum\alpha_i\le X_*$ and $\sum\eta_i\le Y_*$.

For clarity, restrict only the $x$ index in the numerator sum to windows of a fixed radius around the centers, large enough to include every mark. For each window the interactions with all of $y$ converge to the corresponding local interactions, by the decay of $c$ and the unit mass bound. Outside the windows, for each $k$, the sum over $x_j$ with $|j-k|\le M$ costs at most $2(2M+1)\epsilon$ in absolute value, and all remaining offsets cost at most $4/M$. Now send the window radius to infinity. Thus

$$
\limsup\left|\sum x_j y_k c_{k-j}\right|
\le U\sum_i\alpha_i\eta_i+2(2M+1)\epsilon+4/M .
$$

The product sum is at most $X_*Y_*$ independently of the subsequence and marks. Take $\epsilon$ arbitrarily small at fixed $M$, then $M$ arbitrarily large. It follows that $\limsup T_N\le 2U X_*Y_* /(X_*+Y_*)\le U$.

Consequently the following two-sided approximation uses finitely many operations at each stage.

$$
\boxed{\displaystyle U=\lim_{r\to\infty}\max_{1\le s\le r}L_{9s^2}
=\lim_{r\to\infty}\min_{1\le s\le r}H_{9s^2}.}
$$

Stop when the two displayed running bounds differ by less than the requested positive rational tolerance. This test must terminate. No unknown error constant enters the test.

## 5. Existence of maximizers and the physical arrays

The retained lift pairs of Section 2 form a specified maximizing sequence. If limiting maximizers are desired, translate each pair jointly to put the largest first-profile atom at zero (leftmost tie). That atom is bounded below along the tail of the sequence. Otherwise the near and far estimate of Section 4 with $\epsilon=\|p\|_\infty$ would contradict $U>0$. For any coordinatewise convergent subsequence write $a,b$ for its limit masses. The limits obey the gap equations by decay of $K$, and $a>0$.

Repeat the marked argument without weights, always including the center zero. Its class contributes at most $Uab$ and all other classes together at most $U(1-a)(1-b)$. Removing the remainder as before gives $1\le ab+(1-a)(1-b)$, forcing $a=b=1$. Thus convergence is in $\ell^1$ and the limiting pair attains $U$. One precise selection is to minimize successive coordinates $p_0,q_0,p_1,q_1,p_{-1},q_{-1},\ldots$ on the compact set of subsequential limits, retaining the previous minima. This uniquely specifies a pair, without asserting computability of individual coordinates of this selected optimizer.

Alternatively, to realize any target error $\delta>0$ with the original exact moment constraints, first compute a certified upper bound within $\delta/2$ of $U$. At increasing physical orders enumerate the rational vertices of the original moment polytope and take the first vertex pair with absolute exchange above that upper bound minus $\delta$. This terminates by the ZC reduction. The same search succeeds at every sufficiently large order. It requires no approximate moment cancellation.

## 6. A numerical enclosure independent of the program sizes

Write $A=3\sqrt3/(2\pi)$, $s=\sum p_j^2$, $v=\sum p_jp_{j+1}$ and $z=\sum p_jp_{j+2}$. ZC give $s\le C_0=(4-2A)/9$. Each residue class modulo three has mass $1/3$ by $P(\beta)=0$. Unordered pairs in distinct classes therefore have mass $1/3$. Between different indices in the same class $K=0$. We have $K(1)=-A$, $K(2)=A/2$, and $K(d)\ge-A/4$ for $d>2$ since $K(d)$ equals $-A/d$ or $A/d$ at positive residues one or two. Hence $\sum p_i p_j K(i-j)=0$ implies

$$
s\le 2A\left(v+\frac{1/3-v-z}{4}-\frac{z}{2}\right),\qquad
v-z\ge\frac{2s}{3A}-\frac19 .
$$

To strengthen the ZC chord majorant, write $x=\cos\theta$, $y=\sqrt{2/(1+x)}$. In the open range $1<y<2$ we have

$$
\frac{5/3-2x/3-y}{(1-x)(x+1/2)}
=\frac{y^2(3y+2)}{3(y+1)(y+2)}\ge\frac5{18}
$$

since both $y/(y+1)$ and $y/(y+2)$ increase. The resulting polynomial majorant extends to the endpoints and $(1-x)(x+1/2)=(\cos\theta-\cos 2\theta)/2$. Integration gives

$$
\begin{aligned}
\int_{-\beta}^\beta\sec(\theta/2)|P|^2d\mu
&\le\frac53 s-\frac{29}{36}(v-z)-\frac23 z\\
&\le\left(\frac53-\frac{29}{54A}\right)C_0+\frac{29}{324}<0.354680 .
\end{aligned}
$$

Weighted Cauchy–Schwarz for $P,Q$ gives this same upper bound for $|J|$.

Take ZC's $p^{(0)}$, with $p_0=p_1=1/3$ and $p_j=A/[3j(j-1)]$ at $j\equiv2\bmod3$, otherwise zero. For the second profile put $B_k=|\binom{2/3}{k}|$ for $k\ge1$ and

$$
a=\frac{1}{3(1+\sum_{k\ge1}B_k/(3k-1))},\quad
q_0=\frac13,\quad q_{\pm1}=a,\quad
q_{\pm(3k-1)}=\frac{aB_k}{3k-1}.
$$

Other entries vanish. The binomial series at the negative endpoint gives $\sum B_k=1$ by monotone convergence. The profile has unit mass. Define

$$
f(z)=a\left(1-\sum_{k\ge1}\binom{2/3}{k}\frac{z^k}{3k-1}\right).
$$

Then $f(-1)=1/3$ and $zf'-f/3=-a(1+z)^{2/3}/3$. Both series for $f,f'$ converge absolutely up to the circle. For $|\tau|\le\pi/3$,

$$
Q(\pi+\tau)=1/3-2\operatorname{Re}\big(e^{-i\tau}f(e^{3i\tau})\big).
$$

The derivative of the expression inside the real part is $-ia e^{-i\tau}(1+e^{3i\tau})^{2/3}$, purely imaginary in the interior by the principal branch. At the endpoint the real part is $1/6$, proving the required gap.

The accompanying integer check rounds both sequences down entry by entry and charges the entire missing product mass against the sign kernel. It bounds the normalization tail after $n$ terms by $(1-\sum_{k\le n}B_k)/(3n+2)$. At $n=50000$ it gives

$$
0.264847987\le J(p,q)\le 0.264850440 .
$$

This improves the previous trial value. The approximation theorem is separate from this numerical enclosure. The value of $U$ and explicit optimal profiles remain open.
