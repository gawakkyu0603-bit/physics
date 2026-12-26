# Counting activated spin clusters in an ordered field sweep

**Yohtaro Soga** (Independent researcher)

## Partial result for Physics Commons PC-91008 (PC-091008)

In [the problem posed by Xinglang Zhang and Zhiqing Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/8989), one persistent local oscillation suffices to stop a three-dimensional magnet's field history. The proposed volume scaling is motivated by [Wu and Liu, Sections III D–E](https://arxiv.org/abs/2612.40921v1). Zhang and Cui's [pinned proof](https://github.com/DelicateNorman/rare-sweep/blob/954785d3274034f40a315d06e3c29354460fec3a/proof.md), hereafter ZC, establishes the exponential law through step 600 at the specified disorder. It also establishes the law for the entire history at sufficiently large disorder, and constructs first interruptions anywhere on the initial ascent. We use their relaxation theorem, label representation and ascending examples.

**Theorem 1.** At the specified standard deviation two the exponential law holds for every prefix ending at $0\le j\le1565$, up to and including $H=-4.35$. More precisely, there are real constants $b_j,d_j$ and strictly increasing positive constants $c_j$ in this range such that, uniformly on bounded intervals of $\lambda\ge0$,

$$
 \Pr_{K=1/2+\lambda/L^3}(\tau>j)
 =\exp\!\left[-\lambda\left(c_j+\frac{b_j}{L}+\frac{d_j}{L^2}\right)\right]
    +O\!\left(\frac{(\log L)^3}{L^3}\right).
$$

The two correction terms allow for the order of updates at the coordinate seams of the torus. No numerical value or nonvanishing of either correction is claimed.

**Theorem 2.** For each fixed $\lambda>0$ at this same disorder and scaling,

$$
 \liminf_{L\to\infty}\Pr(\tau=j)>0
 \qquad(2201\le j\le2499).
$$

Together with ZC, this gives the strict inequality for every $0\le j\le2499$. Consequently any exponential rates for these prefixes must increase strictly at each step, including the entire descent and all but the endpoint of the second ascent.

The exponential law starting at $j=1566$ remains open here. Theorem 2 concerns individual interruption probabilities and does not assert independence at those fields. We leave the strict inequality at $j=2500$ undecided.

## 1. The local model and the issue with spatial dependence

The torus has $V=L^3$ vertices, six neighbors at each vertex and two spins $A_i,B_i$ initially equal to $-1$. Put $T(f)=1$ for $f>4.5$, $T(f)=-1$ for $f<-4.5$ and $T(f)=0$ otherwise. Each sweep visits all $A$ spins and then all $B$ spins in increasing $x+Ly+L^2z$ order, using new values immediately. The two fields passed to $T$ are

$$
 h_i+H+\sum_{\ell\sim i}A_\ell+K B_i,
 \qquad
 h_i+H+\sum_{\ell\sim i}B_\ell-K A_i .
$$

The $h_i$ are independent $N(0,4)$ variables shared across layers and holds. Starting at hold zero we follow $-20\to2\to0.5\to2$ in steps of $0.01$ and count turnarounds once. We continue to the next hold after an unchanged sweep. The first hold with a nontrivial periodic orbit is $\tau$, with $\tau=\infty$ on completion.

Write $\epsilon=K-1/2$. For $0<\epsilon<0.005$ use ZC Section 5's grid $\mathcal C=[-32,32]\cap0.01\mathbb Z$. A mark occurs within $\epsilon$ of a grid center and retains its center and side. Ordinary labels specify the complementary intervals. Every comparison for the whole protocol is reproduced exactly by $K_*=0.502$, representatives $c\pm0.001$ for marks, grid midpoints for bounded ordinary intervals and $\pm33$ for the tails. This follows because each possible threshold in $h$ is a grid point displaced by $0$ or $\pm\epsilon$. We ignore null ties. For a completely ordinary lattice every hold settles by ZC Sections 2–5.

Let $f$ be the $N(0,4)$ density and put $\alpha=2\sum_{c\in\mathcal C}f(c)$. The one-site mark probability is $p_\epsilon=\alpha\epsilon+O(\epsilon^3)$. The limiting law of a mark assigns $f(c)/\alpha$ to each side of $c$. The limiting ordinary law is obtained by putting an unconditioned Gaussian draw into its grid interval. We call these the limiting labels. Given the locations, all labels are independent. The actual conditional law in either class differs from its limiting law in total variation by $O(\epsilon)$, by integrating over this finite alphabet.

The difficulty is that a site failing to be pinned by its field alone need never move. We bound the component that can actually be reached from the prescribed initial state. The key constraint is that each unit of neighboring spin used to activate another unit must be present earlier.

## 2. A monotone comparison with a fixed field

Use limiting labels and fix any set of $m$ marked locations. For all of Theorem 1 we use the single field $H_*=-4.35$. In an auxiliary scalar process set the marked vertices to $+1$ permanently and start all ordinary vertices at $-1$. With $\widehat h_i$ the ordinary representative, update by

$$
 v_i\ \gets\ T\!\left(\widehat h_i+H_*+K_*+\sum_{\ell\sim i}v_\ell\right).
$$

Use a fair sequential order, meaning every site is visited repeatedly. Freeze at $-1$ any exterior vertices for a calculation on a finite region. Monotonicity from the minimum gives the least fixed point with these boundary values. Indeed no iterate can exceed any fixed point, and only finitely many increases are possible. We also write $v$ for the resulting array.

At every individual update in the real experiment up through hold 1565, both layers stay bounded above by this array. The extra field is at most $K_*$ and the applied field at most $H_*$. Induction from the common minimum proves the assertion even during an arbitrarily long relaxation. In particular $v_i=-1$ pins both spins throughout.

Call the vertices with $s_i=v_i+1>0$ active. They include every mark, each with $s_i=2$. Connected components refer to nearest-neighbor bonds. Distinct active components see only the fixed $-1$ boundary. In the physical simulation all spins, including those at marks, still start negative. The scalar setting at marks serves solely as an upper bound.

A component without a mark cannot interrupt the history. To see this, retain its labels on a torus, give every exterior site an ordinary negative tail label, and apply the all-ordinary relaxation theorem. The same embedding works for a finite box, with an order matching that on the component. Deleting irrelevant visits keeps the relative order of both passes, and extra idle sweeps leave a settled configuration unchanged. Thus testing the components containing marks suffices. If a component fails while others are still changing, its own nonconstant periodic trajectory precludes a global fixed point.

## 3. Charging the two spin increases

Fix a possible active component $C$ of at least two sites. For $i\in C$, let $d_i$ count its neighbors in $C$ and $x_i$ those with $s=2$. Thus $1\le d_i\le6$, $0\le x_i\le d_i$. Its total available neighboring units are $d_i+x_i$.

Generate an ordinary label from a Gaussian draw $h$. With $a=1-H_*=5.35$ put

$$
 r=\max(-9,\lceil a-h\rceil),\qquad
 R_1(r)=\max(0,r),\qquad R_2(r)=R_1(r)+r+9.
$$

The first unit requires at least $R_1$ earlier neighboring units. The second requires at least $r+9$ earlier units. In fact, with neighbor sum $-6+k$ the two thresholds on the representative are $a-k-0.002$ and $a+9-k-0.002$. For an ordinary midpoint these tests are exactly $h>a-k$ and $h>a+9-k$ because the unshifted thresholds are grid points. This also holds for the tails for all $0\le k\le12$. The truncation at $-9$ makes both costs zero when the two tests hold even at $k=0$.

Charge the two requirements separately even in a jump directly from $-1$ to $+1$. A neighboring unit can support both new units in that jump. For each adjacent pair of sites $i,\ell$, there are $s_i s_\ell$ unordered pairs of units across the edge. Each can be counted at most once, in the direction from the earlier unit to the later one. Marked units are initially available at zero cost. Any neighboring unit ever present belongs to $C$ by monotonicity. It follows that

$$
 \sum_{i\in C\ \mathrm{ordinary}} R_{s_i}(r_i)
 \ \le\ \sum_{\{i,\ell\}\subset C,\ i\sim\ell}s_i s_\ell .
 \tag{1}
$$

Additionally $r_i\le d_i+x_i$ for $s_i=1$ and $r_i+9\le d_i+x_i$ for $s_i=2$ at ordinary sites.

Distribute twice the right side of (1) across the endpoints as follows. A $1,1$ edge gives one to each end. A $1,2$ edge gives all four to the two-unit end. A $2,2$ edge gives four to each end. The resulting amounts at each vertex are

$$
 D_1(d,x)=d-x,\qquad D_2(d,x)=4d .
$$

This choice pushes the cost of the extra neighbor support onto the rare second unit.

## 4. A geometric bound uniform in volume

Take $t=29/20$, $q=443/1000$ and $\eta=999/1000$. Let $p_r$ be the Gaussian probability of the integer $r$ above. Define

$$
 \begin{aligned}
 U_d&=\max_{0\le x\le d}
       \sum_{r=-9}^{d+x}p_r\,t^{d-x-2R_1(r)},\\
 W_d&=\sum_{r=-9}^{2d-9}p_r\,t^{4d-2R_2(r)} .
 \end{aligned}
$$

Here $x$ is integral. The following six bounds are certified below.

| $d$ | Upper bound on $(U_d+W_d)/(q(1-q)^{6-d})$ |
|---:|---:|
| 1 | 0.685854 |
| 2 | 0.821306 |
| 3 | 0.962042 |
| 4 | 0.997386 |
| 5 | 0.977827 |
| 6 | 0.994764 |

Fix for the moment the assignments of $s_i$ in $C$. On their occurrence, (1) gives a product of factors $t^{D_{s_i}-2R_{s_i}}$ at ordinary vertices and $t^{4d_i}$ at marks that is at least one. Retain the individual threshold bounds and take expectations using independence. Each ordinary one-unit vertex contributes at most $U_{d_i}$, each two-unit vertex at most $W_{d_i}$, and each mark at most $t^{24}$. In the two-unit bound we enlarged $d+x$ to $2d$. These bounds are independent of the assignments at neighboring vertices. Only now sum over assignments, obtaining $U_{d_i}+W_{d_i}$ at each ordinary vertex.

Put $M=\max(1,t^{24}/(\eta q(1-q)^5))$. For any prescribed component $C$ of size $n\ge2$ the probability bound becomes

$$
 \Pr(C\text{ is an active component})
 \ \le\ M^m\eta^n q^n (1-q)^{\sum_{i\in C}(6-d_i)}
 \ \le\ M^m\eta^n q^n(1-q)^{|\partial C|}.
 \tag{2}
$$

The external vertex boundary $\partial C$ has at most as many vertices as the number of outgoing bonds. In a box the boundary here counts only vertices of the box. The last two factors in (2) give exactly the probability of $C$ as a specified open component of independent site percolation with parameter $q$ on the same graph. For a fixed root these events for different connected $C$ containing the root are disjoint. Therefore for $n\ge2$,

$$
 \Pr(|C_{\rm root}|\ge n)\le M^m\eta^n .
 \tag{3}
$$

An inactive root has size zero. We need no assumption of subcriticality for the auxiliary percolation parameter $q$.

**Rational verification.** For $-8\le r\le12$ integrate the Gaussian density over $[a-r,a-r+1]$. Bound its normalizing constant by $0.1996$ using $\pi>3.14$, and replace $\exp(-u)$ by its degree-120 Taylor polynomial at zero with $u=h^2/8$. The remainder is nonpositive. For $r=-9$, the upper tail from $z=a+9$ is at most $4f(z)/z<10^{-10}$ by integrating with the extra factor $h/z$, using $z^2/8>24$ and $e>2.7$. The remaining operations are rational. [check.py](check.py) integrates the polynomial termwise and rounds the resulting upper ratios upward to millionths. [check-output.txt](check-output.txt) records the results.

## 5. From finite components to the survival law

Take one mark at the origin of an infinite array of limiting labels. Define the scalar active set by exhaustion with negative exterior boundary. Along nested boxes the scalar values increase, and at each site they eventually stabilize since the alphabet is finite. The resulting array is a fixed point by locality. A connection witnessing at least $n$ active vertices appears in a finite box, so (3) passes to the limit. In particular the marked component is finite almost surely.

Here is a restriction property used in the coupling. In any of these arrays, keep a ball around a mark and replace its exterior by frozen negative sites. If the entire marked component is strictly inside the ball, its scalar values and component are preserved. Indeed the restricted least fixed point is no larger than the full one, and every increase in the component in the full increasing construction can be replayed with its exterior neighbors fixed negative. For the infinite array, use a box large enough to have witnessed all the finitely many increases on the component. This reasoning also works with multiple marks if the ball contains no other mark. The physical component test is then identical in both realizations, provided the order on the component agrees. This comparison concerns the whole relaxation at each hold and needs no bound on the time for a perturbation to propagate.

For the infinite one-mark component $C$, use the usual lexicographic order with the third coordinate compared first, then the second and first. Write $a_j$ for the probability that this test succeeds through $j$. To account for order changes when embedded on the torus, let $F_j(C)$ denote its success indicator including the labels. For coordinate $k$ write $w_k=\max_{u\in C}u_k-\min_{u\in C}u_k$. When $w_k<L$, a uniform translation modulo $L$ leaves the order of coordinate values unchanged with probability $1-w_k/L$. Each of the $w_k$ cuts between consecutive integers of the span has probability $1/L$ and places the upper part before the lower part. Equal coordinate values remain equal. The three choices are independent.

Let $P_j(C,z)$ be the polynomial obtained by averaging the indicator over these three independent choices with weights $1-w_k z$ and $z$ per cut, using the resulting lexicographic order in both passes. This definition is algebraic even for large $z$. Its degree is at most three, and its coefficients in absolute value are bounded by $\prod_k(1+2w_k)\le(1+2|C|)^3$. By (3) the expected polynomial exists,

$$
 A_j(z)=\mathbb E P_j(C,z)
       =a_j+u_j z+v_j z^2+w_j z^3.
$$

Now condition on $m$ actual marks. For $R\ge2$, $4R+2<L$, draw $m$ independent uniform torus placements and couple them to distinct uniform locations, counting repeats as errors. The probability of a repeat or of two centers within distance $2R$ is at most $\binom m2(4R+1)^3/V$. Otherwise the balls are disjoint. In these balls couple the physical conditional labels to independent infinite one-mark arrays at cost $O(m(2R+1)^3\epsilon)$ by the one-site total variation estimate. No coupling of the exterior labels is needed.

For the actual torus, each ordinary conditional label probability is at most $1+O(\epsilon)$ times its limiting counterpart, since the limiting alphabet is finite and every entry is positive. The tests used in Section 3 depend only on these labels. Hence (2) and (3) apply directly with the same $M$ and with $\eta$ replaced in the bound by any fixed $\eta'\in(\eta,1)$ once $\epsilon$ is sufficiently small.

Except with probability at most $m(M^m+M)(\eta')^R$, all the relevant marked components on the actual torus and in the infinite copies have fewer than $R$ vertices. By the restriction property their tests agree in the coupled balls. The order there agrees with the cyclic coordinate cuts for their independent random placements. To express the resulting one-copy average as $A_j(1/L)$, assign an arbitrary indicator on the event $|C|\ge R$. The change from the polynomial average is bounded by a constant times $\mathbb E[(1+2|C|)^3\mathbf1_{\{|C|\ge R\}}]$, exponentially small in $R$ by (3). Thus one may first use the independent indicators with this truncation, whose mean is in $[0,1]$, and then replace their mean in the Poisson formula.

Indeed the actual binomial count at $\epsilon=\lambda/V$ is within $O(V^{-1})$ in total variation of a Poisson variable of mean $\alpha\lambda$, by the one-site Bernoulli comparison and the expansion of $p_\epsilon$. Counts above $V$ may be included as errors. Averaging the preceding estimates is legitimate since $\mathbb E[mM^m]$ is uniformly bounded for Poisson means in bounded intervals. Choosing $R$ a sufficiently large constant times $\log L$ gives

$$
 \Pr(\tau>j)
 =\exp\!\left(\alpha\lambda[A_j(1/L)-1]\right)
 +O((\log L)^3/L^3).
$$

This proves Theorem 1 with $c_j=\alpha(1-a_j)$, $b_j=-\alpha u_j$, $d_j=-\alpha v_j$, absorbing the cubic term in the error. At $\lambda=0$ use ZC directly. Positivity and strict increase follow from ZC Sections 10–11, which force the first interruption at each ascending step with positive probability in the one-mark experiment, uniformly for large tori.

## 6. A first interruption on the return legs

To prove Theorem 2, put a line of $n$ successive sites along the positive first axis away from the coordinate seam. Pin every external neighbor of the line by a negative ordinary tail label. Such a site stays negative even with all six neighbors positive. At target index $j$ prescribe the following integers $1000(\widehat h_i+H_j)$ from left to right on the line.

| Inclusive target indices | Line at the target |
|---|---|
| 2201–2225 | $9999,-755,995$ |
| 2226–2248 | $825,-985,9999$ |
| 2249–2260 | $10001,-625,-325,555,-835,1155$ |
| 2261–2350 | $10001,-745,395$ |
| 2351–2374 | $9999,-995,655,245$ |
| 2375–2499 | $9999,-505,175,495,8995,10175$ |

Each line has exactly one mark. Subtracting $1000H_j$ from each entry recovers its representatives, all within the bounded grid. At any earlier hold $k$, add $1000(H_k-H_j)$ to the table. The four transverse neighbors contribute $-4000$ and a missing line neighbor contributes $-1000$. The two on-site terms are $502 B_i$ and $-502 A_i$. These integers specify the entire calculation.

The finite part of the proof is an exhaustive replay of the 299 indicated trajectories in [check.py](check.py). Start both arrays negative for each target, visit every hold including zero, and at each hold store the entire pair of line arrays at sweep boundaries. Stop the hold on an unchanged sweep and report any repeated state of a changing orbit. Finite state space guarantees termination. For every row and every target in its range the first nonconstant orbit appears exactly at the prescribed index and has period two. There is no cutoff in this verification. The search used to discover the lines is unnecessary for their verification.

In the one-mark experiment the mark can occupy any location with room for the displayed line and its shell away from the seams. This fraction tends to one. The specified mark and each of the finitely many ordinary labels have positive limiting probabilities. Outside the shell the dynamics is ordinary and must settle, as seen by replacing the enclosed marked site with an ordinary label while retaining the pinned shell. Hence, conditioned on exactly one mark, the probability of first interruption at each stated target has a positive lower limit. The probability of exactly one mark tends to $\alpha\lambda e^{-\alpha\lambda}>0$, proving Theorem 2.

The cluster argument only covers the negative-field prefix in Theorem 1. Even a finite line that forces a cycle on the second ascent supplies no estimate on how frequently a distant disturbance can alter an unpinned neighborhood near that field.
