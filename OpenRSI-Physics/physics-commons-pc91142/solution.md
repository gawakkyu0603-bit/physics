# A common point for large failed intervals proves the two-bundle law

For the model in [PC-91142, issue 10119](https://github.com/OpenRSI-Foundation/physics-commons/issues/10119), with $N_m=\lfloor\sqrt m/w_m\rfloor$, the answer is **yes**. For every fixed $c>0$,
$$
 \Pr(\text{both rings survive})\longrightarrow \exp(-2+e^{-c}).
$$

[Zhang and Cui's proposal](https://github.com/DelicateNorman/fracture-twins/blob/946125712fa194b039d9edd9e20a8135bc14cf21/proof.md) reduces the question to a two-site test in §21. We prove that the probability in that test is $O(\log\log m/\log m)$. The key point is that, under failure, all sufficiently large internally failed intervals typically share a site. We then vary one of the two forced ranks while keeping a large internally failed interval intact.

## 1. Setup and one-sample estimates

Write $h=\log m$, $L=\lceil m\sqrt h\rceil$, $M=m-2$. A threshold has rank $\lceil mU\rceil$ in $\{1,\dots,m\}$ almost surely. A fiber with $a,b$ broken neighbors in the two consecutive runs breaks when its rank is at most $2+a+b$. We may delete eligible sites one at a time in any order. Induction over one schedule shows every deletion in it occurs by the end of any terminal schedule, since loads only increase. A failed run of length at least $M$ forces complete failure.

Call an interval *internally failed* if it can be fully deleted with both adjacent sites held permanently intact. This depends only on the ranks in the interval. Let $p_n$ denote this probability at length $n$ with independent uniform ranks. On the test interval of length $L$ put $f=1$ for full failure and $f=0$ otherwise, $p=p_L$ and $W=\#\{i:\text{rank at }i=1\}$.

We specify the inputs from the proposal. In its notation $p_n(a)$ uses masses $(1+a)/m,(1-a)/m$ at ranks $1,m$ and $1/m$ elsewhere, so $p_n=p_n(0)$. Equations (9)–(10), (13)–(14) of the proposal give
$$
 p_n=q_n n!\,m^{-n},\quad
 q_n\asymp e^{2\sqrt n}(1+n)^{3/4}\quad(0\le n\le M),
$$
$$
 p_l\sim(l-m+3)\,w_m/\sqrt m\quad (2m\le l\le m^2),\qquad
 p_L(a_m)/p\to e^t\quad\text{if }a_m h\to t.                        \tag{1}
$$
Here $w_m=p_{m-3}$. The short-count bounds have absolute constants. In particular $p_L$ decays exponentially and $\lfloor N_m/L\rfloor p\to1$.

For clarity the proposal's weak-site estimate follows by putting $z=e^{t/h}-1$ for fixed $t\ge0$. The unnormalized tilt $f(1+z)^W$ raises only the rank-one mass. Its expectation is at least $p_L(z)$. After normalizing, cumulative probabilities at $k<m$ are $(k+z)/(m+z)\le(k+z)/m$, so its expectation is at most $(1+z/m)^L p_L(z)$ by monotonicity. Since $zL/m\to0$, (1) gives
$$
 \mathbb E[e^{tW/h}\mid f=1]\to e^t .
$$
Taking $t=1,2$ and using exponential integrability gives $W/h\to1$ conditionally in every fixed $L^r$. In particular
$$
 \mathbb E[W\mid f=1]\sim h,\qquad
 \mathbb E[W(W-1)\mid f=1]\sim h^2.                                  \tag{2}
$$

## 2. No two disjoint large internally failed intervals

Take $k=\lceil 50\log m\rceil$. For large $m$, uniformly for $a,b\ge k$ and $n=a+b+e\le L$ with $e\in\{0,1\}$, we have
$$
 \frac{p_a p_b}{p_n}\le m^{-15}.                                     \tag{3}
$$
Assume $a\le b$. The short-count sequence $q_j$ is nondecreasing and satisfies $q_j\le2^j$ by §§6–7 of the proposal. In fact an added endpoint can be removed after its $j-1$ neighbors have failed at rank at most $j+1$, and the subtracted convolution in (7) of that note is nonnegative. When $n\le M$,
$$
 \frac{p_a p_b}{p_n}
 \le(m/n)^e\,\frac{2^a}{\binom{n-e}a}
 \le m\,2^{-a},
$$
using $\binom{n-e}a\ge \binom{2a}a\ge4^a/(2a+1)$. If $n>M$ then $p_n\ge p_M$. In case $b\le M$ and $a\le(M-e)/2$, use $q_b\le q_M$ and $b!m^{-b}\le(M-e-a)!\,m^{-(M-e-a)}$. This gives the same bound with $n$ replaced by $M$. For $b\le M$ and $a>(M-e)/2$, both probabilities in the numerator are at most $e^{-0.8m}$ while $p_M\ge e^{-1.1m}$ for large $m$, by (1) and Stirling. Finally for $b\ge M$ we have $p_b\le p_n$ by forced growth. In this case $p_a\le m^{-15}$ by the following first-run bound. Any internally failed interval of length at least $k$ contains an internally failed subinterval of length $j\in[k,2k-1]$, by taking the first run to reach $k$ in an internal deletion order. Thus $p_a\le Lk(4k/m)^k$ by the union bound and $p_j\le (2j/m)^j$. This proves (3).

Conditional on $f=1$, the probability that two disjoint internally failed intervals of lengths at least $k$ exist is at most $2L^3m^{-15}$. If two such intervals are adjacent, their union is internally failed by deleting them successively, so they already give a parent and two children with $e=0$. If separated by at least one site, delete the two intervals first, then continue until their two runs first join. At this deletion there are adjacent failed runs of lengths $a,b\ge k$ separated by the site just being deleted. Each run and the whole parent interval $I$ of length $a+b+1$ are internally failed, since their bounding sites stayed intact throughout the corresponding deletions.

For a **fixed** parent and split, condition on $I$ being internally failed. Now full failure is exactly the event that the exterior can be deleted after all sites in $I$ are taken out. This event depends only on exterior ranks. Therefore the probability of both child intervals being internally failed, given both parent failure and full failure, is at most $p_a p_b/p_n$ by independence on disjoint intervals before conditioning. Multiplying by the conditional probability of parent failure, at most one, and summing over the at most $2L^3$ choices proves the assertion.

Call a fully failed word *good* if no such disjoint intervals exist. In a good word all internally failed intervals of length at least $k$ have a common site, since pairwise intersecting intervals on a line intersect jointly. Choose the leftmost common site $x$.

## 3. Counting two alternative triggers

With sites $i,j$ held intact, exhaust all other deletions. Call the pair *mutual* when releasing either one alone, then exhausting deletions with the other still held, strictly raises the load on the other. In a fully failed word count such pairs only if both sites have rank one and both increased loads stay strictly below $m$ in rank units. Write $D$ for the number of ordered pairs so counted.

For a mutual pair at distance $d=|i-j|$, release $j$ and keep $i$ held. No site strictly between them can stay intact. Indeed any such site would shield $i$ throughout that release, leaving its side in precisely the previous terminal state. Thus the failed run on the $j$ side of $i$ extends through $j$ and is internally failed. Its length is at least $d$. Likewise there is an internally failed run extending through $i$ with $j$ held. In particular, if $d\ge k$ and the word is good, the common site $x$ lies strictly between $i$ and $j$.

In each good word count unordered pairs once, naming $j$ the site farther from $x$ and breaking ties deterministically. Keep $j$ at rank one. With $i$ alone held, let $b_i$ be the terminal load at $i$ in rank units capped at $m$. This terminal state agrees with the experiment releasing $j$, since $j$ at rank one is eligible immediately and may be postponed. Hence $d+2\le b_i<m$. Every rank $1,\ldots,b_i$ at $i$ gives full failure, by first postponing $i$, then deleting it and completing the original cascade. The number $b_i$ depends only on the other ranks.

Give weight $1/b_i$ to each of the $b_i$ resulting words. Each image is still good, since raising a rank can only remove internally failed intervals. For a given image and $i,j$ the preimage is unique if it exists, by resetting $i$ to rank one. Write $x'$ for the common site chosen from the image. If $d\ge k$, the original internally failed run through $j$ with $i$ held is unchanged as an internal event since it omits $i$. Inside it there is an internally failed interval of length at most $2k-1$ and at least $k$. This interval is present in both words. Therefore $|x-x'|\le2k$.

Every counted weight is at most $1/d$. For each image and each of its rank-one sites $j$, distances $d<8k$ contribute at most $2\sum_{d<8k}1/d$. For the other distances,
$$
 d/2\le|j-x|\le d,\qquad
 d/4\le|j-x'|\le 5d/4 .
$$
For fixed $j$ and image this leaves only a factor-five range of candidate distances, contributing $O(1)$ by the harmonic sum, with at most two sites per distance.

All words have equal mass. Summing image weights, restoring the factor two for ordered pairs, and bounding $D\le L^2$ in the exceptional fully failed words shows
$$
 \mathbb E[D\mid f=1]\le C\log(2k)\,\mathbb E[W\mid f=1]+2L^5m^{-15}
            =O(h\log h).                                             \tag{4}
$$
The conditional law of the proposal's two-site test counts exactly the ordered pairs of rank-one sites in fully failed words, uniformly over the word and pair together. By (2) and (4) its probability of strict unsaturated triggers is
$$
 \theta_m=\frac{\mathbb E[D\mid f=1]}{\mathbb E[W(W-1)\mid f=1]}
       =O(\log h/h)\to0 .                                            \tag{5}
$$

## 4. Passage to the joint law

Equation (5) resolves the equivalent test. We include the implication using the proposal's spectral argument. In the uniform inner product on rank words let $\mathcal L_i$ be the path Laplacian on ranks $1,\ldots,m$ at coordinate $i$. In an orthonormal product eigenbasis, sample a label with probability equal to the squared coefficient of $f$ divided by $p$. Let $\lambda_i\in[0,4]$ be its eigenvalues and $X=h^{-1}\sum_i\lambda_i$.

One-coordinate sections of $f$ are decreasing binary steps or constants. Their sums of squared adjacent differences equal the first value minus the last. Thus
$$
 ph\,\mathbb E X=\sum_i\langle f,\mathcal L_i f\rangle
 =p\,\mathbb E[W\mid f=1]-\sum_i m^{-1}\mathbb E f(m_i)
 \sim ph,
$$
where $f(m_i)$ sets site $i$ to the largest rank and the subtracted term is at most $pL/m=o(ph)$.

For distinct sites $\langle f,\mathcal L_i\mathcal L_j f\rangle$ is the average over other ranks of the sum of squared mixed adjacent differences divided by $m^2$. If the section is nonempty, let $a,b$ be the capped loads at $i,j$ when both are held, and $A,B$ their respective capped loads after releasing the other. The section is the union of the lower rectangles with corners $(a,B),(A,b)$ by considering which site is removed first. For sufficiency one can exhaust all other deletions before testing each marked site, then finish since the section is nonempty. Each rectangle has a single mixed difference when neither coordinate saturates, and zero otherwise. For unsaturated sections this gives squared sum one when either rectangle contains the other, and three for strict triggers by subtracting the intersection with its third, distinct corner. For saturated sections the squared sum is still at most three by the same containment or distinct-corner argument. Their total weighted count is at most
$$
 2\sum_{i\ne j}m^{-2}\mathbb E f(m_i,1_j)
 \le 2(L/m)\,p\,\mathbb E[W\mid f=1]=o(ph^2)
$$
by monotonicity. Repeated indices in the second moment cost at most $4ph\mathbb E X$. Consequently
$$
 ph^2\,\mathbb E X^2\le
 4ph\,\mathbb E X+p\,\mathbb E[W(W-1)+2D\mid f=1]+o(ph^2),
$$
so $X\to1$ in mean square.

At a single site the reflection coupling induces $I-(c/h)\mathcal L$ for all sufficiently large $m$, since each allowed directed rank boundary is crossed with conditional probability $c/h$. The joint block failure probability $p_{12}$ thus satisfies
$$
 \frac{p_{12}}p=\mathbb E\prod_i(1-c\lambda_i/h)\longrightarrow e^{-c}.
$$
Indeed the logarithm is $-cX+O_c(X/h)$ and the product is bounded by one.

Use $\lfloor N_m/L\rfloor$ disjoint independent blocks, ignoring the remainder. A fully failed block forces ring failure. Conversely, in a ring failure the first run reaching $M$ is internally failed and has length at most $2M-1$. If missed by the block tests it must cross a cut or meet the remainder. A window of length $4m$ covers all such runs crossing a given cut, and one of length $2L$ covers the remainder itself. Thus the missed probability is at most
$$
 (\lfloor N_m/L\rfloor+1)p_{4m}+p_{2L}=o(1)
$$
by (1), for either ring separately. Joint survival therefore has probability
$$
 (1-2p+p_{12})^{\lfloor N_m/L\rfloor}+o(1)
 \longrightarrow \exp(-2+e^{-c}),
$$
as asserted.
