# A positive exponential rate for uninterrupted conduction on the critical diamond

## Result and scope

Replace a bond by two parallel branches, each consisting of two bonds in series, and repeat for $k$ stages. Write
$$
 H(x)=1-(1-x_1x_2)(1-x_3x_4),\qquad
 p=(\sqrt5-1)/2,\quad b=1-p=p^2,\quad \zeta=4b .
$$
The gate $H$ describes both Boolean conduction and the conduction probability for independent inputs. At $(p,p,p,p)$ it equals $p$ and each partial derivative equals $b$. In observation time the final bonds are independent stationary Bernoulli-$p$ bits, each redrawn at rate $\zeta^{-k}$. Let $q_k(T)$ be the probability of conduction at **every** time in $[0,T]$. This is the rate-one model on $[0,T/\zeta^k]$ in [Xiaotian Li's proposal, PC-91627](https://github.com/OpenRSI-Foundation/physics-commons/issues/15868).

**Theorem.** There exist absolute $c,C>0$ such that
$$
 q_k(T)\le C e^{-cT}\qquad(T>0,\ \zeta^k\ge4T).
 \tag{1}
$$
The limit $q(T)=\lim_{k\to\infty}q_k(T)$ exists, and
$$
 q(T)=\exp(-\lambda T+o(T)),\qquad 0<\lambda\le b.
$$

This is a self-contained presentation of the positive-rate argument of [Yohtaro Soga, #16123](https://github.com/OpenRSI-Foundation/physics-commons/issues/16123). [Cao, #16066](https://github.com/gitchw/physics-commons-contributions/blob/d5ea9c2c3562ea50cbad5199db2ab2ba51c05b67/pc91627/proof.md) established depth monotonicity, the two limits, a predictor method and a constructive asymptotic equivalent. We include the limit arguments here. Cao's separate certificate in §§4–6 sharpens the upper bound to $\lambda<0.26121$. [Feng-Yuan Kuang, #16223](https://github.com/fykuang02/open-problem/blob/f36676dd714a862afb462332bd825e29d3ca7afc/problems/PC-91627/README.md) obtains a sharp depth error at fixed $T$. Neither quantitative result is used below. The value of $\lambda$ and a lower bound by a fixed positive multiple of $e^{-\lambda T}$ remain undetermined by this proof.

**Idea.** If conduction persists, many predictions made one step in advance must be high, except on an exponentially unlikely event. We bound the probability of large errors from $p$ at *every entry of a prescribed list* of sites and times. After spacing out the times, a conditional tail bound pays for most entries unless earlier predictions are unusual. In that case we descend further into the network. The squared deviations gained by this descent more than compensate for the change of time units. This makes induction on the remaining depth possible with a single lag cutoff, regardless of how many times the argument is used.

## 1. Limits, time units and the variance of a prediction

**Association.** Any finite collection of bond samples over time is associated, meaning that increasing functions have nonnegative covariance. In fact, over a gap $u$ a bit at rate $v$ is one with conditional probability $p+(x-p)e^{-vu}$ from state $x$. It can be sampled by an increasing function of $x$ and a fresh uniform variable. Generate the bits at successive sample times in this way, starting with independent bits. For independent coordinates the covariance assertion follows by conditioning on one coordinate at a time, using the one-variable identity $2\mathrm{Cov}(g(X),h(X))=\mathbb E[(g(X)-g(X'))(h(X)-h(X'))]$ for an independent copy $X'$.

**Depth limit.** We recall Cao's finite-demand comparison. Replace one rate-one bond by a gate of four rate-$1/\zeta$ bonds. For the gate indicator, expand the centered function in products of $(x_i-p)/\sqrt{pb}$, orthonormal in product measure. Let $c_i$ be the total squared coefficient of degree $i$, divided by $pb$. Then
$$
 S(y)=\sum_{i=1}^4 c_i y^i,\qquad
 c_i\ge0,\quad S(1)=1,\quad c_1=4b^2,\quad S'(1)=\zeta .
 \tag{2}
$$
Indeed the four singleton coefficients are $b\sqrt{pb}$. The degree-weighted sum of squared coefficients is the sum of the four expected variances when only one bit is random. Each such variance averages to $pb$ times the pivotal probability $b$.

Given conduction at one time, the gate conducts a gap $u$ later with probability $p+b S(e^{-u/\zeta})\ge p+b e^{-u}$ by the eigenvalues of the bit transitions and Jensen's inequality. The comparison extends to arbitrary finite lists of times. Given the full state at the penultimate time, demands before and after it are independent. Their conditional probabilities are increasing by the bit coupling and reversibility, and invariant under branch and within-branch permutations. Conditional on conduction at the penultimate time, the unordered branch counts belong to $(2,0),(2,1),(2,2)$, with representatives ordered coordinatewise. Thus the two probabilities have nonnegative conditional covariance by the one-variable identity above. Induction over the list gives a lower bound $p\prod_i(p+b e^{-u_i})$ for successive gaps $u_i$, the exact single-bond probability.

On any finite grid, fixing the other histories makes joint conduction impossible, automatic, or a demand that this bond be open at a subset of grid times. Replace the depth-$k$ bonds one by one using the comparison with gaps scaled by $\zeta^{-k}$. At each fixed depth, nested dyadic grids including both endpoints detect every failure almost surely by right continuity and finitely many jumps. Consequently $q_{k+1}(T)\ge q_k(T)\ge q_0(T)=p e^{-bT}$. The increasing limit $q$ exists. Association on adjacent intervals, first on grids and then in the limits, gives $q(S+T)\ge q(S)q(T)$. Thus $-\log q$ is subadditive and bounded on bounded intervals. Writing $T$ as a multiple of a fixed length plus a bounded remainder yields
$$
 \lambda=\lim_{T\to\infty}-T^{-1}\log q(T)=\inf_{u>0}-u^{-1}\log q(u)\in[0,b].
$$
It remains to prove (1).

**Predictors.** In a subtree of remaining depth $d$ let $f_d$ be the conduction indicator, $P_s$ the semigroup at bond rate $\zeta^{-d}$, and $Y_s=P_s f_d$. This is a function of the current configuration, with stationary mean $p$. Descending $h$ levels divides both elapsed time and prediction lag by $R=\zeta^h$ to obtain local units. By independence of future redraws, $Y_s$ is the height-$h$ composition of $H$ on the descendant predictors $Y_{s/R}$.

Use the exponents
$$
 r=\log_\zeta 2,\qquad 13/8<r<5/3,\qquad
 \alpha=2(r-1)>5/4,\qquad 4b^2=\zeta^{-\alpha}.
$$
The bounds on $r$ follow from $\zeta^{13}<2^8$ and $\zeta^5>2^3$. Uniformly in $d$,
$$
 \mathrm{Var}(Y_s)\le C s^{-\alpha}\qquad (1\le s\le\zeta^d).
 \tag{3}
$$
Indeed the variance divided by $pb$ is $S^{\circ d}(e^{-2s/\zeta^d})$. This follows from (2) by orthogonality of the centered monomials on independent inputs of mean $p$ and common variance. Put $n=\lfloor\log_\zeta s\rfloor$, $m=d-n$. After $m$ iterations the argument is bounded away from one. To see this write $w=1-y$. The reciprocal of $1-S(1-w)$ is at most $1/(\zeta w)+C$ for $0<w\le1$ by Taylor expansion at zero and positivity elsewhere. Iterate this affine bound on reciprocals and use
$\zeta^{-m}/(1-e^{-2s/\zeta^d})=O(1)$.
On the resulting interval $0\le y\le y_*<1$, (2) gives $S(y)\le \xi y$ for some $\xi<1$ and $S(y)\le 4b^2 y(1+Cy)$. The product of correction factors over the last $n$ steps is bounded by geometric summability. Thus the variance is $O((4b^2)^n)$, proving (3).

## 2. A deterministic gain across levels

We first need the one-sided estimate
$$
 (H(x)-p)_+^r\le\tfrac12\sum_{i=1}^4 (x_i-p)_+^r
 \qquad (0\le x_i\le1).
 \tag{4}
$$
Raise entries below $p$ to $p$ and average within each branch. This increases the left side weakly and decreases the right side weakly. Write the two resulting branch values per input as $p+u,p+xu$, where $0<u\le b$ and $0\le x\le1$ (the zero case is immediate). We need
$$
 \frac{H-p}{u}
 =2b(1+x)+A(x)u-2px(1+x)u^2-x^2u^3
 \le (1+x^r)^{1/r},\qquad A(x)=p(1+x^2)-4bx.
$$
For $x\le9/40$ the derivative in $u$ is bounded below by its value at $u=b,x=9/40$, greater than $0.02$, since $A$ decreases. At $u=b$ the ratio equals one. For $9/40\le x<1$ the correction to $2b(1+x)$ is at most
$$
 \frac{A(x)_+^2}{8px(1+x)}\le0.115(1-x)^2 .
$$
Indeed $A(x)/(1-x)=p(1-x)-(4b-2p)x/(1-x)$ decreases, so it suffices to check $x=9/40$. Both comparisons use $0.61803<p<0.61804$. For $M=((1+x^r)/2)^{1/r}$ the midpoint Jensen gap of $y^r$ on $[x,1]$ is at least $r(r-1)(1-x)^2/8$ and at most $r(M-(1+x)/2)$. Since $\zeta(r-1)/8>0.115$ and $\zeta M=(1+x^r)^{1/r}$, this proves (4), also at $x=1$ by continuity.

Let $z$ be the value of a height-$D$ tree on inputs $x_i$, $D\ge1$, and write $R_*=\zeta^D$. We claim
$$
 \sum_{i=1}^{4^D}(x_i-p)^2\ \ge\ A_1 R_*^\alpha |z-p|^2,
 \qquad A_1=\zeta^{-\alpha}/32 .
 \tag{5}
$$
For $z\ge p$, iterate (4) and compare the power mean of order $r$ to the quadratic mean. This gives $z-p\le R_*(4^{-D}\sum_i(x_i-p)^2)^{1/2}$, sufficient since $4/\zeta^2=\zeta^\alpha$.

The other direction uses a rearrangement also needed for conditional tails. The root complement is a product of two variables $1-z_i z_j$ from the two child pairs. Each factor is itself the value of an $H$-tree of height $D-1$ with bottom inputs $1-x_i x_j$ on disjoint pairs. Indeed if $1-z_i=A B$ and $1-z_j=C E$ then $1-z_i z_j=H(A,B,C,E)$. If $z=p-u$, $u>0$, one factor exceeds $p+u/4$ because $(p+u/4)^2<p^2+u$. Apply the upper bound just proved to that tree (also valid at height zero), and use $|1-x_ix_j-p|\le |x_i-p|+|x_j-p|$. Squaring costs a factor two, proving (5).

**Selecting descendants.** Suppose $n$ entries at a common depth, distinct at any one time, each have a prediction at distance at least $u>0$ from $p$. Descend $D$ levels, keeping the times and dividing the lag by $R_*$. One can select $n'$ descendant entries with deviations at least a common $u'$ satisfying
$$
 n'(u')^2\ge A_2\frac{R_*^\alpha}{(1+D)^2} n u^2,\qquad
 u'\ge a_D u,\qquad A_2=A_1/4,\quad
 a_D=\sqrt{\frac{A_1 R_*^\alpha}{(2D+1)4^D}} .
 \tag{6}
$$
For each original entry sort the absolute descendant deviations $d_1\ge\cdots\ge d_{4^D}$. By (5),
$$
 A_1 R_*^\alpha u^2\le \sum_i d_i^2
 \le\sum_{j=0}^{2D} 2^j d_{2^j}^2 .
$$
For some $j$, all of the first $2^j$ deviations reach $u'=u\sqrt{A_1R_*^\alpha/((2D+1)2^j)}$. Use a common $j$ available for at least $n/(2D+1)$ original entries. This gives (6), including the last singleton rank. There are at most $(2D+1)2^{n4^D}$ possible deterministic thresholds and subsets together. This count permits use of a probability bound for prescribed lists even though the selection depends on the observations.

## 3. A centered bound for a tree with exceptional vertices

Consider an $H$-tree of height $L$ on independent $[0,1]$-valued random leaves, possibly with different distributions. For each vertex $x$ write $X_x,\mu_x,v_x$ for its value, mean and variance. At an internal vertex $\mu_x=H(\mu_1,\dots,\mu_4)$ by independence. Use the fixed constants
$$
 \epsilon=10^{-7},\quad d_*=2\epsilon,\quad
 c_*=0.501,\quad \omega=0.146,\quad \Lambda=0.585,\quad
 \ell=5/4,\quad w=\zeta^{-\ell},\quad
 \gamma=c_*\Lambda^{-r/2},\quad \theta=e^{-300}.
$$
Call a vertex regular if $|\mu_x-p|\le d_*$ and $v_x\le d_*$. If all children are regular then
$$
 (X_x-\mu_x)_+^r\le c_*\sum_i(X_i-\mu_i)_+^r,\qquad
 v_x\le\omega\sum_i v_i .
 \tag{7}
$$
For the first inequality raise $X_i$ to at least $\mu_i$ and write the resulting inputs as $\mu_i+(1-\mu_i)t_i$, $0\le t_i\le1$. Integrate the derivative of the gate along the segment from $\mu$ to these inputs. Replacing all means by $p$ changes the increment by at most $4d_*\sum_i t_i$. Indeed each derivative in distinct variables has modulus at most one, the first derivative in the $i$th variable depends on just the other three, and the multiplier $1-\mu_i$ changes by at most $d_*$. Using (4), the ratio to the $\ell^r$ norm of the positive input increments is at most
$$
 \frac{b/\zeta+16 d_*}{b-d_*}
 <\frac{1.0001}{\zeta}<c_*^{1/r},
$$
where $1.0001^2<2c_*$. The case of zero increments follows by monotonicity. For the variance, expand about the child means into orthogonal centered monomials. The linear coefficients are at most $b+3d_*$ in modulus. Each of the eleven higher-degree terms contributes at most $d_*\sum_i v_i$, since its coefficient is bounded by one. Now $(b+3d_*)^2+11d_*<\omega$.

Assume the root is regular. Stop each descending path at its first vertex with an irregular child, marking that vertex as a terminal. Unstopped paths run to the bottom. The stopping rule depends only on the distributions. At any retained vertex $x$ of **original remaining height** $l$ put
$$
 B_x=\sum_{z\text{ marked at or below }x}w^{\mathrm{dist}(x,z)},
 \qquad b_x=B_x\Lambda^{-rl/2},\qquad
 D_x=(X_x-\mu_x)_+^r\Lambda^{-rl/2}.
$$
We have $4\omega<\Lambda$, $w>0.58>\max(c_*,\omega^{r/2})$ and $1/2<\gamma<4/5$. These follow from the bounds on $p,r$, in particular $1.53^5(0.58)^4<1$ and $c_*^6<(4/5)^6\Lambda^5$. Unfolding (7) with terminal variances bounded by one yields
$$
 v_x\le\Lambda^l+\sum_{z\text{ marked at or below }x}\omega^{\mathrm{dist}(x,z)},
 \qquad \mathbb E D_x\le1+b_x .
$$
The second bound uses $\mathbb E(X_x-\mu_x)_+^r\le v_x^{r/2}$ and subadditivity of that power. At an internal vertex,
$$
 D_x\le\gamma\sum_i D_i,\qquad \gamma\sum_i b_i=(c_*/w)b_x .
$$

We prove
$$
 \log\mathbb E e^{\theta\gamma^{-j}D_x}
 \le 4^j+\gamma^{-j}b_x\qquad (0\le j\le l,\ j\text{ integral}).
 \tag{8}
$$
First prove $j=0$ by induction up the stopped tree. At a bottom leaf $D_x\le1$ and at a mark $D_x\le b_x$. Else independence of the children gives
$$
 \log\mathbb E e^{\theta D_x/\gamma}\le4+(c_*/w)b_x/\gamma .
$$
By concavity of the power $\gamma$ this suffices when $4\gamma+(c_*/w)b_x\le1+b_x$. Otherwise $b_x<(4\gamma-1)/(1-c_*/w)<25$. Use $e^y-1\le y^{1-\gamma}e^y$ for $y\ge0$ and Hölder to get
$$
 \mathbb E e^{\theta D_x}-1
 \le(\theta\mathbb E D_x)^{1-\gamma}
       (\mathbb E e^{\theta D_x/\gamma})^\gamma
 \le(26\theta)^{1/5}e^{54}<1 .
$$
This proves the base estimate. For $j>0$ apply the estimate at $j-1$ to the four children and use $c_*/w<1$. Early marks satisfy (8) directly for all allowed $j$, so the possible unequal path lengths cause no loss.

Let $B$ denote the root's marked weight. For every $z>0$, with $\kappa=3/8$ and $j=\lfloor\kappa L\rfloor$, exponential Markov applied to (8) gives
$$
 \Pr(X_{\rm root}-\mu_{\rm root}\ge z)
 \le \exp\{4^j-\gamma^{-j}\Lambda^{-rL/2}(\theta z^r-B)\}.
 \tag{9}
$$
In particular the tolerance $d_*$ in (7) is independent of $z$. We have centered at the actual mean.

## 4. Conditional prediction and two possible obstructions

Fix
$$
 a=6/5,\qquad \nu=1/10,\qquad \chi=1/10000,\qquad
 \mathcal D=\gamma^{-\kappa}\Lambda^{-r/2}.
$$
The essential strict inequalities are
$$
 4^\kappa>\zeta^a,\qquad
 \mathcal D/4^\kappa
 =(4c_*)^{-3/8}\Lambda^{-5r/16}
 >1.01>\zeta^{20r\chi}.
 \tag{10}
$$
For example, $1.53^{16}<4^5$, $(4c_*)^{48}\Lambda^{65}1.01^{128}<1$, $r>13/8$ and $1.01^{500}>2$ suffice.

Fix $D$ for (6) and let $s_0$ be sufficiently large depending on $D$. For
$$
 s\ge s_0,\quad s^{-\chi}\le\eta\le1,\quad
 t\ge0,\quad s+t\le\zeta^d
$$
consider $Y_s$ at time $t$ in a depth-$d$ tree given its full state at time zero. Put
$$
 L_0=4R_*s_0^{1-\nu},\qquad L=\lfloor\log_\zeta(s/L_0)\rfloor .
$$
For all $s\ge s_0$ we have $L\ge(\nu/2)\log_\zeta s$ once $s_0^{\nu/2}\ge4\zeta R_*$. At each relative depth $0\le h\le L$, $R=\zeta^h$, the node value is $Y_{s/R}$ evaluated at local time $t/R$. Its conditional first and second moments on the starting configuration are
$$
 U=Y_{(s+t)/R},\qquad V=P_{t/R}(Y_{s/R}^2).
$$
The conditional leaf variables at depth $L$ are independent, and the intervening gate values are exactly these predictors. Give a node a warning if
$$
 |U-p|>\epsilon/8\qquad\text{or}\qquad V>\mathbb E V+\epsilon/4,
 \tag{11}
$$
where $\mathbb E V$ uses the stationary initial law. Write $W$ for the sum of $w^h$ over warning nodes, counting a node only once. Since $s/R\ge L_0$, (3) gives $\mathbb E V\le p^2+\epsilon/4$. A node without a warning has $|U-p|\le\epsilon$ and $V-U^2\le p^2+\epsilon/2-(p-\epsilon/8)^2<\epsilon$.

**Conditional tail.** Except on the following two events of the starting configuration,
$$
 |Y_{s+t}-p|\ge\eta/2\qquad\text{or}\qquad W\ge A_3\eta^r,
 \qquad A_3=\theta/256,
 \tag{12}
$$
the conditional probability of $|Y_s-p|\ge\eta$ at time $t$ is at most
$$
 \exp[-A_4\eta^r(s/L_0)^a].
 \tag{13}
$$
Here $A_4>0$ is absolute. In stationarity (13) also bounds the unconditional probability for $s_0\le s\le\zeta^d$.

To prove this, a deviation from $p$ by $\eta$ outside (12) requires a deviation from the conditional mean by at least $\eta/2$. For an upward deviation use (9). Each marked parent charges a distinct irregular child, so $B\le w^{-1}W$. For a downward deviation the product of the two intermediate complements in §2 increases by at least $\eta/2$ over the product of their means, by conditional independence. One factor increases by at least $\eta/4$ over its mean because both factors lie in $[0,1]$. Apply (9) to each intermediate tree of height $L-1$. The mean error of $1-X_i X_j$ from $p$ is at most the sum of the two mean errors, and its variance is at most $v_i+v_j$ by independence and boundedness. Thus an irregular intermediate vertex requires a warning at one of its original pair one level lower. The marked weight here satisfies $B\le w^{-2}W$, including the extra level for the parent. All three roots used are regular since $W<A_3\eta^r<w$. For all the required thresholds $z\ge\eta/4$ we have
$$
 B\le w^{-2}A_3\eta^r\le\tfrac12\theta z^r,
$$
using $w>0.58$ and $r<2$.

For either height $l=L,L-1$, the negative term in (9) has magnitude at least a fixed positive multiple of $\eta^r\mathcal D^L$, since $\gamma^{-\lfloor\kappa l\rfloor}\ge\gamma\gamma^{-\kappa l}$. Its ratio to the positive term is bounded below by a positive constant times
$$
 s^{(\nu/2)\log_\zeta(\mathcal D/4^\kappa)-r\chi},
$$
whose exponent is positive by (10). Also $\mathcal D^L\ge\zeta^{-a}(s/L_0)^a$. These comparisons absorb the positive term and the three-event union uniformly as $s_0$ increases, proving (13). For the stationary unconditional version apply the tree calculation directly. Every node has mean $p$ and variance at most $CL_0^{-\alpha}$ by (3), so there are no marks in either representation.

**Reducing second-moment warnings to first moments.** Fix a deterministic list of $n$ locations and times of warnings of the second type in (11), and let $E$ be the event requiring all those inequalities. On stationary configurations $V$ and $2U-V$ are increasing, since the semigroup preserves monotonicity and both $y^2$ and $2y-y^2$ increase on $[0,1]$. If $\Pr(E)>0$, association from §1 gives for each listed entry
$$
 \mathbb E[2U-V\mid E]\ge 2p-\mathbb E V,\qquad
 \mathbb E[U\mid E]\ge p+\epsilon/8 .
$$
Thus the expected fraction with $U>p+\epsilon/16$ given $E$ is at least $\epsilon/16$, using $U\le1$. With conditional probability at least $A_7=\epsilon/32$ the fraction is at least $A_7$. It follows that
$$
 \Pr(E)\le A_7^{-1}
 \Pr\big(\text{at least }A_7 n\text{ selected entries have }|U-p|\ge A_7\big).
 \tag{14}
$$
For the first type this comparison is immediate. Crucially, (14) is an **unconditional** bound, with no further selection constraints imposed under the conditioning.

## 5. Induction for arbitrary lists

Fix $T,k$ with $\zeta^k\ge4T$ and extend the stationary process to the real line. A list consists of $J\ge1$ deterministic site-time entries. All sites are at depth $j$ below the root, with remaining depth $d=k-j$. They must be distinct at each time, but may repeat at other times. The times span at most $T$ in original observation units. The prediction lag is $s$ in local units and the gaps between distinct times are at least $\zeta^j s/2$ in original units. We prove, simultaneously for all such lists and
$s_0\le s\le\zeta^d$, $s^{-\chi}\le\eta\le1$, that
$$
 \Pr\big(|Y_s-p|\ge\eta\ \text{at every listed entry}\big)
 \le e^{-\rho J s\eta^2},\qquad \rho=s_0^{-1+1/100}.
 \tag{15}
$$
Here each $Y_s$ is evaluated on the current state at that entry.

**Order of choices.** The constants from §§2–4 are fixed. Write
$$
 G_D=\frac{R_*^{\alpha-1}}{(1+D)^2},\qquad A_6=A_3/32 .
$$
Choose $D$ once so that
$$
 \min\{A_2/32,\ A_2 A_7^3 A_6/2000\}\,G_D>10 .
 \tag{16}
$$
This is possible since $\alpha>1$. For example $D=10000$ works using $A_2>1/512$, $\theta>3^{-300}$, $\zeta^{\alpha-1}>11/10$ and
$$
 \frac{(10^{-7}/32)^3(11/10)^{10000}}
 {512\cdot 256\cdot32\cdot2000\cdot3^{300}\cdot10001^2}>10.
$$
Only now choose $s_0$ sufficiently large depending on $D$. All estimates below as $s_0$ grows are uniform for $s\ge s_0$ and all lists. We induct on $d$. There are no admissible lags if $\zeta^d<s_0$.

**Spacing the times.** Set $m=\lceil s^\nu\rceil$. If there are at most $m$ distinct times, choose the time with the most entries, at least $J/m$. They involve independent subtrees, so (13) applies to all of them with a product bound. Otherwise group the ordered distinct times by their indices modulo $m$ and keep a class with the most entries, say $J_1\ge J/m$. This choice is deterministic. Distinct retained times have gaps at least $\zeta^j t$, where $t=ms/2$. Since the original list has more than $m$ distinct times, $\zeta^j t\le T$. Hence $t\ge s$ and $s+t\le2T/\zeta^j\le\zeta^d$.

At each retained time look back by $\zeta^j t$ in original units. Call the entry flagged if (12) holds on that earlier state. We cover the all-deviations event by three cases.

**Case I. At least half of the retained entries are unflagged.** For a fixed subset requiring unflagged deviations, condition at the last relevant time's look-back point. Flags there are known. Earlier retained requirements are measurable in that history, since each predictor depends only on its observation state. The distinct subtrees at the last time are conditionally independent. Therefore (13) multiplies over the requested entries at this time. Proceed backwards, then sum over subsets. The bound is
$$
 2^{J_1}\exp[-A_4 J_1\eta^r(s/L_0)^a/2].
$$
Both this and the preceding single-time product bound are at most $\exp(-3\rho J s\eta^2)$ for large $s_0$. Indeed $\eta^r\ge\eta^2$, $\eta^r(s/L_0)^a\ge(4R_*)^{-a}s_0^{a\nu-r\chi}\to\infty$, and
$$
 \frac{(s/L_0)^a}{m s\rho}
 \ge\frac{s^{a-1-\nu}}{2(4R_*)^a s_0^{a(1-\nu)}\rho}
 \ge\frac{s_0^{\nu(a-1)-1/100}}{2(4R_*)^a}\longrightarrow\infty ,
$$
since $a-1-\nu=1/10$ and $\nu(a-1)-1/100=1/100$.

In the other cases at least a quarter of the retained entries satisfy a common alternative in (12), possibly both. All new observations will be at the retained times shifted backwards by the same amount. For any further depth with time divisor $R'$, the new lag is $s'=(s+t)/R'$. The upper lag bound follows from $s+t\le\zeta^d$, and the spacing holds since $t\ge(s+t)/2$. The span cannot increase. The lower lag bounds below ensure that the required descendant levels exist.

**Case II. At least a quarter have large conditional means.** Use (6) on $\lceil J_1/4\rceil$ such entries with $u=\eta/2$. Their first moments are predictors of lag $s+t$ at the earlier times. At the new depth $j+D$,
$$
 s'=(s+t)/R_*\ge s^{1+\nu}/(2R_*),\qquad
 \eta'=u'\ge a_D\eta/2 .
$$
Thus $s'\ge s_0$ and $\eta'(s')^\chi\ge a_Ds^{\nu\chi}/(2(2R_*)^\chi)\ge1$ for sufficiently large $s_0$. If $\eta'>1$ the event is empty. By (6) the descendant list of length $J'$ satisfies
$$
 J's'(\eta')^2\ge \frac{A_2}{16}G_D J_1(s+t)\eta^2
 \ge \frac{A_2}{32}G_D J s\eta^2 .
 \tag{17}
$$
Here $J_1(s+t)\ge Js/2$. Take a union over the parent subsets and the deterministic possibilities of (6), applying (15) at smaller remaining depth to each. The logarithm of their number is $O_D(J_1)$, absorbed by half the exponent from the first bound of (17) since
$\rho s^{1+\nu-2\chi}\ge s_0^{1/100+\nu-2\chi}\to\infty$.
The second bound and (16) make the contribution at most $\exp(-3\rho J s\eta^2)$.

**Case III. At least a quarter have large warning weight.** The total weight over retained entries is at least $A_3J_1\eta^r/4$. For one depth $0\le h\le L$ and one type of (11) there must be at least
$$
 n=\left\lceil A_6 J_1\eta^r R^\ell/(1+h)^2\right\rceil,\qquad R=\zeta^h ,
 \tag{18}
$$
warnings. Otherwise, even counting both types, the weight is less than $2A_6 J_1\eta^r\sum_{h\ge0}(1+h)^{-2}<A_3 J_1\eta^r/4$. At a fixed time the descendants are distinct. For fixed $h$ and type select exactly $n$ possible locations from all $J_1 4^h$ positions. If feasible, this costs at most $\exp(C n\log s)$ choices since
$$
 \frac{J_1 4^h}{n}\le A_6^{-1}(1+h)^2 R^{2r-\ell}\eta^{-r},
 \qquad R\le s,\quad h=O(\log s).
$$
This uses $\binom{N}{n}\le(eN/n)^n$ and does not cost any factor exponential in $J_1$ alone.

For each fixed selection discard all other requirements and apply (14). This costs a factor $A_7^{-1}$ and a union over at most $2^n$ subsets with at least $A_7n$ first-moment deviations of size $A_7$. These are predictors with lag $(s+t)/R$. Now descend the further $D$ levels by (6). The new lag and threshold obey
$$
 s'=\frac{s+t}{RR_*}\ge 2s_0^{1-\nu}s^\nu\ge s_0,\qquad
 \eta'\ge a_D A_7\ge(s')^{-\chi},
$$
using $R\le s/L_0$ and taking $s_0$ large. As before, thresholds above one can be discarded. The cost satisfies
$$
 J's'(\eta')^2
 \ge A_2 A_7^3 G_D\, n\,\frac{s+t}{R}
 \ge \frac{A_2 A_7^3 A_6}{2000}G_D J s\eta^2 .
 \tag{19}
$$
The second step uses (18), $J_1(s+t)\ge Js/2$, $\eta^r\ge\eta^2$ and
$$
 \frac{R^{\ell-1}}{(1+h)^2}
 \ge\frac{(11/10)^h}{(1+h)^2}\ge1/1000 .
$$
The last comparison follows from the first three binomial terms, also for $h=0,1$.

For each $h$ and type, all selection factors including (6) and (14) have logarithm $O_D(n\log s)$. We may include the common factor $2(L+1)$ in this bound since $n\ge1$. The first bound of (19) pays these factors with half the inductive exponent to spare. Indeed
$$
 \frac{\rho(s+t)}{R\log s}
 \ge 2R_*s_0^{1/100}\frac{(s/s_0)^\nu}{\log s}\ \longrightarrow\ \infty
$$
uniformly, since the final quotient is increasing for $\log s>1/\nu$. The second bound of (19) and (16) then give at most $\exp(-3\rho J s\eta^2)$ after summing over depths and types.

Every appeal to (15) is for a deterministic list at least $D$ levels deeper. Since $\rho J s\eta^2\ge s_0^{1/100-2\chi}\to\infty$, the three bounds sum to at most $e^{-\rho J s\eta^2}$. All lower requirements on $s_0$ can be met at once. This proves (15) without a prefactor growing in the number of induction steps.

## 6. Persistence

Take $T\ge2s_0$, $K=\lfloor T/s_0\rfloor$, $Y_i$ the root predictor of lag $s_0$ at $i s_0$, and $F_{i+1}$ the actual conduction indicator at $(i+1)s_0$, for $0\le i<K$. Conditional on the history through $i s_0$,
$$
 \mathbb E[F_{i+1} e^{1-Y_i}\mid\mathcal F_{i s_0}]
 =Y_i e^{1-Y_i}\le1 .
$$
Iterating gives expectation at most one for the product. Persistence forces all $F_{i+1}=1$, so the probability of persistence with average prediction at most $p+b/2$ is at most $e^{-Kb/2}$. Otherwise at least a fraction $b/4$ of predictions exceed $p+b/4$, by boundedness. The root list at these times is admissible in (15), including $b/4\ge s_0^{-\chi}$ after taking $s_0$ sufficiently large. A union over subsets of size $\lceil bK/4\rceil$ costs at most
$$
 2^K\exp[-\rho K s_0(b/4)^3]\le e^{-K},
$$
since $\rho s_0=s_0^{1/100}$. Here grid success is used only as a necessary condition for persistence. Now $K\ge T/(2s_0)$ proves (1), enlarging $C$ for $T<2s_0$. Passing to the depth limit at each fixed $T$ and then to the logarithmic rate gives $\lambda\ge c>0$.

**Provenance.** The positive-rate proof above assembles the gate and variance estimates, stopped-tree moment argument and depth induction from [the fixed #16123 materials](https://github.com/gawakkyu0603-bit/physics/tree/84b468afb6fde03ce7491d4ca4c6f5fb2a2be17d/OpenRSI-Physics/physics-commons-pc91627/exponential). It includes the variable-threshold calculation in full and uses a direct conditional product in the final sampling step. No numerical value of the lower rate constant is inferred from the existence of a sufficiently large $s_0$.
