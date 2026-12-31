# Positive exponential rate for continuous conduction on the critical diamond

Use the stationary product distribution of the bonds and the redraw dynamics of [PC-91627](https://github.com/OpenRSI-Foundation/physics-commons/issues/15868). At depth $k$ we use observation units, so each bond redraws at rate $\zeta^{-k}$. Put
$$
 p=(\sqrt5-1)/2,\quad b=1-p=p^2,\quad \zeta=4b,\quad
 r=\log_\zeta 2,\qquad \alpha=2(r-1)>5/4 .
$$

**Theorem.** There are positive constants $C,c$ such that
$$
                   q_k(T)\le C e^{-cT}\qquad(\zeta^k\ge4T).
$$
Consequently the limit $q(T)$ has a strictly positive exponential rate,
$$
 q(T)=\exp[-\lambda T+o(T)],\qquad 0<\lambda<0.26121.
$$
The upper bound on $\lambda$, existence of both limits, and a constructive multiplicative equivalent for $q(T)$ are due to [submission #16066](https://github.com/OpenRSI-Foundation/physics-commons/issues/16066). There the lower bound on $\lambda$ is zero. The new statement here is strict positivity. A multiplicative comparison with $e^{-\lambda T}$ itself is not asserted.

## 1. Ingredients and purpose of the induction

Write $H(x)=1-(1-x_1x_2)(1-x_3x_4)$ for the gate, $f_d$ for the depth-$d$ conducting indicator, $P_s$ for the Markov semigroup in that subtree's own units and $Y_s=P_s f_d$. At depth $h$ below a given root, $R=\zeta^h$ divides both elapsed times and prediction lags when passing to the local units. At fixed time, $Y_s$ is the multilinear composition of the $Y_{s/R}$ in the descendant subtrees by independence of future redraws.

The proof uses the following earlier estimates from these notes.

* [Two-scale note, §§1–2](strength-cuts.md). One has
$$
 (H(x)-p)_+^r\le\tfrac12\sum_i(x_i-p)_+^r,\qquad
 \mathbb E(Y_s-p)^2\le C s^{-\alpha}\quad(1\le s\le\zeta^d).        \tag{1}
$$
* [Iteration note, §2](iterate.md). We use the centered exponential moment calculation (3)–(5) for trees with marked terminals, including its choices $a=6/5$ and $c_B=\zeta^{-\ell}$, $\ell=5/4$. We spell out the needed threshold dependence below. The fixed-number iteration in §§3–4 of that note is not used.

We seek an exponential cost **per specified entry** for large prediction errors at separated times. A difficulty is that an unusual conditional mean at a single node could pass to a later prediction at the same node without any improvement. We avoid this by always passing down a further fixed number of levels. A deviation at a node forces a sum of squared deviations in the descendant predictions that grows faster than the time conversion between levels. This pays for both selecting rare entries and continuing the induction at a smaller remaining depth.

## 2. A deterministic gain from descending a fixed number of levels

Let $z$ be the value of a height-$D$ tree of $H$ at inputs $x_i\in[0,1]$, $D\ge1$, and $R_*=\zeta^D$. Then
$$
       \sum_{i=1}^{4^D}(x_i-p)^2\ge c_1 R_*^\alpha |z-p|^2         \tag{2}
$$
for a numerical $c_1>0$. For an upper deviation use (1) and the power mean inequality to get $(z-p)_+\le\zeta^D(4^{-D}\sum_i(x_i-p)^2)^{1/2}$. Here $4/\zeta^2=\zeta^\alpha$.

For a lower deviation of size $u>0$, $1-z\ge p^2+u$. The complement is the product of two intermediate values $1-z_1z_2$ and $1-z_3z_4$ from the four children. One must exceed $p+u/4$ since $(p+u/4)^2<p^2+u$. Each intermediate value is the root of a height-$(D-1)$ tree of $H$ at inputs $1-x_ix_j$ for disjoint leaf pairs. Indeed taking the complement swaps parallel and series, and grouping first the parallel pair and then the two following series pairs gives $H$ again. The upper-deviation estimate for this tree, together with $|1-x_ix_j-p|\le |x_i-p|+|x_j-p|$, proves (2), for example with $c_1=\zeta^{-\alpha}/32$.

Here is a selection rule used for a list of $n$ nodes at a common depth, distinct at any one time, all with predictions differing from $p$ by at least $u>0$. Descend $D$ levels for each prediction and divide the lag by $R_*$. There is a sublist of $n'$ distinct descendant entries at the corresponding times, all deviating by at least a common $u'$, with
$$
 n'(u')^2\ge \frac{c_2 R_*^\alpha}{(1+D)^2}\, n u^2,\qquad
 u'\ge c_D u.                                                       \tag{3}
$$
Here $c_2$ is absolute and $c_D>0$ depends only on $D$. There are at most $2^{C_D n}$ choices of the sublist and threshold. To see this, sort the $4^D$ absolute deviations per node in decreasing order and use bins of ranks $[2^j,2^{j+1})$, $0\le j\le2D$. By (2) one bin has $2^j$ times the square of its first entry at least $c_1 R_*^\alpha u^2/(2D+1)$. Keep the first $2^j$ entries of the entire ordering, with threshold $[c_1 R_*^\alpha u^2/(2^j(2D+1))]^{1/2}$. Choose a bin index used by at least $n/(2D+1)$ nodes. The choices are among the subsets of $n4^D$ entries and the $2D+1$ thresholds. This proves the rule.

## 3. Conditional tail with a variable threshold

Fix $\nu=1/10$. We will choose a small constant $\chi>0$. Let $s_0$ be large, $s\ge s_0$, and $s^{-\chi}\le\eta\le1$. For fixed $D$ define
$$
 L_0=4R_* s_0^{1-\nu},\qquad
 H_0=\lfloor\log_\zeta(s/L_0)\rfloor .
$$
For all sufficiently large $s_0$ depending on $D$, $H_0\ge (\nu/2)\log_\zeta s$. Let $s+t\le\zeta^d$, $t\ge0$. Consider the prediction $Y_s$ at time $t$ in a depth-$d$ subtree, given the entire configuration at time zero. For nodes at relative depth $h\le H_0$ put $R=\zeta^h$,
$$
       U=Y_{(s+t)/R},\qquad V=P_{t/R}(Y_{s/R}^2)
$$
evaluated at time zero in that node's subtree. These are the conditional first and second moments of its predictor at time $t/R$. We use a fixed small $\epsilon>0$ independent of $s,s_0,D,\eta$. Call a node a warning when
$$
           |U-p|>\epsilon/8
              \quad\text{or}\quad V>\mathbb E V+\epsilon/4.       \tag{4}
$$
The expectation in (4) uses stationary product measure. For large $s_0$, (1) gives $\mathbb E V\le p^2+\epsilon/4$. Thus a node without a warning has conditional mean within $\epsilon$ of $p$ and conditional variance at most $\epsilon$.

There are constants $c_3,c_4>0$, independent of $s_0,D,\eta$, such that outside the following two alternatives
$$
 |Y_{s+t}-p|\ge\eta/2,\qquad
 \sum_{\text{warnings}} c_B^h\ge c_3\eta^r,                        \tag{5}
$$
the conditional probability that $|Y_s-p|\ge\eta$ at time $t$ is bounded by
$$
              \exp[-c_4\eta^r(s/L_0)^a],\qquad a=6/5 .             \tag{6}
$$
In stationarity the unconditional bound (6) also holds for $1\le s\le\zeta^d$ in our range $s\ge s_0$.

We verify this uniform form carefully. In the centered upper-tail calculation of [the iteration note, §2](iterate.md), use the same constants $c,\omega,\lambda_0,\gamma,\kappa,\theta$ as there, writing $\lambda_0$ for the variance parameter called $\lambda$ there. In particular
$$
 \zeta^a<4^\kappa<
       \gamma^{-\kappa}\lambda_0^{-r/2}=:\mathcal D .
$$
At height $H_0$ with root mean $\mu$ and total weight $B_0$ of the marked terminals (parents of first exceptional children), (5) and its iteration in that note bound the probability of an upward deviation from $\mu$ by $z$ by
$$
 \exp\left(4^j-\gamma^{-j}\lambda_0^{-r H_0/2}
                                (\theta z^r-B_0)\right),\qquad
 j=\lfloor\kappa H_0\rfloor .                                     \tag{7}
$$
The constants in that calculation do not depend on $z$. The small tolerance for means and variances is used only in the gate increment and variance comparisons. We compare here with the actual mean, so the tolerance need not be smaller than $z$.

For a downward deviation from $\mu$ by $z$, the product of two intermediate variables described in §2 increases by $z$ above its mean, the product of their means by independence. One intermediate variable must increase by at least $z/2$, since both lie in $[0,1]$. Apply (7) at height $H_0-1$. Intermediate means and variances are within the required tolerance whenever the paired original nodes are, by decreasing the fixed original tolerance by a factor of two. The original warning weight bounds the marked-terminal weight in either tree up to a fixed factor at most $c_B^{-2}$. Indeed a pairing shifts depth by one and stopping at a parent by at most one more. Choosing $c_3$ sufficiently small ensures the roots used in (7) are nonexceptional and $B_0\le\theta z^r/2$ for the needed upward thresholds $z\ge\eta/4$. Outside (5) a deviation from $p$ by $\eta$ needs a deviation from the conditional root mean by at least $\eta/2$.

Choose $\chi>0$ so small that
$$
      r\chi<\tfrac{\nu}{2}\log_\zeta(\mathcal D/4^\kappa),
      \qquad 2\chi<1/100 .
$$
Then $\eta^r(\mathcal D/4^\kappa)^{H_0}$ grows at least as a positive power of $s$. Thus the positive term in the exponent of (7) is absorbed uniformly. This proves (6), including the constant factor for the two intermediate variables. For the unconditional version, all predictor means equal $p$ and the variances are at most $C L_0^{-\alpha}$ by (1), so the same calculation applies with no exceptions.

## 4. An induction on remaining depth

Fix $T,k$ with $\zeta^k\ge4T$, and extend the stationary process to the whole real line. We prove a bound for any deterministic list of $J\ge1$ entries. All entries are at a common depth $j$ below the root, with remaining depth $d=k-j$. They may have different sites at different times, with no repetitions at a single time. The times have total span at most $T$ in original observation units and gaps at least $\zeta^j s/2$ between distinct times. The common lag is $s$ in local units, $s_0\le s\le\zeta^d$. The target is
$$
 \Pr\left(|Y_s-p|\ge\eta\ \text{at every listed entry}\right)
       \le\exp[-\rho J s\eta^2],\qquad
 \rho=s_0^{-1+1/100},\quad s^{-\chi}\le\eta\le1 .                 \tag{8}
$$
We choose the fixed integer $D$ large enough first, then $s_0$ sufficiently large depending on $D$. We induct on $d$. If $\zeta^d<s_0$ there are no admissible lists.

### Thinning the times

Put $m=\lceil s^\nu\rceil$. If there are at most $m$ times, a single time has at least $J/m$ entries. Apply the unconditional version of (6) at that time by independence. Otherwise partition the ordered distinct times into classes by index modulo $m$ and keep the class with the largest number $J_1\ge J/m$ of entries. Its times are separated by at least $\zeta^j t$, with $t=ms/2$. We have $s+t\le\zeta^d$, since the original list has more than $m$ times, so $\zeta^j t\le T$ and $s\le t$.

At each retained time condition on the history through the time $\zeta^j t$ earlier. A listed entry is flagged when one of (5) holds at that earlier configuration. Conditional on the history, the unflagged entries at this time have probability at most (6) each, independently across the distinct subtrees. Earlier retained observations are in that history. The probability that at least $J_1/2$ entries are unflagged and have the target deviation is therefore at most
$$
         2^{J_1}\exp[-c_4 J_1\eta^r(s/L_0)^a/2].                 \tag{9}
$$
For any fixed subset of entries condition backwards in time, then sum over the subsets. Both this bound and the preceding single-time estimate are at most $\exp(-3\rho J s\eta^2)$ for all large $s_0$. In fact $r<2$, and uniformly over $s\ge s_0$,
$$
 \frac{(s/L_0)^a}{m s\rho}\ge
 c_D\frac{s^{a-1-\nu}}{s_0^{a(1-\nu)}\rho}
 \ge c_D s_0^{\nu(a-1)-1/100}\longrightarrow\infty .
$$
Also $\eta^r(s/L_0)^a$ tends to infinity uniformly by the small choice of $\chi$.

It remains to treat either at least $J_1/4$ entries with the first alternative of (5), or at least $J_1/4$ entries with the second. Throughout, the earlier times are a common shift of the retained times. A new lag $(s+t)/R'$ at an additional relative depth with time divisor $R'$ therefore satisfies the gap condition, since $t\ge(s+t)/2$. The upper admissibility condition for this lag follows from $s+t\le\zeta^d$.

### A large conditional mean

Select $\lceil J_1/4\rceil$ entries with $|Y_{s+t}-p|\ge\eta/2$ and apply (3) to them at depth $D$. The induction hypothesis applies to each possible selected descendant list. Its lag $s'=(s+t)/R_*$ is at least $s^{1+\nu}/(2R_*)$, hence at least $s_0$ for large $s_0$. Its threshold is at least $c_D\eta/2\ge (s')^{-\chi}$, since $s^{\nu\chi}$ eventually exceeds any fixed constant. If a proposed threshold exceeds one, the event is empty. The required depth exists because $\zeta^d\ge s$.

From (3) the new cost $J' s'(\eta')^2$ is at least
$$
 c_5\frac{R_*^{\alpha-1}}{(1+D)^2} J_1(s+t)\eta^2
      \ge \frac{c_5}{2}\frac{R_*^{\alpha-1}}{(1+D)^2} J s\eta^2,  \tag{10}
$$
where $c_5$ is independent of $D$. The number of choices is at most $\exp(C_D J_1)$. Its logarithm is negligible compared with $\rho J_1(s+t)\eta^2$ since $\rho s^{1+\nu-2\chi}$ tends to infinity uniformly. As $\alpha>1$, choosing $D$ large and then $s_0$ large bounds this case by $\exp(-3\rho J s\eta^2)$.

### Many warnings

Sum the weights of warnings over the flagged entries of the second kind. At some depth $0\le h\le H_0$ and for one of the two types in (4) there must be at least
$$
        n=\left\lceil c_6 J_1\eta^r R^\ell/(1+h)^2\right\rceil,
                        \qquad R=\zeta^h ,                       \tag{11}
$$
warnings, by summability of $(1+h)^{-2}$. The constant $c_6>0$ is independent of $D$. Distinct retained subtrees at one time have disjoint descendants. For this depth and type the number of possible choices of $n$ entries is at most
$$
              \binom{J_1 4^h}{n}\le\exp(C n\log s)
$$
whenever the selection is possible. This uses (11), $\eta\ge s^{-\chi}$ and $R\le s$.

For the first type all selected entries already have first-moment deviation at least $\epsilon/8$. For the second type we use positive association as in [the iteration note, §3](iterate.md). All sampled bits at all times are associated, by the monotone construction from independent uniforms for the successive two-state transitions. Both $V$ and $2U-V$ are increasing by monotonicity of $x^2$ and $2x-x^2$ on $[0,1]$ and the common-redraw coupling. On conditioning on the increasing event that every selected $V$ exceeds its mean by $\epsilon/4$, each conditional expectation of $2U-V$ is at least its stationary mean. Thus the conditional expectation of the average of $U$ on those entries is at least $p+\epsilon/8$. With conditional probability at least $\epsilon/32$ a fraction at least $\epsilon/32$ of them exceed $p+\epsilon/16$, by boundedness. Consequently in either case we can bound the probability by a constant times a union over subsets of at least $c_7 n$ entries with first-moment deviations at least $c_7$, where $c_7>0$ is independent of $D$.

Now apply (3) at a further depth $D$ to these first moments. The new lag
$$
          s'=(s+t)/(R R_*)\ge
          2 s_0^{1-\nu}s^\nu \ge s_0
$$
uses $R\le s/L_0$ and the definition of $L_0$. Thus there are enough levels and the new threshold, at least a fixed positive constant depending on $D$, exceeds $(s')^{-\chi}$ for large $s_0$. By induction and (3) the cost for each selected list is at least
$$
 J' s'(\eta')^2
   \ge c_8\frac{R_*^{\alpha-1}}{(1+D)^2} n\frac{s+t}{R}
   \ge c_9\frac{R_*^{\alpha-1}}{(1+D)^2} J s\eta^2 .               \tag{12}
$$
Here $c_8,c_9>0$ are independent of $D$. For the last step use (11), $J_1\ge J/m$, $\eta^r\ge\eta^2$ and $\inf_{h\ge0}\zeta^{(\ell-1)h}/(1+h)^2>0$.

All selections at this depth cost at most $\exp(C_D n\log s)$ including the constant probability comparison. This cost is absorbed using the **first** lower bound in (12), since
$$
 \frac{\rho(s+t)}{R\log s}\ge
     c_D\,\frac{s_0^{1/100}(s/s_0)^\nu}{\log s}
                   \longrightarrow\infty
 \quad\text{uniformly for }s\ge s_0.
$$
The additional $2(H_0+1)$ choices are absorbed as well. For clarity, one can absorb this common factor into every individual union bound since $n\ge1$. Using the second lower bound in (12), the case contributes at most $\exp(-3\rho J s\eta^2)$ for $D$ sufficiently large and then $s_0$ sufficiently large.

All appeals to the induction hypothesis have descended at least $D\ge1$ levels. Choose $D$ once so that the coefficients of $J s\eta^2$ in (10) and (12) exceed 10, then take $s_0$ large enough in the uniform estimates. The three cases sum to at most $\exp(-\rho J s\eta^2)$ because $\rho s\eta^2\ge s_0^{1/100-2\chi}$ tends uniformly to infinity. This proves (8).

## 5. From predictions to the exponential rate

At the original root take $s=s_0$ and $K=\lfloor T/s_0\rfloor$ observations at $0,s_0,\ldots,(K-1)s_0$. For $T\ge 2s_0$ the list conditions hold. The actual indicators one step later minus their predictions are bounded martingale differences. Except on an event of probability at most $e^{-cK}$, persistence forces the average prediction to be at least $p+b/2$. Then at least a fraction $b/4$ of the predictions exceed $p+b/4$. Apply (8) to every subset of $\lceil bK/4\rceil$ observations with threshold $b/4$. The total upper bound for this alternative is
$$
       2^K\exp[-\rho (bK/4)s_0(b/4)^2]\le e^{-K}
$$
by enlarging $s_0$ once more, since $\rho s_0=s_0^{1/100}$. All constants are now fixed independently of $k,T$. This proves the theorem, enlarging the prefactor on bounded intervals. The depth limit is taken for fixed $T$. The existing logarithmic-rate result in #16066 then gives $\lambda>0$.

## 6. One choice of constants

The order of choices in the proof suffices. The following values make the slack and the uniformity in $D$ explicit. No numerical value of the final exponential rate is inferred from them.

Take $\epsilon=10^{-7}$, $\chi=10^{-4}$, and in the centered calculation use
$$
 c=0.501,\quad\omega=0.146,\quad\lambda_0=0.585,\quad
 \kappa=3/8,\quad\theta=e^{-300}.
$$
The gate comparisons of [the iteration note, §2](iterate.md) hold even at tolerance $d_*=2\epsilon$, covering the intermediate variables. For the increment comparison, write the raised inputs as $\mu_i+(1-\mu_i)t_i$, $0\le t_i\le1$. Interpolate from $t_i=0$ along this segment. Compared with all means $p$, the change in each increment integrand, before the factor $t_i$, is at most $4d_*$ since the first and mixed derivatives in distinct variables are bounded by one. Thus the ratio of the upper increment to the $\ell^r$ norm of the input increments is at most
$$
 \frac{2^{-1/r} b+16d_*}{b-d_*}<2^{-1/r}\cdot1.0001<c^{1/r}.
$$
In the variance comparison the linear coefficients are at most $b+3d_*$ and the eleven higher coefficients have modulus at most one. Hence $(b+3d_*)^2+11d_*<\omega$ suffices. Also $4\omega<\lambda_0$.

We have $c_B>0.58$ and $1/2<\gamma=c\lambda_0^{-r/2}<4/5$. In the induction proving the centered exponential moment, the normalized marked weight $b_x$ in that note only needs the small-moment argument when $b_x<(4\gamma-1)/(1-c/c_B)<25$. Then $\mathbb E D_x\le26$ and $\log\mathbb E e^{\theta D_x/\gamma}\le54$ for its normalized deviation $D_x$. Our $\theta$ gives $(26\theta)^{1/5}e^{54}<1$. The exponents satisfy
$$
 \zeta^{6/5}<4^{3/8},\qquad
 \frac{\mathcal D}{4^{3/8}}=(4c)^{-3/8}\lambda_0^{-5r/16}
      >(4c)^{-3/8}\lambda_0^{-65/128}>1.01>\zeta^{20r\chi}.
$$
These comparisons use $13/8<r<5/3$, $\zeta<1.53$ and $\zeta^r=2$.

In order, one can now take
$$
 c_1=\zeta^{-\alpha}/32,\quad c_2=c_1/4,\quad c_3=\theta/256,\quad
 c_5=c_2/16,\quad c_6=c_3/32,\quad c_7=\epsilon/32,\quad
 c_8=c_2 c_7^3,\quad c_9=c_8 c_6/2000.
$$
Indeed $c_B^{-2}c_3<\theta 4^{-r}/2$, and $\sum_{h\ge0}(1+h)^{-2}<2$. For the last constant use $\zeta^{\ell-1}>1.1$ and $1.1^h\ge (1+h)^2/1000$ by the first three binomial terms. Taking $D=10000$ more than suffices in (10) and (12). For example, $c_2>1/512$, $e^{-300}>3^{-300}$, and $\zeta^{\alpha-1}>1.1$. These give
$$
 \frac{(1/512)(10^{-7}/32)^3\,3^{-300}\,(11/10)^{10000}}
      {256\cdot32\cdot2000\cdot10001^2}>10
$$
by integer comparison. The constants $c_D,C_D$ in (3) may depend on this fixed $D$. Only after fixing $D$ do we increase $s_0$, using the uniform powers in §§3–5. In particular, the induction does not choose $s_0$ afresh when descending the tree.
