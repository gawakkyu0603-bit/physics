# Persistence on the diamond decays faster than every fixed stretched exponential of exponent below one

Use the model of [PC-91627](https://github.com/OpenRSI-Foundation/physics-commons/issues/15868), with the stationary depth-$k$ process observed in units in which each bond redraws at rate $\zeta^{-k}$. Write
$$
 p=(\sqrt5-1)/2,\quad b=1-p=p^2,\quad \zeta=4b,\quad
 r=\frac{\log 2}{\log\zeta},\qquad \alpha=2(r-1)>5/4 .
$$

**Theorem.** For every fixed $0<\beta<1$ there are $C_\beta,c_\beta>0$ such that
$$
 q(T)\le C_\beta\exp(-c_\beta T^\beta)\qquad(T\ge1).
$$
Consequently
$$
                 \lim_{T\to\infty}\frac{\log(-\log q(T))}{\log T}=1 .
$$
This leaves open whether $-\log q(T)$ has positive linear rate.

[Submission #16066](https://github.com/OpenRSI-Foundation/physics-commons/issues/16066) already establishes existence, a constructive equivalent and an upper bound with exponent $\alpha/(1+\alpha)$. We use its stationary predictor method and the one-sided gate inequality proved in [the two-scale note](strength-cuts.md). We now prove a conditional predictor estimate allowing a controlled collection of exceptional subtrees. If that estimate cannot be used, many exceptions must occur. We turn those exceptions into a new prediction problem over a sparser set of times, with a larger choice of independent spatial samples. A growing logarithmic quantity makes the number of repetitions bounded for each fixed $\beta$.

## 1. Preliminaries

For a depth-$d$ subtree let $f_d$ be its open indicator, $P_u$ its semigroup in its own observation units, $Y_u=P_u f_d$. At depth $h$ below a reference root all elapsed times are divided by $R=\zeta^h$ in these local units. We use the following two results of [the two-scale note, §§1–2](strength-cuts.md) only:
$$
 \begin{split}
  (H(x)-p)_+^r&\le \tfrac12\sum_i(x_i-p)_+^r,\qquad
  H(x)=1-(1-x_1x_2)(1-x_3x_4),\\
  \mathbb E(Y_u-p)^2&\le C u^{-\alpha}
        \qquad(1\le u\le\zeta^d).
 \end{split}                                                        \tag{1}
$$
For convenience the second estimate follows by composing the variance polynomial of the gate. Its slope at one is $\zeta$ and its slope at zero is $4b^2=\zeta^{-\alpha}$. We will also need a two-sided stationary tail, proved below.

Use fixed constants
$$
          a=6/5,\qquad \ell=5/4,\qquad c_B=\zeta^{-\ell}.
$$
In particular $1/2<c_B<1$ and $\ell>10/9$. All bounds below on finite trees are uniform in their depths. Constants may depend on a fixed deviation threshold or fraction of samples.

## 2. A tree estimate allowing exceptional vertices

First consider a tree of $H_0$ levels of the multilinear gate $H$. Its leaves are independent random variables in $[0,1]$, possibly with different laws. Denote values by $V_x$ and their means and variances by $\mu_x,v_x$. Give a vertex at depth $j$ weight $c_B^j$. Call a vertex exceptional if
$$
                |\mu_x-p|>\epsilon \quad\text{or}\quad v_x>\epsilon .
$$
For every fixed $0<\eta<1$ there exist $\epsilon,\delta>0$ such that if the sum of weights of all exceptional vertices is at most $\delta$, then
$$
        \Pr(|V_{\rm root}-p|\ge\eta)
                  \le C_\eta\exp[-c_\eta\zeta^{a H_0}].           \tag{2}
$$

### Upper deviations

We first establish the upper tail only. For any $c>1/2$ sufficiently close to $1/2$, and any $\omega>b^2$ sufficiently close to $b^2$, the following hold whenever the four children are nonexceptional, by choosing $\epsilon$ sufficiently small:
$$
 (V_x-\mu_x)_+^r\le c\sum_i(V_i-\mu_i)_+^r,\qquad
                   v_x\le\omega\sum_i v_i.                        \tag{3}
$$
For the first inequality replace each $V_i$ by $\max(V_i,\mu_i)$, using $\mu_x=H(\mu_i)$ by independence. Write the new inputs as $\mu_i+(1-\mu_i)t_i$, $0\le t_i\le1$. The increment of $H$ from $\mu$ differs from that for the vector with all means $p$ and the same $t_i$ by at most $C\epsilon\sum t_i$. This follows by expanding the polynomial in the $t_i$, whose constant term cancels. Use (1) and $1-\mu_i=b+O(\epsilon)$. For the second inequality expand around the child means. The centered monomials are orthogonal, the linear coefficients are $b+O(\epsilon)$ and all higher variance terms are bounded in total by $C\epsilon\sum_i v_i$.

Choose $c<c_B$ and choose $\lambda>4\omega$ close to $4b^2$, both with the preceding small slack. We require
$$
 \gamma=c\lambda^{-r/2}<1,\qquad 4\gamma>1,\qquad
 \omega^{r/2}<c_B,\qquad
 \frac{a\log\zeta}{\log4}<\kappa<
         \min\left(1,\frac{\log(\lambda^{-r/2})}{\log(4\gamma)}\right).
                                                                    \tag{4}
$$
These choices are possible by continuity. At $c=1/2$, $\omega=b^2$, $\lambda=4b^2$, one has $\gamma=2^{r-2}$ and the quotient on the right equals $\alpha\log\zeta/\log4$, strictly above the lower endpoint.

Assume the root is nonexceptional. Stop each branch at the first vertex with an exceptional child. Call such stopping vertices marked. They are terminals even when strictly above the bottom. Every remaining internal vertex has four nonexceptional children. At a vertex of the stopped tree of remaining original height $l$ put
$$
 B_x=\sum_{z\ {\rm marked\ below}\ x} c_B^{\operatorname{dist}(x,z)},\quad
 D_x=\frac{(V_x-\mu_x)_+^r}{\lambda^{rl/2}},\quad
 b_x=\frac{B_x}{\lambda^{rl/2}} .
$$
The sum includes $x$ itself if marked. At the root $B_x\le\delta/c_B$. Unfolding the second inequality in (3), and allowing variance one at terminals, gives
$$
 v_x\le\lambda^l+\sum_{z\ {\rm marked\ below}\ x}\omega^{\operatorname{dist}(x,z)},
 \qquad \mathbb E D_x\le 1+b_x .
$$
The last step uses $r/2<1$ and (4). At internal vertices $D_x\le\gamma\sum_i D_i$ and $\gamma\sum_i b_i=(c/c_B)b_x$.

There exists a fixed $\theta>0$ such that
$$
                       \log\mathbb E e^{\theta D_x}\le1+b_x .       \tag{5}
$$
At a bottom terminal $D_x\le1$, and at a marked terminal $D_x\le b_x$. For an internal vertex independence and the induction hypothesis give
$$
 \log\mathbb E e^{\theta D_x/\gamma}\le4+(c/c_B)b_x/\gamma.
$$
By Hölder this proves (5) if $4\gamma+(c/c_B)b_x\le1+b_x$. Otherwise $b_x$ is bounded by a fixed constant. In that case use
$$
 \mathbb E e^{\theta D_x}-1
     \le(\theta\mathbb E D_x)^{1-\gamma}
                       (\mathbb E e^{\theta D_x/\gamma})^\gamma
$$
by $e^z-1\le z^{1-\gamma}e^z$ for $z\ge0$ and Hölder. The uniform bounds just obtained make this at most one for small enough $\theta\le1$.

For each integer $0\le j\le l$, iteration gives
$$
             \log\mathbb E e^{\theta\gamma^{-j}D_x}
                            \le 4^j+\gamma^{-j}b_x .
$$
Indeed one step uses independence at the four children with parameter $j-1$ and $c/c_B<1$. A marked terminal satisfies this bound directly for any $j$. At the root use $j=\lfloor\kappa H_0\rfloor$. Choose $\epsilon<\eta/2$ and $\delta<1$ so small that $\delta/c_B\le\theta(\eta/2)^r/2$. The exponential Markov bound for $V_{\rm root}\ge p+\eta$ is
$$
 \exp\left\{4^j-\tfrac12\theta(\eta/2)^r\gamma^{-j}\lambda^{-rH_0/2}\right\}.
$$
By (4) the second term in magnitude grows faster than the first, which itself has order strictly above $\zeta^{a H_0}$. This proves the upper tail in (2), enlarging the prefactor at bounded heights.

### Lower deviations

For $H_0\ge1$, the root complement is the product of the two variables $1-V_1V_2$ and $1-V_3V_4$. Each of these is the root of a tree of height $H_0-1$ with the **same** gate $H$. Indeed a variable $1-V_iV_j$ at this intermediate stage is the parallel combination of $1-V_i$ and $1-V_j$, each of which is the product of two such intermediate variables at the next stage. All bottom variables in each tree come from disjoint pairs of original leaves.

When both original vertices are nonexceptional, an intermediate vertex has mean within $2\epsilon$ of $1-p^2=p$ and variance at most $2\epsilon$ by independence and boundedness. Pairing vertices one level lower multiplies the possible total exceptional weight by at most $1/c_B$. Apply the upper-tail argument to each new tree at deviation $\eta/4$, decreasing the original $\epsilon,\delta$ accordingly. If both intermediate roots are at most $p+\eta/4$, the original complement is at most $(p+\eta/4)^2<p^2+\eta$. This proves (2) also for lower deviations. The case $H_0=0$ is covered by a constant.

## 3. Conditional predictions

For a fixed deviation $\eta$, choose $\epsilon,\delta$ from (2). Let $s$ be large and $s+t\le\zeta^d$. For a single subtree of depth $d$, consider the random variable $Y_s$ at time $t$ conditional on the full starting configuration. Take $H_0=\lfloor\log_\zeta(s/L_0)\rfloor$ for a large constant $L_0=L_0(\eta)$. Each vertex at depth $h\le H_0$ supplies a random predictor $Y_{s/R}$, evaluated at local time $t/R$, with $R=\zeta^h$. These predictors combine by $H$ and are conditionally independent across disjoint subtrees. Their conditional means and second moments are
$$
             U=Y_{(s+t)/R},\qquad V=P_{t/R}(Y_{s/R}^2)
$$
on the starting configurations in their own subtrees. By (1), $\mathbb E V\le p^2+\epsilon/4$ in stationarity when $L_0$ is large enough.

Mark a vertex as a warning when
$$
      |U-p|>\epsilon/8\qquad\text{or}\qquad V>\mathbb E V+\epsilon/4. \tag{6}
$$
Every exceptional vertex of (2) has a warning. In fact without a warning $V-U^2\le3\epsilon/4$. Consequently unless the warnings have total weight exceeding $\delta$, the conditional probability of $|Y_s-p|\ge\eta$ is at most $C_\eta e^{-c_\eta s^a}$. The same bound holds unconditionally in stationarity, by applying (2) directly to the tree of the predictors under product measure, whose means are all $p$ and variances are uniformly small by the choice of $L_0$.

We will transfer a list of warnings of the second type to large first moments. On the stationary process all finite samples of all bits are associated. For each bit, its transition probability to be one is increasing in its previous state, so at ordered times its states can be generated by increasing functions of independent uniforms. Independent bits and products preserve association. Both $V$ and $2U-V$ are increasing in the sampled bits since $x^2$ and $2x-x^2$ are increasing for $0\le x\le1$ and the semigroup preserves monotonicity. For any predetermined list of vertices and times the event $E$ that every listed $V$ exceeds its expectation by $\epsilon/4$ is increasing. Conditional on $E$ of positive probability, each $2U-V$ has expectation at least its stationary mean by association. Thus the conditional expectation of the average of the corresponding $U$'s is at least $p+\epsilon/8$. Boundedness implies that with conditional probability bounded below by a positive constant, a fixed positive fraction of these $U$'s exceed $p+\epsilon/16$. For example a fraction $\epsilon/32$ with conditional probability at least $\epsilon/32$ suffices, by splitting according to whether that fraction is achieved. For warnings of the first type no probability comparison is needed.

## 4. Lists of space-time samples

Here is the iteration in detail. Fix $0<\beta<\beta_1<\beta_0<1$. Put
$$
 B=T^{\beta_0},\quad L=\log T,\quad d_0=(1-\beta_0)/100,\quad
                    D=\lfloor B e^{-d_0 L}\rfloor .
$$
Choose $\beta_1\in(\beta,1)$ first and then $\beta_0\in(\beta_1,1)$ sufficiently close to one that $\beta_0-\beta_1>d_0$. Assume $T$ sufficiently large and $\zeta^k\ge 4T$. We use absolute time on the original depth-$k$ process and extend the stationary process to all real times.

A list uses $K$ deterministic times of total span at most $T$. At each time choose $M$ distinct subtrees at one common depth $j$ below the original root, the same depth throughout the list. Their identities may vary with time. The choices are deterministic. At each entry observe $Y_s$ in local subtree units, so its absolute prediction lag is $\zeta^j s$. Time gaps are at least $\zeta^j s/2$, and $\zeta^j s\le4T$. A list event requires at least a fixed fraction $\theta>0$ of the $KM$ entries to have $|Y_s-p|\ge\eta$, for a fixed $\eta>0$. Thresholds and fractions may decrease by fixed factors or fixed functions at each iteration, always remaining positive and independent of $T$.

Write
$$
      S=\log s,\qquad u=\log(B/(KM)),\qquad \Phi=S-0.9u .
$$
We keep $KM\le D$ and $u\le S$. Our starting list has $M=1$, $j=0$, $s=T^{1-\beta_1}$ and $K=\lfloor T/s\rfloor$ times $0,s,\ldots,(K-1)s$. Thus
$$
           S-u=(1-\beta_0)L+o(1),\qquad
           \Phi\ge \tfrac12(1-\beta_0)L                           \tag{7}
$$
for large $T$. At these times the actual indicators one step later minus the predictors are martingale differences bounded by one. Persistence outside an event of probability at most $e^{-cK}$ forces the predictor average to exceed $p+b/2$ by the bounded martingale inequality. This implies the starting list event for $\eta=\theta=b/4$.

### Termination and the cost of a step

When $M s^a\ge B$, the list event has probability at most $\exp(-c B)$. Indeed some time has a fraction at least $\theta$ of its entries large. At each one time the entries are independent with the stationary tail of §3. The union over subsets costs at most $2^M$ and the union over times at most $K$. These factors are absorbed since $s$ grows as a positive power of $T$ and $KM\le D$.

Otherwise put
$$
 m=\left\lceil KM s^a/B\right\rceil,\qquad t=ms/2 .
$$
Here $m\le K$ and $m\ge2$ for large $T$ since $a>1$, $u\le S$ and $S\ge\Phi$ grows at least as in (7). Split the times by index modulo $m$. Some class has the required fraction of large entries. Fix a class with $K'$ times. Its gaps are at least $\zeta^j t$ and $K'\ge K/(2m)$. The new lag obeys $\zeta^j(s+t)\le4T$, since $K\ge2$, $\zeta^j s\le2T/(K-1)$ and $m\le K$.

At each class time examine the configuration $\zeta^j t$ time units earlier. Call an entry flagged if at that earlier time the corresponding warnings of §3 have total weight greater than $\delta$. Conditional on the history through this earlier time, the unflagged entries have individual probabilities at most $Ce^{-cs^a}$ of a large deviation and are independent within the time. The preceding class observation is already in that history. Thus the probability that at least $\theta K'M/2$ entries are large and unflagged is at most
$$
           2^{K'M}(Ce^{-cs^a})^{\theta K'M/2}\le e^{-c'B}.         \tag{8}
$$
For each prescribed subset the product estimate follows by conditioning successively, starting at the last time. The last inequality uses $K'M s^a\ge c B$. Hence it suffices to treat at least $\theta K'M/2$ flagged entries.

### Passing to descendants

By summing the warning weights over flagged entries, for some depth $0\le h\le H_0$ and one of the two types in (6), there are at least
$$
         c K'M R^\ell/(1+H_0),\qquad R=\zeta^h,
$$
distinct warning entries at that relative depth over the class. The ancestors at each time are distinct, so there is no duplication. Group the times by the number of these warnings at the time, using bins $[2^i,2^{i+1})$ for positive counts. There are $O(L)$ bins because the number cannot exceed $M4^h$, polynomial in $T$. Some bin gives $K''$ times each with at least $M''=2^i$ such warnings and
$$
                    K''M''\ge c K'M R^\ell/L^2 .
$$
If necessary reduce $M''$ to $\lfloor D/K''\rfloor$, which is at least one since $K''\le K\le D$. After this operation
$$
              K''M''\ge \min(D/2,\ c K'M R^\ell/L^2).             \tag{9}
$$

Take a union over deterministic lists of these selected warning entries. At one step all candidate entries together number at most a polynomial in $T$ since $K M\le D$ and $4^{H_0}$ is polynomial. Thus all choices including the class, type, depth, times and bins cost at most $\exp(O(D\log T))=\exp(o(B))$. For any fixed choice the transfer at the end of §3 bounds its probability by a constant times a new list-event probability. The new list has parameters $K'',M'',j+h$ and lag $s'=(s+t)/R$. All times have undergone the same backward shift, preserving the span. The gaps are at least $\zeta^j t\ge\zeta^{j+h}s'/2$. Subtrees are distinct at each selected time. This verifies the list conditions and explains why the selections can be made without conditioning the new stationary probabilities on adaptively selected locations.

### Progress

Put $x=\log R$, so $0\le x\le S$. From the definition of $m$ and (9),
$$
 \begin{split}
 S'&=(1+a)S-u-x+O(1),\\
 u'&\le\max\{aS-\ell x+O(\log L),\ d_0 L+O(1)\}.                 \tag{10}
 \end{split}
$$
When the first alternative controls $u'$, $S'-u'\ge S-u+(\ell-1)x-O(\log L)$ and
$$
            \Phi'-\Phi\ge0.1(aS-u)+(0.9\ell-1)x-O(\log L).
$$
When the second controls $u'$, $S'-u'\ge(a-1)S-d_0L-O(1)$ and
$$
            \Phi'-\Phi\ge(a-1.1)S-0.9d_0L-O(1).
$$
Since $S\ge\Phi\ge50d_0 L$, both alternatives give $\Phi'\ge1.01\Phi$ for large $T$. The slack $S-u$ starts at $100d_0L+o(1)$, loses at most $O(\log L)$ in the first alternative and is at least $9d_0L-O(1)$ after the second. Thus $u\le S$ is preserved for any fixed number of steps. The cap gives $u\ge d_0 L$ throughout.

Choose a fixed integer $J$ with $1.01^J(1-\beta_0)/2>2$. For sufficiently large $T$ all these estimates hold for the first $J$ steps because the successive thresholds and constants constitute only a fixed finite list. The process must terminate before then, as $S\le\log(4T)$ and $\Phi\le S$. At every step the losses in (8) and at termination are at most $e^{-c B}$, with a positive constant depending on the fixed number of steps. The total cost of the finite sequence of unions and constant probability comparisons is $\exp(o(B))$. Therefore the starting list-event probability is at most $e^{-c'B}$.

The initial martingale comparison now gives $q_k(T)\le e^{-c T^{\beta_1}}+e^{-c' T^{\beta_0}}$, uniformly for $\zeta^k\ge4T$. First take the depth limit, then enlarge the constant at bounded $T$. The theorem follows, including the logarithmic limit by the lower bound $p e^{-bT}$ of #16066 §1.
