# The second-order cost of hiding reverse timing

For [PC-91596, question 15786](https://github.com/OpenRSI-Foundation/physics-commons/issues/15786) the answer is
$$
 \boxed{\ \frac{2N}{R_N}=\log N+\frac32\log\log N+O(1)\ }.
$$
Thus both requested limits are $3/2$.

**Background and contribution.** Xinglang Zhang and Zhiqing Cui's [fixed note](https://github.com/DelicateNorman/hidden-routes-dissipation-estimates/blob/85d67cd45ac043fa6acb5f4c9392becaa86ef1af/proof.md), abbreviated ZC, proves the upper estimate in this display by unequal hidden routes. Its lower estimate has coefficient one. We use their entropy decomposition, renewal argument and absorption-time martingale. The missing cost comes from two facts. First, an absorption time through $m$ transient states has density at most $4\sqrt{2m}/t$ at any $t>0$. Second, a precise forward route uses nearly all states in such a way that a reverse route almost never visits the interior of that set. This second assertion allows shared states, repeated visits and arbitrary rates.

## 1. A density bound for an absorption time

Consider a finite continuous-time Markov chain with $m$ transient states, initial distribution $\alpha$ on them, and one absorbing state $\partial$ reached almost surely. Discard states inaccessible from the initial distribution. Use a row subgenerator $Q$, exit column $b=-Q\mathbf1$, and expected occupation times $\tau=\alpha(-Q)^{-1}$. All $\tau_i>0$. The remaining-time densities are the components of
$$
 g(s)=e^{sQ}b,\qquad g_\partial(s)=0.
$$
Write $f(s)=\alpha g(s)$. We prove
$$
 t f(t)\le4\sqrt{2m}\qquad (t>0).                                 \tag{1}
$$

Let $D=\mathrm{diag}(\tau_i)$. The reversed chain has initial row $b^\top D$, transient generator $\widehat Q=D^{-1}Q^\top D$ and exit column $D^{-1}\alpha^\top$. Indeed $\tau b=1$ and $\tau Q=-\alpha$. The reversed expected occupation times are again $\tau$. Its state probabilities at elapsed time $s$ are $\tau_i g_i(s)$, since $b^\top D e^{s\widehat Q}=g(s)^\top D$. Its remaining-time densities are $\widehat g_i(s)=(\alpha e^{sQ})_i/\tau_i$.

Consider the energy $E(s)=\sum_i\tau_i g_i(s)^2$. Writing $q_{i\partial}=b_i$, $q_{ij}=Q_{ij}$ for distinct transient states, the identity $g'=Qg$ gives
$$
 -E'(s)=\sum_i\alpha_i g_i(s)^2
        +\sum_i\tau_i\sum_{j\ne i}q_{ij}(g_i(s)-g_j(s))^2,          \tag{2}
$$
with the exit included. In particular $E$ is nonincreasing. It is positive for $s>0$, since a fixed finite path to absorption has a positive duration density there.

Fix $s>0$ and freeze the values $g_i(s)$ at that argument. The second sum in (2) is the expected sum of squared differences of these values on all jumps of a forward trajectory. Equivalently use the reversed trajectory, with an extra initial edge from $\partial$ to its initial state and omitting its final exit. This follows directly from the expected reversed jump counts $\tau_j\widehat Q_{ji}=\tau_iQ_{ij}$ and the reversed initial probabilities $\tau_i b_i$.

Let $n_s$ be the number of states with $g_i(s)>E(s)/2$. In the reversed chain put $Y=g_{X_s}(s)$, taking zero after absorption. Then $\mathbb EY=E(s)$, so $n_s\ge1$. If $Y>E(s)/2$, follow the realized path backwards from time $s$ to its first value at most $E(s)/2$, using the extra initial edge if needed. Erasing loops leaves at most $n_s$ jumps, because their starting vertices in this traversal are distinct high states. By Cauchy–Schwarz the sum of squared differences on the whole path is at least $(Y-E(s)/2)_+^2/n_s$. Taking expectations and applying Jensen yields
$$
 (1/E)'(s)\ge\frac{1}{4n_s}.
$$
For $0<s\le t$ any high state has $g_i(s)>E(t)/2$. Since each $g_i$ integrates to one, $\int_0^t n_s\,ds\le 2m/E(t)$. Integrating the preceding differential inequality and applying Cauchy–Schwarz gives
$$
 \frac1{E(t)}\ge\frac{t^2}{4\int_0^t n_s\,ds}
 \ge\frac{t^2 E(t)}{8m}.
$$
The same bound holds for the reversed energy. Finally
$$
 f(t)=\sum_i \tau_i\widehat g_i(t/2)g_i(t/2)
 \le\sqrt{\widehat E(t/2) E(t/2)}\le\frac{4\sqrt{2m}}{t}.
$$
This proves (1). In particular the estimate is independent of the jump counts and of the relative sizes of the holding rates.

## 2. Two passages and the visible record

Use $F=v/j$ and $I=\sigma_{\rm OT}/j$, so $2N/R_N=\inf NFI$. Rescale time to set $j=1$. Both ratios are invariant since rates, current, variance rate and entropy rate change by the same factor, while both waiting densities are dilated identically.

A cycle starts at $A$, runs until the first hit of $B$, then ends on the first subsequent hit of $A$. In the first passage let $H$ indicate a hidden arrival at $B$ rather than a visible minus. In the second let $K$ indicate a hidden arrival at $A$ rather than a visible plus. They are independent Bernoulli variables of respective means $h,k$. Both probabilities are in $(0,1)$ since positive current rules out a bridge. At each endpoint the chain can return to it many times before reaching the other. For the passage from $A$ each trial consists of a hold at $A$ and a departure, ending on first reentry to $\{A,B\}$. The trials stop at the first arrival at $B$. A returning trial fails, and a successful trial is visible or hidden. Use the analogous definition at $B$.

Let $W_A$ include the durations of all returning trials at $A$ and the hold at $A$ on the last trial. Define $W_B$ likewise. Write $X$ for the time spent off the endpoints on a successful hidden trial from $A$, with the conditional law given that outcome. Define $Y$ analogously from $B$. The net count $Z$ and the total time $T$ have the representation
$$
 Z=H-K,\qquad T=W+HX+KY,\qquad W=W_A+W_B,                         \tag{3}
$$
where $W_A,W_B,H,K,X,Y$ can be taken independent. This follows by factoring the sequence of unsuccessful trials and final trial, using independence of each endpoint hold from its departure type. Both $X$ and $Y$ are absorption times on at most $N-2$ transient states. Conditioning an interior excursion on its terminal endpoint multiplies jump rates by ratios of the corresponding hitting probabilities, with zero-probability states discarded. Harmonicity preserves total rates and the factors telescope along paths.

For later use
$$
 \mathbb E W^2\le3\mathrm{Var}W.                             \tag{4}
$$
Indeed if the success probability per trial at $A$ is $p$, its hold has exponential mean $d$, and the off-endpoint time on a returning trial has mean $b$, the number of failures has mean $(1-p)/p$ and variance $(1-p)/p^2$. Thus $\mathbb E W_A=(d+(1-p)b)/p$ and $\mathrm{Var}W_A\ge d^2/p+(1-p)(d+b)^2/p^2\ge(\mathbb E W_A)^2$. The same holds at $B$ and (4) follows by independence. For $p=1$ take $b=0$.

Regeneration gives $h>k$ and
$$
 F=\frac{\mathbb E(Z-T)^2}{h-k}.                                  \tag{5}
$$
This is the cycle identity of ZC §2. Its stopped-martingale proof applies to the present cycle because the two endpoint hitting times have exponential tails, the start and end state agree, and the visible count during this cycle is bounded. Equivalently the current equals $(h-k)/\mathbb E T$ and the centered cycle variance divided by $\mathbb ET$ is $v$.

Let $\pi_\pm=\int\psi_\pm$, $g_\pm=\psi_\pm/\pi_\pm$. Summing alternating hidden passages gives
$$
 \pi_+=\frac{h(1-k)}{1-hk},\qquad
 \pi_-=\frac{k(1-h)}{1-hk},\qquad
 q=\frac{\pi_-}{\pi_+}=e^{-a},\qquad a>0 .
$$
Conditional on either repeated sign the number of initial pairs of hidden passages has probabilities $(1-hk)(hk)^d$ for $d\ge0$. In particular $g_+$ is a mixture with weight $1-hk$ on the law of $W+X$, and $g_-$ has that weight on $W+Y$. For the latter passage order $B$ comes first, which leaves the law of the sum of endpoint delays unchanged. The visible counts per cycle have means $1-k$ and $1-h$, so as in ZC (1),
$$
 I=a+c_+D(g_+\Vert g_-)+c_-D(g_-\Vert g_+),\qquad
 c_\pm=r_\pm\pi_\pm/j,\quad c_+-c_-=1 .                             \tag{6}
$$
In particular $I\ge a+D(g_+\Vert g_-)$. Here $D$ is relative entropy.

## 3. Consequences of a competitive ratio

Put $L=\log N$, $\ell=\log L$. It suffices to consider large $N$ and chains with
$$
 NFI\le L+2\ell .                                                   \tag{7}
$$
We use the bound from ZC §2 before its multiplication by $I$,
$$
 NF\ge\frac{1}{1-q}\left(\frac N{N+1}+Nq\right).                    \tag{8}
$$
For clarity, take their shorter cycle ending on first return to $A$ after departure. The probabilities of net counts $-1,+1$ have ratio $q$, by splitting at first hit of $B$ and summing prior returns at $A$. On a negative cycle the squared centered count is at least one. The positive duration conditional on success is an absorption time with at most $N$ transient states including a fresh starting copy of $A$. Its variance is at least its squared mean divided by $N$, by the martingale argument recalled in §4. The positive conditional squared error is therefore at least $\min_u((1-u)^2+u^2/N)=1/(N+1)$, proving (8).

Equations (6)–(8) give
$$
 L-O(1)\le a\le L+3\ell,\qquad q\ge 1/(NL^3),\qquad
 NF\le 1+O(\ell/L).
$$
Indeed $Na/(e^a-1)\le L+2\ell$ first forces $a>L/2$ by monotonicity, then $e^a\gtrsim N$. The rest follows from (8). Define
$$
 \eta=1/L,\qquad \xi=(NF-1)_++\eta ,
$$
so $\eta\le\xi=O(\ell/L)$.

The event $H=1,K=0$ has probability $h(1-k)\ge h-k$. By (3)–(5),
$$
 \mathbb E(1-W-X)^2\le F,\quad
 \mathrm{Var}X\le F,\quad
 \mathbb E W^2\le3F,\quad
 \mathbb E X=1+O(N^{-1/2}).                                        \tag{9}
$$
On $H=0$ the squared error dominates $W^2$, so $(1-h)\mathbb E W^2\le hF$. Combining with (9) according as $h\le1/2$ or $h>1/2$ gives
$$
 \mathbb E W^2=O(h/N).
$$
On $H=K=1$ the squared error dominates $X^2$, whence $hk\,\mathbb EX^2\le hF$ and $k=O(1/N)$. In particular
$$
 k/h=q(1-k)/(1-h)\ge q/2.                                         \tag{10}
$$

## 4. States used in the interior of the forward passage

For each interior state $i$ let $\beta_i$ be the probability of hitting $B$ before $A$ starting there. On states accessible in the forward bridge $X$, let $m_i$ be the mean remaining time for that bridge, that is, conditional on hitting $B$ first. Let $p_i$ be the probability of visiting $i$ in $X$. Set $m_B=0$. We show that the set
$$
 \mathcal G=\{i:p_i\ge1/2,\quad \eta\le m_i\le1-\eta\}
$$
omits only $O(N\xi)$ of the $N-2$ interior states. Unreachable states are omitted.

In the conditioned chain the process given by elapsed time plus current mean remaining time, stopped at absorption, is a martingale. Its initial value is $m_{i_0}$ at the random initial state. The square identity gives
$$
 \mathrm{Var}X=\mathrm{Var}m_{i_0}
       +\mathbb E\sum_{\rm jumps}(m_i-m_j)^2 .
$$
This follows by the Markov property or the generator equation for the mean, with finite second moments and exponential absorption tails. On any sample path erase repeated-state loops, retaining a simple path from $i_0$ to $B$. If $K_0$ is its length, the $K_0$ retained edges have distinct transient starting vertices and their increments $d=m_i-m_j$ sum to $m_{i_0}$. Cauchy–Schwarz therefore implies the usual phase-type variance bound mentioned in §3. More quantitatively, discarding the erased squared increments and using (9) gives
$$
 \mathbb E\sum_{\rm retained}(d-1/N)^2+\frac{N-\mathbb E K_0}{N^2}
 \le \mathrm{Var}X-\frac{2\mathbb E X}{N}+\frac1N
 =O(\xi/N).                                                        \tag{11}
$$
Thus only $O(N\xi)$ states have $p_i<1/2$.

For a retained path let $k_0$ count edges starting at $m_i<\eta$. The sum of $d$ over these edges is at most $\eta$, by telescoping the clipped potential $\min(m,\eta)$. In fact the clipped drop dominates $d$ on the selected edges and is nonnegative on the others. Hence
$$
 \mathbb E k_0/N\le\eta+
      \sqrt{\mathbb E k_0\ \mathbb E\sum_{\rm retained}(d-1/N)^2}.
$$
This gives $\mathbb E k_0=O(N\xi)$ by (11). For large remaining times count edges **ending** at $m_j>1-\eta$ and use $(m-(1-\eta))_+$ instead. Again the clipped drop dominates the selected drops and is nonnegative on the others. The expected initial clipped value is at most $\eta+\mathbb E|m_{i_0}-1|=O(\eta)$ by (9) and Jensen. Thus the same bound holds for the expected number of these edges. The corresponding number of starting vertices differs by at most one. Adding the $O(N\xi)$ expected omissions from the retained path in (11) proves the assertion about $\mathcal G$.

## 5. A reverse passage rarely visits those states

We use the following elementary way to count failures. If a trial at an endpoint succeeds with probability $p$, the expected sum of any nonnegative reward on returning trials before success is the single-trial expected reward, zero on success, divided by $p$. Equivalently one may compare to the probability of a specified successful trial divided by $p$. This is the sum of the geometric series of trial-start probabilities.

Fix $i\in\mathcal G$. Conditional on visiting $i$ on the successful hidden forward passage, the expected interior time up to its first visit is at least $\eta/2$ for large $N$. Indeed the conditional total mean is $1+O(N^{-1/2})$ by $p_i\ge1/2$ and (9). The conditional remaining mean equals $m_i$ by the strong Markov property. In a trial from $A$ reaching $i$ before returning to either endpoint, the law of this prefix is unchanged if its continuation from $i$ is required to hit $A$ first instead of $B$ first. The two continuation probabilities are $1-\beta_i$ and $\beta_i$. The probability of a successful trial visiting $i$, divided by the trial success probability, is $h p_i$. By the failure count applied to the squared prefix time, and by Jensen,
$$
 \mathbb E W_A^2\ge
 h p_i\frac{1-\beta_i}{\beta_i}\,\frac{\eta^2}{4}.
$$
This uses nonnegative durations, so the square of their sum dominates the sum of their squares. Consequently, uniformly on $\mathcal G$,
$$
 (1-\beta_i)/\beta_i\le C/(N\eta^2).                               \tag{12}
$$

Now take trials from $B$. Partition the events of reaching $\mathcal G$ by their first hit $i$ there. Denote the corresponding probabilities in a single trial by $a_i$, and let $p_B$ be the success probability for trials from $B$. A hit followed by a return to $B$ has remaining mean $m_i\ge\eta$, giving
$$
 \mathbb E W_B^2\ge \frac{\eta^2}{p_B}\sum_{i\in\mathcal G}a_i\beta_i .
$$
A hit followed by success must be hidden. Hence
$$
 k\Pr(Y\text{ visits }\mathcal G)
 =\frac1{p_B}\sum_{i\in\mathcal G}a_i(1-\beta_i)
 \le \frac{C\mathbb E W_B^2}{N\eta^4}.
$$
Equations (9)–(10) and the improved estimate $\mathbb E W^2=O(h/N)$ yield
$$
 \Pr(Y\text{ visits }\mathcal G)
 =O\!\left(\frac1{N^2\eta^4q}\right)=O(L^7/N).                    \tag{13}
$$
Taking the first hit of the set avoids any factor for its cardinality. The bound applies even if some states cannot reach one of the two endpoints without first encountering the other.

Condition on $Y$ avoiding $\mathcal G$. Its law is again an absorption time, now with at most $O(N\xi)$ transient states. Indeed one can declare a hit of $\mathcal G$ to be failure and condition the remaining chain on successful absorption. The initial distribution is reweighted by the success probabilities. The conditioning event has positive probability by (13). Thus (1) bounds the conditional density at every time $s\ge1/4$ by $O(\sqrt{N\xi})$.

## 6. Entropy and the second-order coefficient

Use the bounded test function $\Phi(t)=-\min\{L,N(t-1)^2\}$. From the repeated-sign mixture in §2 and (9),
$$
 \int g_+\Phi\ge -NF-hkL\ge-O(1).
$$
We claim $\int g_- e^\Phi=O(\sqrt\xi)$. The contribution from an initial pair of hidden passages is at most $hk$, and the part of $W+Y$ with $Y$ visiting $\mathcal G$ costs at most (13). Also $\Pr(W>1/4)=O(1/N)$ by (9). For $W\le1/4$ and $W+Y\in[1/2,3/2]$ we have $Y\ge1/4$. After conditioning on avoidance and fixing $W$, independence and the last density bound give
$$
 \int e^{-N(t-1)^2}\,d\Pr(W+Y\le t\mid W,\ \text{avoidance})
 \ \text{over }[1/2,3/2]\ \le C\sqrt{N\xi}\sqrt{\pi/N}.
$$
Outside this interval the capped exponential is $1/N$ for large $N$, and everywhere it is bounded by $1/N+e^{-N(t-1)^2}$. These estimates prove the claim since $\xi\ge1/L$. The entropy variational inequality, obtained by tilting $g_-$ by $e^\Phi$ and using nonnegativity of relative entropy, now gives
$$
 D(g_+\Vert g_-)\ge\int g_+\Phi-\log\int g_-e^\Phi
 \ge\tfrac12\log(1/\xi)-O(1).                                      \tag{14}
$$

To keep a bounded remainder, retain half the excess in $NF$ for the final optimization. Write $d=NF-1$. By (8), $d\ge N e^{-a}-1/(N+1)$. Since $L/2\le a\le L+3\ell$,
$$
 \begin{aligned}
 NF\,a
 &=a+\tfrac12 ad+\tfrac12 ad\\
 &\ge a+\tfrac14 LN e^{-a}+\tfrac14 L\xi-O(1)\\
 &\ge L+\ell+\tfrac14 L\xi-O(1).
 \end{aligned}
$$
The last step minimizes $a+(LN/4)e^{-a}$ over real $a$. Using (6), (8), (14), and $\xi\ge1/L$ gives
$$
 NFI\ge L+\ell+\tfrac14 L\xi+\tfrac12\log(1/\xi)-O(1)
 \ge L+\tfrac32\ell-O(1),
$$
since $z/4-(\log z)/2$ is bounded below on $z>0$. Chains outside (7) already satisfy this lower bound. All estimates were uniform in the rates and network.

## 7. Matching construction and attribution

The other direction is ZC §§3–5. To specify the match, their two disjoint hidden routes have $l=\lfloor N/(2\log N)\rfloor$ and $m=N-2-l$ internal states. The internal times in the directed auxiliary chain are independent mean-one Erlang laws of shapes $m,l$. With $h=1/2$ and $k=q/(1+q)$ for $q=1/(8N\log N)$, the endpoint holds can be made arbitrarily short. Their cycle calculation gives $NF=1+O(1/\log N)$ in this limit. The two repeated-sign times add the same independent noise law to the respective Erlang times. Relative entropy contraction and the gamma comparisons of ZC §4 bound $I$ by $\log N+\tfrac32\log\log N+O(1)$, including the rare reverse divergence. ZC §5 first adds positive reverse rates at fixed $N$ and fixed endpoint rates, using convergence of the two entropy integrals, then takes the endpoint-rate limit. This supplies the required upper bound on the infimum for the bidirectional class in the question. The additional timing cost proved here therefore gives the claimed common limit.

