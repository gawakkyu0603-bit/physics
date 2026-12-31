# Continuous conduction on the critical diamond

This note treats [PC-91627](https://github.com/OpenRSI-Foundation/physics-commons/issues/15868), the diamond case of [Alves, Baldasso, Moreira and Teixeira, §12, Problem 7](https://arxiv.org/pdf/2606.11503v1#page=39). Their Theorem 4.1 concerns two observation times. We need estimates for an entire interval, including losses that are repaired before the next observation.

## 1. Result

Write $p=(\sqrt5-1)/2$, $r=1-p=p^2$, and $\zeta=4r>3/2$. Then $q(T)$ exists for every $T>0$. We give its large-$T$ order by an explicit finite function of $T$. The answer is a combinatorial expression. Its size grows rapidly. It requires no infinite-time constants, limiting probabilities or network optimization.

For $T\ge1$ put
$$
 m=\lceil10 T^2\rceil,\qquad h=\lceil\log_\zeta m\rceil,\qquad
 w=\exp[-T/(m\zeta^h)] .
$$
Form an array on the subsets of $\{0,\ldots,m\}$. Set $v(\varnothing)=1$ and
$$
 v(\{j_1<\cdots<j_b\})=
 p\prod_{\ell=1}^{b-1}(p+r w^{j_{\ell+1}-j_\ell})\quad (b\ge1).
$$
Apply the following operation $2h$ times, using the previous array on the right.
$$
               v(S)\ \longleftarrow\ \sum_{J\subseteq S}(-1)^{|J|}v(J)^2.
                                                               \tag{1}
$$
Write $A_m(T)$ for the resulting entry at the full set.

**Theorem.** For the indicated $m$,
$$
       \tfrac12 e^{-r/2} A_m(T)\le q(T)\le e^{r/2} A_m(T).         \tag{2}
$$
More generally for all integers $m\ge 10 T^2$ with $h,w$ defined by that $m$,
$$
       (1-5T^2/m)e^{-5r T^2/m}
       \le\frac{q(T)}{A_m(T)}\le e^{5r T^2/m}.                    \tag{3}
$$
Thus, for example, $m=\lceil 10 T^2\log(2+T)\rceil$ gives an asymptotic equivalent, with relative error $O(1/\log T)$. Each step of (1) needs only $O(m2^m)$ arithmetic operations. After squaring and multiplying by the parity sign, sum over submasks by processing one index at a time, adding the entry without that index into the entry with it. The formula specifies the order up to fixed factors directly in terms of $T$. We do not identify it with a simpler elementary tail.

The proof has two uniform relative comparisons. The first controls the number of hierarchical levels. The second controls the mesh even after conditioning on success at *all* the sample times. An unconditional mesh error alone would be insufficient in (2).

## 2. Comparing depths

An output at depth $n$ is the diamond Boolean function of its $4^n$ final bits. Unless specified otherwise, time is scaled so that every bit refreshes at rate $\zeta^{-n}$. At a fixed time all bits have the independent Bernoulli law of parameter $p$. The output is one with probability $p$. In a depth-$n$ network each depth-$(n-1)$ child runs in its own scaled time divided by $\zeta$. The time horizon in this convention is $T$.

At unscaled rate one, the total expected number of pivotal bits is $\zeta^n$, by differentiating the product-measure probability $F^{\circ n}(p)$, where $F(x)=2x^2-x^4$. Every pivotal bit is open with probability $p$ independently of its pivotality. The scaled stationary loss rate is therefore $pr$.

Restrict the finite-state generator of the scaled process to conducting states, retaining its diagonal so exits are killing. This submatrix is self-adjoint and nonpositive in stationary weights, by reversibility and extension of test functions by zero. Its exponential gives the killed transition probabilities by the finite forward equation. Thus $q_n(u)/p$ is the Laplace transform of a probability law on nonnegative rates, by taking the matrix element against the normalized indicator of conduction. The mean is $r$, from the loss rate. Consequently
$$
 q_n(u)\ge p e^{-ru},\qquad -r\le(\log q_n)'(u)\le0 .             \tag{4}
$$
For the slope bound the logarithm is convex and its derivative at zero is $-r$.

For the two endpoints there is also a uniform second-order bound. Expand the centered, variance-one depth-one output in the orthonormal products of centered, variance-one input bits. The squared coefficients sum to one. Let $D$ have the law of the degree of a product sampled with these weights. Its support is contained in $\{1,2,3,4\}$. Its mean is $\zeta$, since summing the squared coefficients involving an input gives the expected conditional variance given all other inputs, which equals its pivotal probability after normalization.

For independent copies of input pairs with marginal $p$ and correlation $x$, the output correlation is $\mathbb E x^D$ by this same expansion. Composition therefore gives the scaled two-time output correlation at lag $u$ as
$$
 \mathbb E\exp(-u Z_n/\zeta^n),
$$
where $Z_0=1$ and $Z_n$ is the generation size of the branching process with offspring $D$. This also follows from the single-bit correlation $e^{-u/\zeta^n}$ by composing the generating function $n$ times. Conditioning on the preceding generation gives
$$
 \mathbb E (Z_n/\zeta^n)=1,\qquad
 \mathbb E (Z_n/\zeta^n)^2
 \le 1+\frac{\mathrm{Var}(D)}{\zeta(\zeta-1)}<10,
$$
using $D^2\le4D$. It follows that, for any nonempty deterministic finite time set of span $u$, the probability of conducting on that set belongs to
$$
                [p e^{-ru},\quad p(1-ru+5ru^2)].                 \tag{5}
$$
The first bound uses the whole interval. The second uses only its endpoints and $e^{-x}\le1-x+x^2/2$ for $x\ge0$.

Take $0\le u\le s\le1/10$. A single stationary bit run at speed $1+5s$ conducts on such a set with probability at most
$$
 p[p+r e^{-(1+5s)u}]\le p(1-ru)\le p e^{-ru}.
$$
Indeed $1-e^{-(1+5s)u}\ge (1+5s)u-(1+5s)^2u^2/2\ge u$. At speed $1-5s$ its probability is at least $p e^{-r(1-5s)u}\ge p(1-ru+5ru^2)$. Empty sets have probability one in all cases.

Compare depths $n\ge h$, keeping the top $h$ levels and treating the $4^h$ remaining subtrees as independent input processes. Fix a finite observation set in $[0,T]$. After all the other input paths are fixed, monotonicity makes the requirement on one input either impossible or precisely that it conduct at a deterministic subset of observation times. That subset has span at most $s=T/\zeta^h$ in the input's own time. Hence (5) permits replacing one input at a time by the faster or slower single bit for a lower or upper bound. Passing to nested dense meshes, including both endpoints, gives
$$
 q_h((1+5s)T)\le q_n(T)\le q_h((1-5s)T),\qquad s\le1/10 .
$$
This passage uses only finite chains, whose paths are right continuous with finitely many jumps on compact intervals. In particular a missed loss before the right endpoint persists on a nonempty interval almost surely.

By (4) this yields
$$
             |\log q_n(T)-\log q_h(T)|\le5rT^2/\zeta^h.           \tag{6}
$$
For each fixed $T$ the logarithms are Cauchy. We have proved existence and strict positivity, and (6) holds also with $q_n$ replaced by $q$.

## 3. Uniform control after conditioning on many observations

Call a conducting input bit to a gate *required* if its change to zero disconnects the gate. For a diamond gate with its two parallel branches, a child is required exactly when its branch is the sole conducting branch and both inputs on that branch are one.

First consider a fixed-time product configuration of the final bits weighted by any nonnegative increasing function $W$ and conditioned on conduction. Ignore choices of zero total weight. Under that law the expected number of required children of the top gate is at most $\zeta$. In fact let $a,b,c$ be the probabilities that just the first, just the second, or both branches conduct, respectively. Given that the first conducts, the second conducts with probability at least $p^2$. To see this, fix all bits in the first branch in a conducting configuration. The remaining tilt is increasing, so the probability of the increasing second-branch event is at least its product-law value by positive association. The same reasoning with the branches exchanged gives
$$
       c\ge p^2(a+c),\qquad c\ge p^2(b+c).
$$
Hence $a+b\le 2(1-p^2)/(2-p^2)=2p^2$, using $p+p^2=1$. The required count is $2(a+b)$ in expectation.

It follows by induction that under any such tilt the expected number of pivotal final bits on conduction is at most $\zeta^n$ at depth $n$. The depth-zero count is one. Fixing all bits outside a given child, either this child cannot be required, or it must conduct and the remaining weight is increasing on its bits. In the latter case apply the induction bound inside that child and sum over required children. Positive association of product bits used here follows by conditioning on successive coordinates, with the one-coordinate inequality immediate.

Let $H$ require root conduction at an arbitrary finite set of deterministic times, possibly empty. Under $H$, the expected number of output changes in any interval of length $s$ is at most $2rs$. To prove it, at a time $t$ outside the finite set let $h_-(x),h_+(x)$ be the conditional probabilities of the past and future requirements given configuration $x$ at $t$. Both functions are increasing by the common-refresh coupling and stationarity with reversibility for the past. The configuration law under $H$ is the product law $\pi$ weighted by $h_-h_+$.

Write $Q$ for the generator, $\mathcal A$ for the set of conducting configurations. The conditional expected number of losses per unit time at $t$ is
$$
 \frac{1}{\Pr(H)}
 \sum_{x\in\mathcal A,\,y\notin\mathcal A}
        \pi(x) h_-(x) Q(x,y) h_+(y).
$$
This follows by inserting a jump in the finite transition semigroup, or by the Markov property on an infinitesimal interval. Each contributing jump changes an open bit to closed. Thus $h_+(y)\le h_+(x)$ and the unweighted exit rate from $x$ is $r\zeta^{-n}$ times its pivotal count. Applying the tilted count bound conditional on conduction gives a loss rate at most $r$. The gain estimate follows by reversing time. Integrating proves the claimed bound. The finite set of prescribed times contributes no jumps of positive probability.

Now suppose there is at least one time of $H$ in a window of length $s$. We claim
$$
 \Pr(\text{at least two output changes in the window}\mid H)\le 5s^2 .
                                                               \tag{7}
$$
At depth zero a bit needs two or more refreshes. Conditional on its Poisson clock points, the probability of $H$ is $p^j$ where $j$ counts the distinct holding intervals containing prescribed times. Inserting points only increases $j$. Adding extra independent uniform points in the window therefore shows that conditioning on $H$ can only decrease the tail of the number of points there. The Poisson tail is at most $s^2/2$.

At positive depth fix all child paths except one. Under $H$, the remaining child has only a finite set of required times, by the same monotonicity used in §2. Its probability of changing in the window is at most $2rs/\zeta$, even if its required set is empty. For two distinct children, condition first on all paths except one and then apply the single-child bound to the other. Their probability of both changing is at most $(2rs/\zeta)^2$.

If only one child changes and the root changes twice, the gate as a function of that child is the identity throughout the window. In particular the child is required at a fixed observation time in the window. The condition that the gate be the identity at that time depends only on the other children. Fixing their paths and using the induction hypothesis in the varying child bounds this case by $5(s/\zeta)^2$ times the conditional probability that the child is required at that time. At this observation the root configuration has an increasing weight from its past and future and is conditioned on conduction. Thus the sum of the required probabilities over children is at most $\zeta$. Adding the six two-child bounds proves (7), since
$$
         6(2r/\zeta)^2+5/\zeta=3/2+5/\zeta<5.
$$

## 4. A finite function for the tail

At depth $h$ observe the output on the $m+1$ equally spaced times from zero through $T$. For a subset of observation times the single-bit probability of conducting on that subset is the initial array in §1 by the two-state transition formula. Squaring is the all-open probability for a series pair of independent children. Taking the alternating subset sum gives the all-closed probability for that pair by inclusion-exclusion. Applying the same operation again yields the all-open probability for two such pairs in parallel. Thus (1) applied twice per level gives exactly the grid probability $A_m(T)$.

Condition on success at all grid points. Any loss in a mesh interval must be repaired there, apart from null endpoint events. By (7) the probability of any missed interruption under this conditioning is at most $5m(T/m)^2$. Hence
$$
        (1-5T^2/m)A_m(T)\le q_h(T)\le A_m(T).
$$
Combining with (6) gives (3) and (2). The number of scalar array operations grows with $T$, while the comparison factors do not. In particular both changes of scale in the formula are justified by relative estimates even for very small persistence probabilities.
