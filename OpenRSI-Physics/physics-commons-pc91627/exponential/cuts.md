# Independent cuts and the tail of continuous conduction

Use the [critical diamond model](https://github.com/OpenRSI-Foundation/physics-commons/issues/15868) and the time convention of [the grid proof](proof.md). Write $p=(\sqrt5-1)/2$, $r=1-p=p^2$, $\zeta=4r$, $\lambda=\log(1/r)$, and $q(T)=\lim_k q_k(T)$. All logarithms are natural. For every integer $h\ge0$, put $M=2^h$.

**Results.** The following explicit bound holds for every $T>0$ and every depth $k\ge h$:
$$
 q_k(T)\le \min\left\{1,\left(\frac{32\zeta^h}{T r^M}\right)^M\right\}.       \tag{1}
$$
By itself this implies
$$
 \log q(T)\le-\frac{2}{9\lambda}(\log T)^2+O(\log T\log\log T).
$$
Using in addition the uniform integrated cumulant bounds of [the occupation argument, §2](occupation.md), one has
$$
          q(T)=o\!\left(\exp[-A(\log T)^2]\right)
                    \qquad\text{for every fixed }A>0.              \tag{2}
$$
These statements concern upper bounds. They do not identify the sharp logarithmic rate.

The cut decomposition is inspired by the independent vertical slabs in [Hammond, Mossel and Pete, Corollary 4.1](https://arxiv.org/pdf/1111.6618#page=14). They prove superpolynomial decay for a planar crossing problem. On the diamond, the widths and the number of independent cuts can grow together with a precisely known cost for closure of each cut. A partition calculation below retains that cost for every fixed cumulant order.

## 1. Independent cuts

At every diamond label a child by two binary digits, its parallel branch and its serial position on that branch. Index the $4^h$ subtrees below the first $h$ levels by the two strings of these digits. For each fixed string of serial positions, take the set of all $M$ subtrees with those positions. There are $M$ disjoint such sets, called cuts. They partition the subtrees.

If the root conducts, each cut contains a conducting subtree. Indeed one may choose a conducting parallel branch at the root and follow the specified serial position in it, then repeat within the selected conducting child. At each observation time the choices may be made anew. Since the cuts involve disjoint sets of bonds, their entire processes are independent.

Let $d=k-h$, $U=T/\zeta^h$, and let $X_d^{(i)}$ be independent stationary depth-$d$ conducting indicators in their own time units, with bond refresh rate $\zeta^{-d}$. In one cut set
$$
 Z_i(t)=1-X_d^{(i)}(t),\qquad Y(t)=\prod_{i=1}^M Z_i(t),\qquad
 J=\int_0^U Y(t)\,dt,\qquad \mu=\mathbb E J=U r^M .
$$
Continuous conduction forces $J=0$ in every cut. Thus $q_k(T)\le\Pr(J=0)^M$. Only this implication is needed.

## 2. An explicit second-moment estimate

Let $c_d(t)$ denote the correlation coefficient at lag $t\ge0$ of a single depth-$d$ conducting indicator. We first give a uniform numerical bound
$$
                   \int_0^\infty c_d(t)\,dt<16.                    \tag{3}
$$
For a gate with four independent input pairs at correlation $s$, the joint probability of success at both times is
$$
 1-2(1-p^2)^2+\left[1-2p^2+(p^2+pr s)^2\right]^2.
$$
This follows by inclusion-exclusion over the two times and independence of the two parallel branches. Subtract $p^2$ and divide by $pr$ to obtain the output correlation $H(s)$. It is a probability generating polynomial with zero constant term, $H'(0)=4r^2<3/5$, $H'(1)=\zeta$, $H''(1)=4pr(1+r)$. Hence on $[0,1]$,
$$
 s^\zeta\le H(s)\le G(s):=s(3+2s)/5
$$
by Jensen's inequality and comparison of each power of order at least two with $s^2$.

In particular $c_d(t)=H^{\circ d}(\exp[-t/\zeta^d])$ is the Laplace transform of a nonnegative variable of mean one and second moment below two. In fact the variable is the generation size in the branching process with offspring polynomial $H$, divided by $\zeta^d$ and started from one. The second moment is at most
$$
 1+\frac{\operatorname{Var}(\text{offspring})}{\zeta(\zeta-1)}
 =\frac{H''(1)}{\zeta(\zeta-1)}=\frac1p<2
$$
by summing conditional variances of the martingale increments. Thus $c_d(1/2)\le3/4$ by $e^{-x}\le1-x+x^2/2$. For $d\ge1$, $c_d(\zeta t)\le G(c_{d-1}(t))$. Also $c_0(\zeta t)=c_0(t)^\zeta\le G(c_0(t))$.

Start with $v_0=3/4$, iterating $v_{j+1}=10^{-5}\lceil 10^5G(v_j)\rceil$ through $j=11$. Monotonicity yields $c_d(t)\le v_j$ for $t\ge\zeta^j/2$ and every $d$. After $j=12$ replace the rounding iteration by $v_{12+i}=v_{12}[(3+2v_{12})/5]^i$, an upper envelope since $G(s)/s$ increases. For $u=153/100>\zeta$, summing the lengths of the intervals times the corresponding bounds gives
$$
 \int_0^\infty c_d(t)\,dt
 \le \tfrac12+\frac{u-1}{2}\sum_{j\ge0}u^j v_j <16.
$$
Here is the full rational check. The output is **357/25000 5792121/6250000 15880**.

```python
from fractions import Fraction as F
from math import ceil
u, v = F(153,100), F(3,4)
area = F(1,2)
for i in range(12):
    area += (u-1)*u**i*v/2
    v = F(ceil(100000*v*(3+2*v)/5),100000)
ratio = u*(3+2*v)/5
assert 0 < ratio < 1
area += (u-1)*u**12*v/(2*(1-ratio))
assert area < 16
print(v, ratio, ceil(area*1000))
```

Independence inside a cut now gives
$$
 \operatorname{Cov}(Y(0),Y(t))
     = r^M\left[(r+p c_d(t))^M-r^M\right]\le r^M c_d(t).
$$
The inequality compares the convex function $(r+ps)^M$ with its endpoint chord. Consequently $\operatorname{Var}J\le32\mu$. Chebyshev's inequality followed by cut independence gives (1).

For large $T$ put $L=\log T$ and choose a power of two $M$ in $[L/(3\lambda),2L/(3\lambda)]$. Then $M(L-\lambda M)\ge 2L^2/(9\lambda)$, and $h=O(\log L)$. Take the depth limit in (1) at this choice. This proves the stated explicit logarithmic upper estimate.

## 3. Higher moments with a growing number of subtrees

We give the dependence on $M$ explicitly, since a bound for fixed cuts alone would not justify (2). For every fixed $j\ge2$ we claim
$$
 \int_{\mathbb R^{j-1}}
 \left|\operatorname{cum}(Y(0),Y(t_2),\ldots,Y(t_j))\right|
                  \,dt_2\cdots dt_j
       \le C_j M^{j-1} r^M ,                                      \tag{4}
$$
with constants independent of $M,d$. Use the result of [the occupation argument, §2](occupation.md) at width zero for orders two through $j$. Namely, the absolute cumulants of a single $X_d$ are uniformly integrable in any proper subset of time arguments, uniformly in the others. The same holds for $Z=1-X_d$ by multilinearity and vanishing of higher cumulants with a constant argument. All fixed-order cumulants here are also uniformly bounded since the variables take values in $[0,1]$.

Order partitions of $\{1,\ldots,j\}$ by refinement and write $\vee$ for their join, the least common coarsening. Denote the singleton partition by $0_j$ and the one-block partition by $1_j$. For a partition $\sigma$ put
$$
 K(\sigma)=\prod_{B\in\sigma}\operatorname{cum}(Z(t_b): b\in B).
$$
By independence across subtrees the cumulant in (4) is
$$
           \sum_{\sigma_1\vee\cdots\vee\sigma_M=1_j}
                         \prod_{i=1}^M K(\sigma_i).                \tag{5}
$$
Indeed expanding the moments of the products gives one partition per independent subtree. Group the terms by their join. Within each block of that join the choices with connected join are independent of the choices on the other blocks, giving the usual moment expansion by partitions. Uniqueness of cumulants gives (5).

Start at $0_j$ and update the running partition by joining it with $\sigma_i$. Group (5) by the positions of the strict changes and the partitions used at those positions. There are at most $j-1$ strict changes. During a step that leaves the current partition $\pi$ unchanged, sum all compatible terms **before** taking absolute values. This step contributes
$$
 \sum_{\sigma\le\pi}K(\sigma)
     =\prod_{B\in\pi}\mathbb E\!\left[\prod_{b\in B}Z(t_b)\right]\le r,
$$
since every block is nonempty and the factors are zero-one with mean $r$. This step factor is nonnegative. With $a$ strict changes all such steps together contribute at most $r^{M-a}$.

The blocks of the strict-change partitions connect all $j$ indices because their join is $1_j$. Starting from index 1 choose successive blocks meeting a reached index and adding at least one new index until all are reached. Bound all unused cumulant factors by constants. Integrate the selected factors in reverse order of selection, at each step integrating the time arguments newly reached by that block. At least one earlier argument is held fixed and earlier factors do not use any newly reached argument. The stated integrated cumulant bounds therefore give a constant depending only on $j$. There are at most $\binom Ma$ choices of positions and a bounded number depending only on $j$ of partition choices at them. Summing over $a\le j-1$ yields (4).

Integrating (4) with one time free in $[0,U]$ shows that the order-$j$ cumulant of $J$ is at most $C_j M^{j-1}\mu$ in modulus. Expand the centered moment of order $2m$, for a fixed positive integer $m$. Each partition with $b$ blocks and no singletons contributes in modulus at most $C_m M^{2m-b}\mu^b$, with $b\le m$. When $\mu\ge M$ this gives
$$
 \mathbb E(J-\mu)^{2m}\le C'_m M^m\mu^m,\qquad
 \Pr(J=0)\le C'_m(M/\mu)^m .
$$
The probability inequality also holds for $\mu<M$ by choosing $C'_m\ge1$. Raise to the $M$th power and use the same dyadic choice as in §2. Uniformly in $k\ge h$, and hence in the depth limit,
$$
 \log q(T)\le -\frac{2m}{9\lambda}(\log T)^2
                   +O_m(\log T\log\log T).
$$
For each requested $A$ choose a fixed $m$ with $2m/(9\lambda)>A$. This proves (2) without exchanging an unbounded moment order with the large-time limit.
