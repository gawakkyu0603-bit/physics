# Independent audit of time cumulants and occupation

Reviewed [occupation.md](occupation.md), SHA-256 **75A210E4754112B5DCEC9D288EC1F931269126B621FF08585424BB65BB3F4EEE**.

**Verdict.** I found no logical defect in the revised proof. Its uniform occupation moment bounds imply persistence upper bounds at every polynomial order. The final central limit theorem is for the centered time integral divided by $\sqrt T$ along diverging depth and time, without a relation between them. The moment bound alone supplies neither a matching lower bound nor the fixed-time persistence limit. Those issues are distinct in the [original question](https://github.com/OpenRSI-Foundation/physics-commons/issues/15868).

## Scope and proof checks

* [Alves et al., Theorem 4.1](https://arxiv.org/pdf/2606.11503v1#page=14) concerns two-time conduction. [Hammond, Mossel and Pete](https://arxiv.org/pdf/1111.6618) give a general decorrelation-to-exit inequality in Theorem 1.1 and a superpolynomial result for planar crossings in Corollary 4.1 via independent slabs. Here the higher integrated cumulant estimates for products of grouped samples are the substantive additional input. The diamond calculation does not settle [Problem 7](https://arxiv.org/pdf/2606.11503v1#page=39) for general hierarchical seeds.
* I rederived the pair recursion by inclusion-exclusion over times. The joint gate success probability for input correlation $s$ is $1-2(1-p^2)^2+[1-2p^2+(p^2+p(1-p)s)^2]^2$. Centering and normalizing agrees with $H'(0)=4p^4$ and $H'(1)=\zeta$. The normalized branching population has square-summable martingale increments. Its zero-limit probability is a fixed point of the generating polynomial because the descendant processes are independent. The polynomial is strictly below the identity on $(0,1)$ and a mean-one limit excludes probability one. Each generation is positive, so convergence to a positive limit implies a positive infimum along that sample path. This proves the uniform decorrelation by dominated convergence.
* Association follows from the monotone representation using ordered sample times. The covariance estimate for two products follows by applying association to a sum minus its product twice. For boundedly many sample slots it gives uniform convergence of all joint moments to their factored values across separated groups. Only a nonsingleton cumulant on distinct separated groups is made small in the recursion.
* At fixed depth the coupling across the largest gap only needs one refreshed copy per leaf between the two groups, outside the offset windows. Its failure probability controls all cross moments and hence the cumulant. Integrating the resulting exponential bound in any proper subset of anchors is legitimate since one fixed anchor controls the maximal distance. The exponential constant need not be uniform in depth at this initialization.
* Merging a nearby pair leaves the connected partition with a single block, or two blocks separated by the pair, since a single merge cannot connect three components. This gives the stated bipartition correction. The revised integration order correctly leaves a fixed-anchor part for the outer integral. If a part has no fixed anchor, integrating its other variables with its near endpoint held fixed costs a uniform induction constant, followed by at most $2D$ for this endpoint. In the merged term, splitting by the earlier anchor and fixing the difference preserves the proper-subset hypothesis. The induction allows the enlarged width $W+D$ at lower order.
* In the expansion at depth $h$, compressing all selected slots of a single group and subtree into one product ensures every cumulant block has distinct group indices. Connectedness suffices to choose successive intersecting blocks reaching new indices. Integrating in reverse order then leaves at least one earlier anchor fixed for each chosen block. The rescaling costs at most $\zeta^{h(r-1)}$ even for proper subsets containing fewer than $r-1$ free anchors.
* If a full block has another nonsingleton companion, fixed $h$ and large separation make the latter uniformly small. With only singleton companions the sum of their factors is exactly the coefficient in the conditional expectation polynomial obtained by averaging the other subtrees separately in each group. At a single slot the sibling tests along the path to the distinguished subtree use disjoint bits, giving pivotal probability $a^h$. A union bound controls the oscillation by $Ma^h$ for arbitrary assignments, including repeated times treated as formal slots. Inclusion-exclusion gives the claimed $M3^M a^h$ coefficient bound. There are $4^h$ possible distinguished subtrees. The base $4a^r\zeta^{r-1}$ is $\zeta^3/4<1$ at $r=2$ and decreases with $r$. Choosing $h$ before $D$ is essential and is respected in the proof.
* For the integral the first cumulant vanishes after centering and every fixed higher cumulant is $O(T)$. The moment expansion and the persistence implication follow. To pass to the variance limit, iterate the small-correlation estimate on geometric intervals of ratio $\zeta$, using the depth-zero continuation. The majorant is integrable because $b\zeta<1$. The normalized higher cumulants tend to zero, and moment determinacy of the Gaussian yields the stated limit.

## Finite algebra diagnostic

I checked the merge formula with artificial integer joint moments using Möbius inversion on set partitions. All **28** tests passed. This checks the signs and combinatorial multiplicities through order eight. The argument by connected partitions is needed for general orders.

```python
from math import factorial
def partitions(xs):
    if not xs:
        yield ()
        return
    for p in partitions(xs[1:]):
        yield (xs[0],)+p
        for i in range(len(p)):
            yield p[:i]+(xs[0]|p[i],)+p[i+1:]
def product(xs):
    a=1
    for x in xs:
        a*=x
    return a
def cumulant(xs):
    return sum((-1)**(len(p)-1)*factorial(len(p)-1)*
               product(1+((29*i*i+17*i)%103) for i in p)
               for p in partitions(xs))
cases=0
for n in range(2,9):
    x=[1<<i for i in range(n)]
    for j in range(1,n):
        rest=x[1:j]+x[j+1:]
        lhs=cumulant([x[0]|x[j]]+rest)
        rhs=cumulant(x)
        for s in range(1<<len(rest)):
            a=[x[0]]+[v for i,v in enumerate(rest) if s>>i&1]
            b=[x[j]]+[v for i,v in enumerate(rest) if not (s>>i&1)]
            rhs+=cumulant(a)*cumulant(b)
        assert lhs==rhs
        cases+=1
print(cases)
```
