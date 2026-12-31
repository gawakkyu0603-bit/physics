# Independent review of the maximal-rank corollary for PC-91640

**Verdict.** I found no gap in the maximal-rank implication, the necessary conditions for a counterexample, or the equality analysis in §4 of the one-full-row proof. The corollary remains conditional on the two stated input theorems. Neither the corollary nor the examples rule out the remaining rank-changing case.

## Reviewed versions

| File | SHA-256 |
|---|---|
| max-rank.md | 6005DBA3165A778CBE3EA49A3C07D554212BB3EA04BEB34D17D82E001C026A25 |
| full-one.md | 171FCB1A9DF9A6C37FBEBD0E96AD30CA427D6AD35F194283843BFCA17BE04761 |
| Parent submission, proof.md | 5FACE832412B0B537870F975C0FEBAFDC7AC79D7E8B1A0F2607FFC2CA848C9CB |

I checked the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15993) and the scalar comparisons, tensor contraction and support conventions of [Yang and Gour](https://arxiv.org/pdf/2612.06433), pp. 8–10 and 13–15. The test here is for $1<p<2$ in finite-dimensional complex matrix spaces.

## Maximal rank and the contrapositive

For the maximal-rank factor, the leading $r$ by $r$ block remains invertible near $X$. Invertible block elimination expresses rank as $r$ plus the rank of the Schur complement. All first-order coefficients $C_{22}$ must therefore vanish. For a right copy, $XB^*=0$ first kills the support columns of $B$, and $BB^*=XX^*$ kills its null rows and gives $B_{12}B_{12}^*=S^2$. In the two-parameter identity the $bc$ coefficient is $-C_{21}S^{-1}B_{12}$, with no contribution from the inverse's derivative. The rightmost two factors compose to a coisometry, so every $C_{21}$ vanishes. Deletion of common zero rows preserves the norm, the nonzero singular values and the topology of the unit sphere, including on products. The left-copy argument needs simultaneous adjoints, as stated. If this factor has neither copy, the pair satisfies both exclusions of Theorem 1 of the singular criterion.

In any counterexample, negating those two exclusions gives a common side. With that side chosen as the right, a first-order rank gain occurs if some $C_{22}$ is nonzero. Otherwise a $C_{21}$ must be nonzero and the affine coefficient in $b$ for $H=C+bB$ has nonzero slope. Thus a fixed choice of $b$ gives a quadratic rank gain. The elimination matrices and their inverses are bounded as $t$ tends to zero. The singular-value inequalities for invertible left and right multiplication therefore compare $\sigma_{r+1}$ to the largest singular value of the Schur complement up to fixed positive factors. The claim is existential for each factor. Other lines could create rank at higher order. With both copies the Schur complement is exactly $-t^2 C_{21}S^{-1}B_{12}$ of rank $r$, since $C_{21}$ is injective. This verifies the asserted rank $2r$. The final Jensen example is correct because the left copy has orthogonal output range and the same input Gram matrix.

## Equality in the mixed comparison

In §4 no local minimality on the enlarged first space is needed. There are no actual null rows in that factor. Hence $G_1>0$, and the finitely many positive-support ratios $e_p/g_p$ are strictly below one, including repeated singular values. The other ratios are zero. Lemma 7 applied with the first bound $\kappa G_1$ and the second bound $D_2$ leaves $(1-\kappa)G_1\otimes D_2$ in addition to the scalar gaps. The identity $\sum_j A_{X_1}(W_j)=w^*(G_1\otimes I)w$ is basis independent. Individual $u_j^0$ need not belong to $\ker\Delta_{X_2}$. The tensor $W$ lies in the required subspace by (42), and changing to its adapted second basis preserves that sum.

At equality the tensor contraction vanishes and the skew-Hermitian comparison kills the skew-Hermitian part on the joint support. All remaining terms in the contraction there are strictly positive weights times squared moduli. Outside the support the weights vanish. A single null coordinate gives a strict scalar gap even when the other two positive singular values coincide, since the limiting ratio is $p/2<1$. Two null row coordinates are impossible in the actual first factor. Thus only $12\otimes12$ can remain. Every first slice then satisfies $A_{X_1}(W_j)=\operatorname{Tr}D_* W_j W_j^*$. The right side of (7) vanishes, leaving a strictly positive lower bound $q_2$ in §5, also for $W=0$.

## Supplementary exact check

For $p=3/2$ and singular values $a^2,b^2$ I verified the following comparisons with rational arithmetic. Running the code in Python 3 printed `256 144`. This checks the signs and zero cases on a finite grid. The proof for the full interval uses the analytic comparisons above.

```python
from fractions import Fraction as Q
from itertools import product

def coeff(a,b):
    D=(a+b)*(a*a+b*b)
    return (a*a+a*b+b*b)/D, a*b/D

values=[Q(i) for i in range(1,5)]
ng=nz=0
for a,b,c,d in product(values,repeat=4):
    g,e=coeff(a,b)
    h,v=coeff(c,d)
    G,E=coeff(a*c,b*d)
    assert g>e>0 and h>v>0
    assert G-E>=g*h-e*v and G+E>g*h+e*v
    ng+=1
for a,c in product(values,repeat=2):
    for b,d in product([Q(0)]+values,repeat=2):
        if b*d: continue
        g,e=coeff(a,b)
        h,v=coeff(c,d)
        G,E=coeff(a*c,b*d)
        assert E==e*v==0 and G>=g*h
        assert (G==g*h)==(b==d==0)
        nz+=1
print(ng,nz)
```
