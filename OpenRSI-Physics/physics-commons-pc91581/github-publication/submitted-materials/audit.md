# Independent review of PC-91581

**Verdict.** The proof establishes its stated partial result for all locally commuting checks, with no restriction on overlap or the number of independent generators. It does not settle [issue 15752](https://github.com/OpenRSI-Foundation/physics-commons/issues/15752) for globally commuting Pauli checks that fail to commute at an individual site. I found no gap in its inequality or the stated equality case.

## Scope and earlier work

I compared the statement with [Chen et al., Conjecture 1](https://arxiv.org/pdf/2611.34474#page=7) and the [earlier analysis by trureturing](https://the-omega-institute.github.io/trureturing-mdbook/Library/Divergence/chen2026noisyquantummemory.html). The latter supplies the bit-to-erasure comparison. It also covers independent bit and phase errors, a class of correlated spectra satisfying three multiplicative inequalities, and arbitrary spectra for a single generator. Those specializations alone do not cover the new combination. For instance the two checks $ZZI, IZZ$ share the central site. The law $(4,1,0,1)/6$ has threshold squared norm $1/2$ and absolute attenuations $2/3,2/3,1/3$. No axis permutation can make all three multiplicative inequalities hold. A Pauli translation preserves these magnitudes. Furthermore no one attenuation is the product of the other two, excluding independence in any axis choice. This comparison is limited to the stated prior results.

## Mathematical checks

* In the local basis, the syndrome determines a coset of $C$ with $M=2^k$ choices for the bit part of the error. The phase part modulo $C^\perp$ has $M$ classes for each such choice. For each non-null syndrome, exactly $M$ observations $Y$ give that syndrome, each of probability $q_s/M$. For fixed $Y$, distinct compatible bit errors give distinct unit vectors. Parseval on the phase quotient gives a factor of $M$. Thus the normalized sum of character contributions equals $M$ times the original collision quantity. Zero-probability syndromes never need conditional distributions.
* The perspective extension is continuous at zero on the nonnegative probability cone with $t$ equal to the sum of coordinates. Separate convexity allows sitewise extremization. Every subthreshold point is on a segment in the feasible simplex, even if it has some zero coordinates. At threshold, after translating to $x\ge0$, squaring $|b-c|\le1-x$ gives $bc\ge x(1-x)$. The squared signed weights therefore have normalized bias at least $2x/(1+x)\ge x$ when $x<1$. At $x=1$ both signed weights vanish.
* Outside the character support, the target's sign omits that site's phase bit, so conditioning on the input bit and all other observations leaves the output of that site independent of the target. The variance increment is the squared norm of the conditional covariance with the output divided by the output variance. This gives the formula in Section 2, including the strict comparison for $0<x<1$ and nonuniform, nondeterministic input with distinct conditional means.
* The affine fiber may project many-to-one onto the character support. The use of distinct basis vectors for the full codewords retains all multiplicities in the sum of squared means. Replacing each $h_i^2$ by $v_i$ times a probability gives one factor $L_J$ back from forming $P'$. The resulting expression in (3) has exactly one $L_J$ in its denominator.
* Since $Q$ is symmetric stochastic, convexity of the reciprocal gives $1/(Q^2P')\le Q(1/(QP'))$ componentwise when the quantities are positive. If $P'$ has zeros, uniform smoothing passes to the limit since $Q^2P'=P>0$ in the case being considered. The choice of zero attenuation at $\nu=0$ works because $x=0$ then. For the common reveal set $R$, avoiding all sites of the support contributes the product of the nonreveal probabilities, and exactly $L_R$ characters survive.
* For equality, linear dependence of varying coordinate functionals supplies a varying bit determined by the others. When all attenuations are nonzero at threshold, the product channel on the remaining bits is invertible and strictly positive. It cannot map the two distinct conditional distributions of the remaining clean bits to the same output distribution. Thus the selected bit has a posterior strictly between zero and one and different from $1/2$ with positive probability. The two conditional codeword means have disjoint support, forcing strictness already for the zero character. Independence of all varying coordinates instead makes $C$ a coordinate subspace. The fixed sites contribute syndrome only, and the $k$ free sites give exactly $2^{-k}$. This classification uses the stated nondegeneracy hypotheses.

## Independent exact enumeration

The following Python 3.9+ code checks every nonzero binary subspace in lengths 1 through 4, respectively 1, 4, 15 and 66 subspaces. It enumerates the physical Pauli errors and stabilizer cosets with integer weights. In the threshold cases it also checks each individual reveal bound and compares the character sum with direct grouping. Nine law patterns per code give 774 tests including repeated, translated, heterogeneous, degenerate and strictly subthreshold inputs. All checks passed with assertions enabled.

```python
from fractions import Fraction as F
from math import prod

def spaces(n):
    spaces={frozenset([0])}
    for i in range(n):
        old=spaces.copy()
        for S in old:
            for t in range(1 << i,2 << i):
                spaces.add(S | frozenset(t ^ b for b in S))
    return [s for s in spaces if len(s)>1]

def check(n,C,p):
    N=1<<n
    M=len(C)
    I=range(N)
    W=prod(map(sum,p))
    s=lambda e:min(e^u for u in C)
    def sign(w,f):
        return (-1)**bin(w&f).count("1")
    S=[f for f in I if all(sign(w,f)==1 for w in C)]
    assert len(S)*M==N
    classes={}
    mass={}
    q={t:0 for t in map(s,I)}
    for e in I:
        for f in I:
            # I, X, Y, Z have index 0, 1, 2, 3
            weight=prod(v[((e>>i)&1) ^ (3*((f>>i)&1))] for i,v in enumerate(p))
            mass[e,f]=weight
            key=e,min(f^b for b in S)
            classes[key]=classes.get(key,0)+weight
            q[s(e)]+=weight
    assert sum(q.values())==W
    assert len(classes)==N*M
    collision=sum(F(a*a,q[s(e)]*W) for (e,f),a in classes.items() if a)
    assert M*collision<=1
    if all(2*sum(a*a for a in v)==sum(v)**2 for v in p):
        x=[F(v[0]+v[3]-v[1]-v[2],sum(v))**2 for v in p]
        accum=0
        for w in C:
            T=sum(F(sum(mass[e,f]*sign(w,f) for f in I)**2,q[s(e)]*W) for e in I if q[s(e)])
            bound=sum(prod(a if (r>>i)&1 else 1-a for i,a in enumerate(x))/
                      sum(not (r&b) for b in C) for r in I if not (r&w))
            assert T<=bound
            accum+=T
        assert accum==M*collision
        if all(0<t<1 for t in x):
            coordinate=2**sum((1<<i) in C for i in range(n))==M
            assert coordinate==(M*collision==1)

a,b,c,d,e,f=(4,1,0,1),(0,4,1,1),(23,2,3,6),(1,1,0,0),(1,0,0,1),(1,1,1,1)
cases=0
for n in range(1,5):
    codes=spaces(n)
    print(n,len(codes))
    for C in codes:
        for pattern in ((a,),(b,),(c,),(d,),(e,),(f,),(a,b,c),(e,a,d,b),(f,c,e)):
            check(n,C,(pattern*n)[:n])
            cases+=1
print(cases)
```
