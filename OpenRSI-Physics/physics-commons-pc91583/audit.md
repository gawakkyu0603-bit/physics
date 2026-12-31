# Independent audit of PC-91583

## Scope and sources

I checked [proposal 15755](https://github.com/OpenRSI-Foundation/physics-commons/issues/15755), the December 31 Physics Commons entry PC-91583, and [Mamon, version 5, Appendix J, pp. 45–46](https://arxiv.org/pdf/2506.07995v5#page=45). The target concerns a ket, including global phase. The different witness of Eq. (J20) has distinct positive diagonal coefficients. Its existence and the generic orbit result alone leave the specific state in Eq. (J29) undecided. A search of the Commons issues on December 31 for PC-91583 and PC-091583 found the proposal and no competing solution under these identifiers. Search coverage is limited.

**Verdict.** I found no gap in [the proof](proof.md), including its separate extension to states with higher occupied sectors. The original Gaussian question follows already from Sections 1 and 2.

## Checks of the argument

* In reversed mode labels, the group of words with largest occupied label $k$ follows precisely $k(k+1)/2$ words. A single photon in mode $k$ starts this group. Adding another photon at $i$, for $1\le i\le k$, increases its index by $i$. Write $z=\exp(2\pi i/J)$. Removing the vacuum phase and multiplying by $z^{-j}$ per photon in mode $j$ therefore gives $v_k=z^{k(k-1)/2}$ in the entire group. At $k=i=m$ the original index is $J$. The transformation preserves the class of generators by unitary conjugation.
* With a factor $1/2$ in the symmetric quadratic form, the two orders of a distinct pair supply a single off-diagonal coefficient. Two creations in one mode give $\sqrt2$ times its normalized double state, so the diagonal entry must be $\sqrt2\,v_k$. There is no projection of the dynamics onto the two-photon subspace. The top two degree equations eliminate the pair and single creation terms successively because multiplication by the nonzero quadratic polynomial is injective. Their adjoints disappear as well. The vacuum then forces $c=0$.
* I independently obtained the same strict inequality using $V_{ij}=v_{\max(i,j)}$, $D=\operatorname{diag}(v)$ and $M=V+dD$ with $d=\sqrt2-1$. Entry by entry,

$$
 M^\dagger M-d^2 I
 = V^\dagger V+d(\mathbf1\mathbf1^\dagger+\bar v v^{\mathsf T}).
$$

Subtracting each next row from the preceding one in $V$, working from top to bottom, yields a lower triangular matrix with diagonal $v_i-v_{i+1}$ for $i<m$ and $v_m$ at the end. All entries on this diagonal are nonzero since $v_{i+1}/v_i=z^i$ and $1\le i<m<J$. Thus the displayed matrix is positive definite, including when $m=1$. The correction has rank at most two and need only be semidefinite.

* If $A$ kills the earlier coordinate vectors and $v$, the $k$th column of $AM+M\bar A=0$ gives $M\overline{Ae_k}=-d v_k Ae_k$. Both vectors $Ae_k$ and $\overline{Ae_k}$ have the same norm. The strict bound above forces $Ae_k=0$, starting with the empty hypothesis on earlier columns. The transpose in the quadratic action becomes complex conjugation here by Hermiticity.
* Equation (J29) uses this same state for every cutoff $N\ge2$. The three smaller Lie algebras restrict the Gaussian one, as stated after Eq. (J14). For $N=1$ a passive change of basis aligns the nonzero one-photon component with one mode, leaving nonzero vacuum amplitude, exactly the case of Eqs. (J16)–(J19). The vacuum case is Eq. (J15). These checks give the dimension in Eq. (J12) by the real rank formula in [Theorem 1, Eq. (11)](https://arxiv.org/pdf/2506.07995#page=3).

* For Section 4, removing one photon from the largest occupied mode preserves order within each block and leaves the whole simplex of degree at most $L-1$ on the available labels. Thus the second index increment counts the occupations on $i-1$ lower labels at cutoff $L-1$, including the vacuum. This holds for $i=k$ as well. Pascal's identity gives the consecutive phase increment $\binom{k+L-2}{L-1}$. It is positive and smaller than $J$. The degree reduction above only needs the highest nonzero homogeneous component, so intermediate degrees cannot invalidate the argument.

## Independent exact calculation in the original basis

I formed columns by applying the normalized Fock ladder operators directly, in the given lexicographic order. This calculation uses neither the mode phases in the proof nor its singular value bound. The omitted common positive factor is $J^{-1/2}$. The columns for diagonal pair terms use twice the unit coefficient in $B$ to clear the factor $1/2$. Positive operation indices denote creation, negative ones annihilation, applied in the listed order.

For a complex matrix $X$ of these columns, stacking $X$ over $\bar X$ gives the same complex rank as stacking its real and imaginary parts, by an invertible row transformation. The latter rank also equals the real rank. Write $\zeta_D=\exp(2\pi i/D)$ with $D=360360$. All entries after removing the common normalization lie in $\mathbb Z[\zeta_D]$. The roots $\zeta_8$ and $\zeta_{12}$ plus their respective inverses give $\sqrt2$ and $\sqrt3$. Under the single reduction $\zeta_D\mapsto w$, the two blocks are obtained by evaluating the formulas for $X$ at $w$ and $w^{-1}$ respectively. Since $w$ has order exactly $D$ and the characteristic is coprime to $D$, it is a root of the $D$th cyclotomic polynomial. A nonzero maximal minor after this evaluation certifies a nonzero minor before reduction.

For $m=1,\ldots,12$ the ranks were $6,15,28,45,66,91,120,153,190,231,276,325$. They equal $2m^2+3m+1$ throughout. I also enumerated all words at $1\le m\le8$, $2\le L\le8$ and checked the index and phase of every one- and two-photon word in the 56 lists. The general argument supplies the all-mode conclusion.

Run the following with Python 3.9 or later with assertions enabled.

```python
from math import isqrt

p, D, w = 4324321, 360360, 4039866
assert all(p % a for a in range(2, isqrt(p)+1))
assert D == 2**3 * 3**2 * 5 * 7 * 11 * 13
assert pow(w,D,p) == 1
assert all(pow(w,D//q,p) != 1 for q in (2,3,5,7,11,13))

def words(m,n):
    if m == 0:
        yield ()
        return
    for k in range(n+1):
        for tail in words(m-1,n-k):
            yield (k,) + tail

def generators(m,I):
    yield [(1,())]
    for i in range(1,m+1):
        yield [(1,(-i,i))]
        for j in range(1,i):
            for a in (1,I):
                yield [(a,(-i,j)),(pow(a,-1,p),(-j,i))]
        for a in (1,I):
            yield [(a,(i,)),(pow(a,-1,p),(-i,))]
            for j in range(1,i+1):
                yield [(a,(i,j)),(pow(a,-1,p),(-j,-i))]

def check(m):
    inputs = list(words(m,2))
    J = len(inputs)
    assert J == (m+1)*(m+2)//2 and D%J == 0
    columns = [dict() for _ in range(2*m*m+3*m+1)]
    for s in (1,-1):
        def root(n):
            return pow(w,s*(D//n),p)
        def twice_cos(n):
            return (root(n)+pow(root(n),-1,p))%p
        sq = [0,1,twice_cos(8),twice_cos(12),2]
        assert all(x*x%p == k for k,x in enumerate(sq))
        basis = list(generators(m,root(4)))
        assert len(columns) == len(basis)
        for col,terms in zip(columns,basis):
            for t,occ in enumerate(inputs,1):
                for coef,ops in terms:
                    a = coef*pow(root(J),t,p)%p
                    out = list(occ)
                    for op in ops:
                        k = abs(op)-1
                        a = a*sq[out[k]+int(op>0)]%p
                        if not a:
                            break
                        out[k] += 1 if op>0 else -1
                    if a:
                        key = (s,tuple(out))
                        col[key] = (col.get(key,0)+a)%p
    pivots = {}
    for x in columns:
        while x:
            key = min(x)
            if not x[key]:
                del x[key]
            elif key not in pivots:
                r = pow(x[key],-1,p)
                pivots[key] = {k:a*r%p for k,a in x.items() if a}
                break
            else:
                r = x[key]
                for k,a in pivots[key].items():
                    x[k] = (x.get(k,0)-a*r)%p
    assert len(pivots) == len(columns)
    return len(pivots)

print([check(m) for m in range(1,13)])

from math import comb

for L in range(2,9):
    for m in range(1,9):
        rows = list(words(m,L))
        assert len(rows) == comb(m+L,L)
        for rank,n in enumerate(rows):
            if not 1 <= sum(n) <= 2:
                continue
            labels = sorted(k for k,h in enumerate(reversed(n),1) for _ in range(h))
            k = labels[-1]
            r = comb(k+L-1,L)
            if len(labels)==2:
                r += comb(labels[0]+L-2,L-1)
            assert rank == r
            assert rank-sum(comb(i+L-2,L-1) for i in labels) == comb(k+L-2,L)
print("56 lexicographic checks passed")
```
