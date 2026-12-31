# Independent review of the six-coordinate prime-square transfer

Reviewed square.md at SHA-256 `1C354000E4ADE92A32040F761972A773555216F42785C9C47C08E21797EFFA54` and the free-code input free.md at `D123B817BDC66A8ABD78F05AFB0A95820236740692A8A75F9216E7454B8A4326`.

**Verdict.** I found no gap in the transfer of six projection profiles from $\mathbb Z/p^2$ to pairs over an extension of an arbitrary prime field. Its entropy consequence is for one cyclic coordinate per label. It does not cover arbitrary multiplicities. The character restriction and expansion of field coordinates agree with the connectivity description of [Song and Cao](https://arxiv.org/abs/2610.18905v2).

## Checks of the argument

- In §1, two distinct incident lines have independent covectors modulo $p$, so their lifted cross product has nonzero reduction. A pair independent after reduction spans a direct summand. Consequently an earlier point with vanishing lifted three-column determinant lies on the lifted line already specified by that pair. The inductive placement preserves all earlier line incidences. The higher-rank passage through complementary minors and the Cramer argument work also for a subset spanning the whole module.
- The reduction in §2 counts the image in two steps. In the kernel of the first step a coefficient vector reduces to $W_S$. The lifted top image of the relation belongs to $pX_S$ by the direct summand just checked. Varying the lift gives every element of $pX_S$, leaving exactly the displayed quotient correction. The pair-column model has the same quotient. The transform on the orthogonal code is involutive. Its two residue ranks interchange with complements, leaving precisely the listed nonfree cases up to duality and zero corrections.
- In §3 a two-dimensional relation space can require at most a single marked kernel direction for a nonzero functional. Equalities of marked lines are recoverable by intersecting supports. In the large relation-space case quotienting by the new column recovers $N_L$ even if some of its columns vanish. With five labels in $L$ the last column is outside their span. With at most four labels the span has dimension at most one.
- In §4 a positive correction puts every nonzero tensor into the indicated union of two planes. Ranks of sublists inside either plane and containment of the intersection line are determined by the zero and coincidence data. These determine ranks of unions by the dimension formula. No-coordinate-vanishing of the relation space means each coordinate function is nonzero on some relation, not necessarily the same one. Finite avoidance over the extension then supplies a single relation with all entries nonzero. Rescaling the first directions leaves the corrections unchanged. Rank-one and invertible $T$ require exactly the indicated extra incidences.
- In §5 the possible prescribed slopes of a noncollinear triple are distinct. With four points and one marked direction, a horizontal pair and an oblique triple force the fourth height but exclude it from the oblique line. For two nonvertical triples on five points, distinct lines share one point and a new triple contains a pair on one of them. Repeated first coordinates determine vertical collinearities independently.
- In §6 the projection center with six distinct nonzero columns would lead to seven points. A positive correction then requires at least three points on one projected direction. At most two direction classes have multiple points, and when two do, at most one other point remains. This justifies restoring the center with no new coincidences. The list (5) controls all slopes at infinity in (6) by quotienting by the marked direction. The height choices on nonzero groups have disjoint indices. The second group supplies the strict size bound of five for each interpolation.
- For the free-code input, the determinant of three cross-product covectors on at most five indices factors into two earlier brackets because two pairs share a label. The least-valuation basis of normalized forms has integral transition coefficients, with at least one unit per form from the source valuations. This makes the target residue avoidance valid. The lattice-index formula uses a unit maximal minor and is invariant under the specified chart change. This covers the free case used in square.md.

## Independent finite test

For $p=2$ and $r\le2$ the zero-one lifts of $A$ already preserve the zero maximal minors. I directly enumerated all words of 240 seeded codes over $\mathbb Z/4$ and compared the sizes of all projections with binary matrix (2). This script printed `15360` under Python 3. It tests the presentation and the same-characteristic model. Cross-characteristic transfer is established by the argument above.

```python
from random import Random
from itertools import product
rnd = Random(576)
masks = range(64)

def rank(rows):
    pivots = {}
    for x in rows:
        while x:
            i = x.bit_length()-1
            if i not in pivots:
                pivots[i] = x
                break
            x ^= pivots[i]
    return len(pivots)

tested = 0
for r,m in ((1,4),(2,3),(2,4)):
    for _ in range(80):
        N = []
        while len(N)<m:
            x = rnd.randrange(64)
            if rank(N+[x])>len(N): N.append(x)
        A = N[:r]
        D = [rnd.randrange(64) for _ in A]
        W = set()
        for a in product(range(4), repeat=r):
            for b in product(range(2), repeat=m-r):
                lo = hi = 0
                for j in range(6):
                    val = sum(ai*(((x>>j)&1)+2*((y>>j)&1))
                              for ai,x,y in zip(a,A,D))
                    val += sum(bi*2*((x>>j)&1)
                               for bi,x in zip(b,N[r:]))
                    lo |= (val&1)<<j
                    hi |= ((val>>1)&1)<<j
                W.add(lo | (hi<<6))
        V = N+[y | (x<<6) for x,y in zip(A,D)]
        for S in masks:
            mask = S | (S<<6)
            assert len({w & mask for w in W}) == 2**rank([v & mask for v in V])
            tested += 1
print(tested)
```
