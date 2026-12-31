# PC-91595 independent review

I checked [proof.md](proof.md), SHA-256 `4E7720494729F5C50CC263B68A1344F8F999FF6D873CC1593BDD4BF4C38D396B`. I found no gap in the exclusion of all $q\ge4$ or the attainment of $q=3$. The opening claim explicitly refers to equal measured velocities with nonzero signed scales. The argument covers free baselines, any phases of the two orbits, both sample orders and all eccentricities strictly below one.

## Sources and scope

I compared the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15785) and [Zhang and Cui's fixed proof](https://github.com/DelicateNorman/kepler-timing-duration-aliases/blob/f4eed690f2417f08f772327aa619070a41ceb3b2/proof.md). The three-phase construction and infinitesimal alternation are in their §§2 and 4. Their §5 supplies the common-order reduction for the denominators considered there. The fixed note leaves counts four and five open. The step beyond that argument is a global parametrization of the four-position fiber, which allows tangent alternation to be integrated. A repository search for the problem identifier returned only the proposal at the time of review.

## Normalization and local geometry

Subtracting $\phi$ from the anomaly rotates the eccentricity vector and gives the displayed $L$ of length $A$. The derivative of the new position function is taken with respect to phase in radians. The calibration dividing physical velocity by $2\pi$ therefore gives precisely the factor $r$. The original amplitude is positive, so $L=0$ cannot occur.

The diagonal intersection produces a unique normalized relation even for antipodal points. No three distinct circle points lie on a line. For a variation annihilating the weight differential, each compensating affine projection is unique by rank three. The map from projections to the vanishing degree-two polynomials has a nontrivial kernel by dimension. At its nonzero kernel vector the two extrema force $\dot B=0$ and $\dot L=\lambda JL$. The sign in division by $L\cdot Jp$ follows from $JL\cdot p=-L\cdot Jp$. The remaining constant coefficient forces $\lambda=0$. This verifies invertibility also at the center of the parameter disk.

## Boundary and global geometry

The anomaly lift at eccentricity one stays strictly increasing, so at most one of the four $D_j$ vanishes at a time. In a chart using that anomaly as coordinate, the other anomalies have derivative zero at the exceptional point. The actual tangent maps under $T$ to $-w_jJp_j\ne0$. Formula (4) is its positive multiple, preserving orientation, and extends continuously from the interior circles. Although $T$ varies along the boundary, both $w'$ and $w''$ are evaluated under the same pointwise linear map. No derivative of $T$ is needed in comparing their determinant to that of the fixed plane.

I expanded (5) independently. Inserting $H_2=(S^2+Q)/2$, $H_3=(S^3+3SQ+2T_3)/6$ and $24H_4=S^4+6S^2Q+3Q^2+8ST_3+6R_4$ gives the displayed determinant. The quartic numerator is bounded below by $(6-3\cdot2^{2/3})R_4\ge0$. Thus regular arcs turn strictly in one direction. The scaled tangent has degree of absolute value one by homotopy to the central derivative. The exceptional charts preclude a cusp or a reversal. The direction consequently traverses precisely one circle, making every boundary parameter a unique maximizer for some linear functional. This identifies the boundary with that of the convex hull without assuming its simplicity in advance.

Every interior image is strictly inside this hull by the maximum argument and openness. Compactness of the closed disk implies properness relative to the hull interior. The proper local diffeomorphism is surjective by connectedness and has one sheet by simple connectivity. A feasible position vector cannot be constant. Its affine relation cuts a line, and the closed segment between any two feasible points remains in the open convex image. The interpolated projections never vanish, so the argument needs no uniform eccentricity cutoff.

## Integrated alternation and order

Four distinct zeros of a nonzero trigonometric polynomial of degree two exhaust the multiplicity budget. Their simple derivative signs vary continuously along the segment and must stay fixed. The partial derivative of the phase derivative at a sample is $P'(u_j)/D_j^2$, giving strict alternation after integration. A measured-velocity equality would give differences affine in one velocity, whose positive denominator reduces a sign-change test to degree one. Each derivative value occurs at most twice. This also excludes a residual ambiguity of scale or offset when the positions coincide identically.

For $q=5$ the first threshold block attaining at least two samples has size two or three even in the presence of ties. For all $q\ge5$ the overlap rule forces step $\pm1$, and for $q=4$ these are already the only units. Reflection changes the sign of the velocity factor. For irrational advances the dense sample sets have the same compact curve closure. At the center of the position range the two reciprocal velocity offsets differ in absolute value by $2/(rA)$, fixing $r$. Pair injectivity within a model precludes comparing rational with irrational advances. The three-phase construction satisfies $r>1$ and has a strictly decreasing positive $f(e)$, hence an exact eccentricity adjustment by continuity at sufficiently large integer part.

## Independent curvature check

The following Python 3 calculation uses direct implicit differentiation of the two-by-two diagonal-intersection equations. In coordinates $(w_0,w_1)$ the two remaining weights are $1-w_0,-1-w_1$. The columns of the matrix are $p_0-p_2,p_1-p_3$ and the right side is $p_3-p_2$. This avoids differentiating the Lagrange products. I ran it with assertions enabled. All 715 strictly increasing integer quadruples in the indicated range passed exactly. The test includes zero cotangents. The exceptional infinite-cotangent charts are handled analytically above.

```python
from itertools import combinations
from fractions import Fraction as F
from math import prod

def sub(x,y):
    return x[0]-y[0], x[1]-y[1]
def det(x,y):
    return x[0]*y[1]-x[1]*y[0]
def data(p):
    return sub(p[0],p[2]), sub(p[1],p[3]), sub(p[3],p[2])
def apply(M,x):
    return tuple(M[0][j]*x[0]+M[1][j]*x[1] for j in (0,1))
def solve(M,y):
    return det(y,M[1])/det(*M[:2]), det(M[0],y)/det(*M[:2])

n=0
for z in combinations(map(F,range(-6,7)),4):
    M=data([((x*x-1)/(1+x*x), 2*x/(1+x*x)) for x in z])
    D=data([(-x,(x*x-1)/2) for x in z])
    E=data([((1+x*x)**2/4,-x*(1+x*x)**2/4) for x in z])
    w=solve(M,M[2])
    assert 0<w[0]<1 and -1<w[1]<0
    a=sub(D[2],apply(D,w))
    v=solve(M,a)
    b=sub(E[2],apply(E,w))
    b=sub(b,apply(D,v))
    b=sub(b,apply(D,v))
    sigma=w[0]*prod(z[0]-x for x in z[1:])/(1+z[0]**2)
    S,Q,T,R=(sum(x**k for x in z) for k in range(1,5))
    f=1+Q/2+(18*R+S**4-3*Q**2-4*S*T)/24
    assert 4*det(a,b)/sigma**2==f>0
    n+=1
print(n,"rational curvature tests passed")
```
