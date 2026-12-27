# Independent review of the PC-90991 upper certificate

2026-12-27 UTC. Scope of the mathematical review and code comparison, identified by SHA-256.

| File | SHA-256 |
|---|---|
| upper.md | 2E5B71B621A9AFC5B825AC19BDAD828D9C16D6BD21542A69A3C542D75DED1A16 |
| check.py | 87E4C0C9A9EC669BC9D72A236B3D998E466C0AABD9F8E3B3829822DB7332C0AF |
| coeffs.txt | 933C2ACBC526049746B2033AFC5D0936CD8CA3272297755ADB6DC8922A4362E4 |
| pc90991/solution.md | 6BE6EC6C36B7CE2FFA538AAF80640839FF5EB84D6282E575F6C3E9C3E350A297 |

I found no required correction in §§1–3 or in the implementation of their certificate. This review uses equation (2) and the finite-profile approximation from [the solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/9739). I checked individual components of the computation independently. The complete 110-panel run is a separate check. The optimization experiments in §4 play no role in the certificate.

## Upper inequality and equality

* The normalized reflected mean gives $E(gW)=L/(2\sqrt\pi)$ since $i e^{-i\pi/4}=e^{i\pi/4}$. At $g=1$ there are no negative Fourier coefficients in the inner exponential, so $v=0$, $P=0$ and the linear term is one in this normalization. This also permits squaring the nonnegative supremum.
* Writing $r=(1-t)/(1+t)$ gives $\phi_t=q\sqrt{1-r^2}/(1-rq)$. Summing the geometric products produces exactly $M_{ij}$. Real tests give $A^2$ in the Hankel term and $|A|^2$ in the norm term. Integrating the Gaussian against $2/\sqrt\pi$ gives the listed reciprocal square roots on the indicated branch. Choosing the conjugate phase of $D$ maximizes $E(gD)$ including the reflection condition. The phase can be zero on the zero set.
* On each bounded $y$ interval the measurable best of a finite list of rational tests is simple. With zero included the tested integrands increase pointwise and are nonnegative when both lists and intervals increase. This handles a possibly infinite penalty. Joint approximation in the two stated norms controls the linear term by $\|\Delta A\|_{L^1}$ and the quadratic term by $2\|\Delta A\|_{L^2}(\|A\|_{L^2}+\|A+\Delta A\|_{L^2})$. The bounds are uniform in $g$. Multiplying a compactly supported continuous $f$ by $e^{y^2}$ gives a continuous function of $e^{-y^2}$ through zero. Thus the positive integer Gaussian spans suffice. An angular orthogonal complement would give an analytic power series vanishing on $(-1,1)$, so it is zero.
* The reflected ball is weak-star closed in the complex unit ball viewed over the reals. In particular reflection-conjugation is weak-star continuous. For each trial the linear functional is continuous because $W$ is integrable and the remaining terms are bounded. The finite cover produces a compact convex image disjoint from the stated closed orthant. A separating linear functional bounded below on that orthant has nonnegative coordinates and can be normalized. Convex combinations of trials stay in the class, merging scales as necessary. Convexity of the cost for each $g$ then gives the desired single witness, with no assumption of a saddle point.
* For lower enumeration, §6 of the solution first enforces a strict margin. Its Fourier truncation of $H_1/\sin^2\phi$ gives $2iH_1/\sin\phi$ as a finite Laurent polynomial with real coefficients by reflection. Shape constraints on the approximation are unnecessary once the variational formula is available. At fixed degree the margin supplies a uniform inverse bound and coefficient extraction at zero gives a common polynomial times Gaussian majorant under small coefficient changes. For profiles with no negative powers the penalty is simply zero. Upper tests vary continuously under rational perturbation by the same two norm estimates. Interval subdivision for a strict norm margin can be included in the dovetail even if individual tests at a boundary never certify. The resulting termination statement is qualitative.

## Quadrature and code

Under $x=e^r$ the factor $du=x\,dr/(1+x^2)$ gives precisely the two factors in $w|Z|$. On the real line the ratio in $\phi_t$ is bounded by the stated maximum. On the disk the angular bisector estimate uses $\cos(\pi/4+1/2)>0.2815$ and $\cos(1)>0.54$. In particular $s+ie^z$ stays in the upper half-plane for real $s\ge0$, and $Z^\#$ is analytic by reflection. The disk bounds imply
$$
 |F|\le10^6+10(1+16\cdot512+32\cdot512^2)^2<7.06\cdot10^{14}.
$$
The Legendre recurrence at $|2(z-m)|\le2$ permits the geometric bound $5^j$ by induction. The prefix rule therefore excludes a disk zero and gives real positivity. For the accepted prefix the exact Gauss samples define an exact polynomial enclosed by the ball operations. Dependence of that polynomial on the quadrature nodes introduces no additional error. The pointwise inequality follows by squaring $h_0-|Z|$ on the real panel. The Cauchy remainder for terms of degree at least 96 is bounded by twice the first geometric majorant term. The Gauss sum and integral each cost this remainder, giving $110\cdot4\cdot10^{15}/2^{96}$ in total. The discarded weights integrate to the specified exponential bounds. Both error terms are added before multiplication by $2/\pi$.

I compared the matrix order, doubled off-diagonal pairs, fractional powers and scale list with check.py. The code uses $s_j=t_j$ and stores the square roots in the local variable t. The choice of the maximum for the coefficient test compares exactly unit factors at index zero and widely separated intervals elsewhere. The midpoint shift, half weights and Legendre arguments are consistent with a unit panel. The rational threshold matches $1.535433104$.

I ran the following 160-bit component checks from the dual directory with python-flint 0.9.0. The cost was $0.0905136336926528830743772\ldots$ and $S=417.94247978013010767\ldots$. All 96 Gauss moment checks passed. A full two-index matrix expression in $q$ agreed with the triangular scaled evaluator at $r=-80,-10,0,5,30$.

```python
from flint import arb as R, acb as Z, ctx, arb_mat as Mat, acb_mat as Cmat
import check
ctx.prec=160
nodes=check.quadrature_data()
for k in range(96):
    est=sum(w*(2*v)**k for v,w,p in nodes)
    assert (est-(R(1)/(k+1) if k%2==0 else 0)).contains(0)
assert all(w>0 and abs(u)<R(1)/2 for u,w,p in nodes)
print("moments 0..95 passed")
s,t,B,cost=check.trial()
n=len(s)
S=sum(max(y,1/y)*sum(abs(B[i,j]) for j in range(n)) for i,y in enumerate(t))
print('S',S)
print('F majorant',10**6+10*(1+16*S+32*S*S)**2)
pairs=[(i,j,s[i]+s[j]) for i in range(n) for j in range(i+1)]
W=Z(1,-1)/R(2).sqrt()
r=[(1-y)/(1+y) for y in s]; D=[(1-z*z).sqrt() for z in r]
G=Cmat([[u*v/(1-x*y) for u,x in zip(D,r)] for v,y in zip(D,r)])
H=Cmat([[1/(x+y).sqrt() for y in s] for x in s])
T1=(B.transpose()*G*B*H)
v=sum(T1[j,j] for j in range(n))
assert (v-cost).contains(0)
for m in (-80,-10,0,5,30):
    u,w=check.evaluate(R(m),(s,t,B,cost,pairs,W))
    x=R(m).exp()
    T=Z(0,x)
    q=(1-T)/(1+T)
    b=Cmat(1,n,[z*q/(1-y*q) for z,y in zip(D,r)])*B
    col=Cmat(n,1,[(T+v).rsqrt() for v in s])
    Q=Cmat([[(T+v+y).rsqrt() for v in s] for y in s])
    A=((1+q)/(1-q)).sqrt()+(b*(Q*b.transpose()-2*col))[0,0]
    assert (u-x.sqrt()*abs(A)).contains(0)
    print(m, u.str(16))
```
