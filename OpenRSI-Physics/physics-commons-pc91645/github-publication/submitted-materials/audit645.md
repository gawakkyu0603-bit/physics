# Independent review of the support-function neighborhood theorem

I compared [PC-91645](https://github.com/OpenRSI-Foundation/physics-commons/issues/15976) and [the earlier fixed proof, §§1–3](https://github.com/gitchw/physics-commons-contributions/blob/794b5ead567bbb8de063417474c24adc87ad6d8a/pc91645/proof.md) with the following versions.

| File | SHA-256 |
|---|---|
| proof.md | FEC86FE0624E22D074449F23F512BD28E7FE57D2525F980076D46B4BA051A9AA |
| check.py | C7370C340877F473189845815394A102DB9A6428D704839BF70D711ECC035C80 |

**Verdict.** I found no defect in the stated $C^{3,1/2}$ neighborhood result. The existing paper proves a pair of orbits in a $C^5$ neighborhood, as well as quantified rough perturbations and generic results. The new assertion guarantees one orbit throughout the indicated Hölder neighborhood. It makes no general $C^2$ claim.

## Uniform estimates

At the circular support, changing the angle contributes no first variation to the low coefficients. The two translation parameters and three symmetric matrix entries give independent modes. Expressing those coefficients in the original angle avoids a differentiability assumption on translations in the full Hölder topology. After normalization the bounds use smallness relative to a constant function, for which the chain and Hölder product estimates apply. The low-mode estimate in (1) follows from splitting the difference sum for $f''$ at $1/|u|$. No assumption that the supremum occurs at a finite mode is necessary.

The physical gap is exactly $\pi-csR/q$ since $A'=cw^2$. Substitution into the signed area edge in the earlier proof gives the factor $1/q$ in the averaged expression. The slopes of the scalar arguments stay in a compact regular range for all admissible $q$, including $q=6$. Writing $\Delta=s/q$ gives $U^2=w^2-\Delta w(w'-o')$ and $R=w^2-\Delta ww'$ to first order, leaving $\Delta o'/w$ in the quotient. The derivative in the angular variable loses one order of Taylor regularity but still has a remainder bounded by $CM|\Delta|^{3/2}$ by the half-Hölder estimate on $f''$. A derivative in $s$ has the extra $1/q$. The $C^2$ bound can use either half-Hölder continuity of $f''$ or the uniform bound on $f'''$. The uniform $C^3$ bound requires no fourth derivative of the support.

In the transverse problem $Dy$ ranges over all mean-zero arrays. Testing on $q/2$ times a difference of two coordinate vectors yields the maximum-minus-minimum bound in the required dual norm. Hence no dimension loss occurs in inversion. Pairing the antiperiodic leading term between consecutive entries introduces errors bounded by $CMq^{-1/2}$ from the angular shift and $CM/q$ from the discrete test difference. This applies cyclically also for odd periods. The extra prefactor $1/q$ gives the claimed first transverse estimate. The mixed quadratic term in the Schur complement is bounded using the product of the two alternative $C^2$ bounds. The grid average removes the linear terms in $cR-1$ exactly. In the nonlinear products at most one factor can receive three derivatives, so a second small factor still has $C^{2,1/2}$ norm $O(M)$. This justifies the $O(\delta M)$ estimate in (6). The $2\pi/q$ period of the error and zero means of its derivatives give the required further powers of $q$ in (7).

## Two-zero functional and return map

On $\cos(k(\theta-b))$ the functional gives $-k\sin(ka)+\mu\cos(ka)$, which vanishes at $k=2$ for the stated $\mu$. It vanishes on the corresponding sine. The signs of the two fundamental contributions agree and the cosine series bounding the cross term has the stated sign since $\sin(2ka)=(-1)^k\sin(2kd)$. The positive mixture integrates absolutely, and $|2d|\le0.72$ indeed gives $\cos(3x),\cos(2x)\le\cos x$ in the geometric estimate. I verified the strict margin independently below.

At the selected simple critical point $W''\ne0$ is the Schur complement of an invertible transverse block. The angular reparametrization is a diffeomorphism, hence changes the stationary Hessian by congruence. The mixed derivative in the original angles is nonzero by the strict support inequalities in the earlier paper. Thus a unit multiplier would give a periodic Jacobi vector, excluded by Hessian invertibility. The signed winding forces least period $q$ because a smaller period would imply a common factor of $p,q$. The orientation used in the question gives the inverse orbit with the same unit-multiplier test.

## Diagnostics

The supplied script ran with **python -I -B check.py** and gave the squared-amplitude gap $14301653/5000000000$, 1,210 shift coefficient tests, 10,201 geometric tests and 9,998 winding tests. As a separate check I used the ordinary decreasing integral bound after 10,000 terms of each sum, avoiding the midpoint estimates. The following standard-library calculation gave upper bounds approximately $1.25882246,0.68876137,0.03834552,0.34148726$ and a positive rational lower margin greater than $0.0016508$ for the amplitude after the error term. It checks the numerical inequalities only.

~~~python
from fractions import Fraction as Q
from math import isqrt
def check(p):
    if not p: raise ValueError
def highroot(x,y=1):
    n=10**15
    a=isqrt(x*n*n//y)+1
    check((a*a)*y>x*n*n)
    return Q(a,n)
def series(start,step,p,count=10000):
    # p twice the exponent, use ordinary decreasing integral after last sample.
    last=start+step*(count-1)
    return (sum(highroot(1,j**p) for j in range(start,last+1,step))
        + 2*highroot(1,last**(p-2))/(step*(p-2)))
A,B,C,E=(series(*v) for v in [(3,1,3),(3,2,3),(3,1,7),(2,1,5)])
x=Q(9,25)
D=Q(1001,1000)
L=1-x*x/2
mu=4/(1-2*x*x)
eta=4*(1-x*x/6)-Q(1,2)
check(x-x**3/6>D*E+Q(1,10000))
a=D*D*A*B
b=D*D*A*(Q(2,5)*mu+C*mu**2)
check(L*L>a and L*L*2*eta>b)
check((a+b*x*x)<Q(9,4) and L*(1+eta*x*x)<Q(3,2))
margin=(L*L-a)/3-(1+mu*x)/10**4
check(margin>0)
print(*(float(v) for v in (A,B,C,E,margin)))
~~~
