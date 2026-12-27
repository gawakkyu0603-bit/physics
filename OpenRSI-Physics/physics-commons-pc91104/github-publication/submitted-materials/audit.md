# Independent adversarial review of PC-91104

**Verdict, 27 December 2026.** I find the threshold reduction and the two certified enclosures valid. I found no blocking defect. For the density class in [issue 9725](https://github.com/OpenRSI-Foundation/physics-commons/issues/9725), the proof identifies a closed upper half-line with endpoint strictly between $0.62774388432182114186$ and $0.62774388432182114187$. It also gives a terminating procedure for finer bounds. In particular every allowed potential at $q=1$ passes. No uniqueness of the contact shape is needed.

I compared the stored question with the live text and read the two intake comments. The [pinned note of Zhang and Cui](https://github.com/DelicateNorman/vortex-core-threshold/blob/b2c36a782da2d19ad7b6497cf3bfefb8eca5ca48/proof.tex) supplies the original shape and scale reductions and a local binary test. I reviewed the candidate with its proposed conclusion visible. The independent numerical check below uses different special functions and a different second-derivative formula. It shares the Arb arithmetic library with the supplied checker.

## 1. Global reductions and possible loss of compactness

The scale derivative is strictly negative because $M$ is concave and strictly increasing for the original densities and $(x+y)/2<s$. It suffices to consider the binary comparison under $G\le0$. The change to $\max(x,b)=1$ is a scaling of squared radii, with the potential coefficient rescaled accordingly. It preserves the admissible class. Nonbinary physical shapes have two of $x,y,b$ below $s$ and one above. Thus the stated slopes of $k$ as a function of $\log t$ and its zero integral give the two changes $+,-,+$. Its primitive $K$ changes from positive to negative at an interior point of the negative segment.

I checked the four disk cases at $T=eb/4$. The only case needing a quantitative comparison uses $s^2/(xb)=1+(5-4r+r^2)y/b$ and $5-4r+r^2\ge4$. Concavity of $\log(1+4v)$ on $0\le v\le e/4$ gives the needed strict margin for $v>0$. In the case $x<T\le s$ the derivative of the proposed bound in $s$ at fixed $b$ is $2-2T/s\ge0$. The transition at $x=T$ occurs with $s\ge T$. This proves $K(T)<0$ and excludes uniform limiting disks whose support ends below one.

For the uniform spread estimate I rechecked the polynomial factorization on each side of $r=0$. On $[0,0.21]$ the factor $3-10r-21r^2+24r^3-8r^4$ is decreasing and its value at the right endpoint exceeds $0.18$. For $r>0.21$ the polynomial $B$ is already below $-0.02$. Together with the negative-$r$ factor these give the lower estimate on the positive quotient in Section 2. The integrated sign margin $8/900$ exceeds $36000(10^{-8}+10^{-8})$. The comparison with a nondecreasing slope factor uses the single sign change of $K$ in the correct direction. Thus profiles flat too far into the test interval cannot violate the inequality.

For concentration, $2\cdot3^6\cdot5!=174960$ leaves room for the contribution below $2Z$ in the bound $200000 Z^2$. A mass greater than $1/2$ below $1000 Z$ and $G\le0$ imply $b\le16000 Z$. In the small-$Z$ case $x=1$, $r>1/4$, $y\ge1/16$. The logarithmic tail is then less than $Z$. When $b<Z$ the bound $H(b)<1$ supplies a fixed margin. When $b\ge Z$ the geometric logarithm supplies at least $2Z$ of negative excess. Both cases are excluded.

The monotone subsequence argument consequently retains a strictly positive finite mass and has an integrable dominating function for the logarithmic terms. At finite limiting power, local convex compactness includes a possible hard cutoff and an initial flat part. At infinite power the pointwise power-ratio bound forces a uniform disk. The drop condition below one excludes an affine potential $H$ throughout $[y,1]$ in the limiting shape with $b=0$. The extension of universality to the enlarged finite-power class uses approximation of convex potentials and the original maximum inequality. This last observation matters at a binding constraint, where approximate profiles might approach from either side.

## 2. Binary contact and first variations

With $x+b-2s=-y$, $y=(s-b)^2/(4x)$ and $(x-s)/(s-b)=1-r/2$, the two expansions at $s$ give precisely the upper limit in (6). In this step $P_n'=M_n^{\rm unnormalized}/t$ and $P_n''=(f_n-P_n')/t$ are being bounded on $[t_0,1]$. A left limit $f(1-)$ is required when the support ends at one. For fixed $b=1$ and negative $r\uparrow0$, the same expansion uses only the left side of one and gives the coefficient exactly. This justifies treating binary contact by the measure with atoms at zero and one. A raw zero of the ordinary excess at $r=0$ carries no information.

At a threshold equality, varying the multiplier of $V$ works because the covariance between the nonincreasing $h_b$ and the nondecreasing potential is strictly negative at $G=0$. There are points of positive density beyond the initial plateau and arbitrarily close to zero. After the slope correction the feasible one-sided addition of $\epsilon u$ gives $\int u\,d\mu\ge0$. Only this linear addition is needed. Potential values diverging at a support edge cause no derivative atom since $P e^{-P}\to0$. I recommended avoiding an unnecessary generalization of this derivative to arbitrarily fast growing convex additions.

The sign argument is restrictive enough. Before $\min(y,b)$ the derivative of $k-\lambda h_b$ in $\log t$ is $\lambda-1$. It is nondecreasing from there to $s$ and nonnegative in value beyond $s$. In the binary case the initial atom is positive, the density up to one is nondecreasing and the terminal contribution is nonnegative. A single change is impossible since $\mu$ annihilates both $1$ and $P$ and sees a region of strict increase. In the ordinary case possible coincidence of the two logarithmic functions on the initial segment would require $xy/s^2=1/4$, excluded by $0<b/s\le3/2$. Thus both changes must occur.

For the hinge integral $A(w)$ the first positive region uses $\int u\,d\mu\ge0$ and the last uses its defining tail integral. The intervening interval has nonpositive distributional second derivative. Even if both ends of that interval are the endpoint atoms with zero hinge values there, the negative middle mass prevents an identically zero function. Concavity then gives strict positivity throughout the open interval. The nonnegative curvature representation of $V$ and $\int P\,d\mu=0$ force affinity up to the last support point of $|\mu|$.

At a finite cutoff inside the final positive part, extending that affine function increases the constrained objective to first order. At a binary cutoff of one the existing left-limit atom is retained under extension. If the slope must vary to maintain $G=0$, its first-order effect is exactly canceled in the Lagrangian by (7). For $\lambda=0$ and support reaching one, the measure annihilates $1$ and $u$. Subtracting the secant of $e^{\alpha u}$ between the sign changes gives strictly positive integral, contrary to $\int d\nu=0$. These arguments force $\lambda>0$, no cutoff, and a purely linear potential in the powered variable. They apply at the threshold contact. They need no assertion that a stretched exponential optimizes every individual test at every power.

## 3. Strict crossing and accuracy

The shape-fixed test at the calibrated exponential has derivative of strict sign at each zero. The secant of $e^{au}$ has positive slope. Since $f_q\,d\nu$ annihilates $1$ and $e^{au}$ and has signs $+,-,+$, its first moment in $u$ is strictly negative. The denominator $\int u h_1 f_q$ is also negative. The positive multiplier in Section 4 therefore eliminates the derivative of the calibration parameter. The remaining term is $-(a/q)\int u\log u\,d\mu$, strictly negative by the same secant argument for a strictly convex function. This works with either endpoint atom. A fixed shape can consequently cross at most once. A binary contact with positive diagnostic below the threshold gives ordinary violations nearby.

For refinement one cannot count on a strict sign at the exact threshold. Of the two trisection points at least one differs from it. A strict violation persists on an open interval and breadth-first splitting reaches a positive center. On the passing side strict binary concavity resolves a neighborhood of zero, while compactness away from it and Taylor estimates yield a finite negative cover. Increasing the power-series order, working precision and cell budget makes each finite collection of strict tests succeed eventually. The scale search can use interior quarter points when the midpoint is indeterminate. Each classification decreases the remaining bracket by at least a third.

## 4. Interval runtime and infinite tail

I ran `check.py` under Python 3.14.11 with `python-flint` 0.9.0. At the stated 224-bit precision the lower endpoint gave unnormalised excess $1.479777297977349456203\times10^{-25}$ to the digits shown, and the upper endpoint gave tail constant $1.67524495064905\ldots$. The compact proof closed with two cells adjoining zero and 254 other cells, maximum depth 34.

The input decimals are exact fractions. The two series used by the checker follow by integrating each term in the exponential series against the uniform or logarithmic weight. For $0\le w<16$ the integrated remainder in each normalized series is bounded by $16^{131}/131!$ by Taylor's integral remainder. The scale bracket uses strict signs. Endpoints of the shape cells are rational, and $D,x,y,s$ are each monotone on the respective half-intervals, with the direction of $y$ reversed on the negative half. Hence hulls of the endpoint values of the density and its running average cover the cell. The apparent quotient at $y=0$ in $(y')^2/y$ is removable. In fact $y\sim r^2$ and $f(y)-m(y)=O(y^q)$, so the product tends to zero. At the calibrated binary contact $E''(0)=2B_0$. Testing $E''<0$ on both adjacent cells is sufficient.

For $1/4\le r<2-\sqrt3$, $x>s$ implies $T(x)-2T(s)\le0$. Then $\log_+v\le v^2/(2e)$ and $s/y\le9$ yield
$$
\frac{E(r)}{Z_q}\le\frac1s\left[-2+\frac{9\mu_2}{2e\,y}\right].
$$
Here $y\ge1$, so a strict upper bound below two for the constant suffices without any limiting grid argument. The optional `refine.py` returned a uniform tail bound below $1.732$ over the initial bracket. I reproduced the two rational endpoints printed for tolerance $10^{-25}$. Their difference is exactly $1/10640821536254882812500000$.

## 5. Independent ball calculation

I used 320 bits, 190 scale bisections starting at $[2,3]$, and hypergeometric evaluation instead of the checker's Horner series. With $d=1/q$ and $w=ax^q$, the unnormalised potential and its derivative are
$$
P(x)=x\,{}_2F_2(d,d\,;\,d+1,d+1\,;\,-w),\qquad
P'(x)=d\,w^{-d}\gamma(d,w).
$$
The first follows by expanding the logarithmic integral and the second by substitution in the mass integral. For the second derivative enclosure I treated all three arguments as $t=(u+vr)^2/D$ and evaluated $(t')^2/t$ and $t''$ with this common parametrization.

The original upper power closed in 286 cells and the refined upper power in 306. At the same negative rational witness, the refined lower endpoint still gives a positive excess of approximately $1.98551925872717\times10^{-30}$. The following reproduces both independent checks with assertions enabled.

```python
from flint import arb as B, ctx
from fractions import Fraction as F
from functools import lru_cache
ctx.prec = 320

def b(r):
    return B(r.numerator)/r.denominator

def test(q, upper):
    q = b(F(q))
    d = 1/q
    def residual(a):
        return (-a).hypgeom([d,d],[1+d,1+d])*a**d - B(4).log()*(d+1).gamma()
    lo, hi = B(2), B(3)
    assert residual(lo)<0<residual(hi)
    for _ in range(190):
        mid=(lo+hi)/2
        test=residual(mid)
        if test>0:
            hi=mid
        else:
            assert test<0
            lo=mid
    a=lo.union(hi)
    @lru_cache(None)
    def vals(x):
        if x==0:
            return B(0),B(1),B(1)
        x=b(x)
        w=a*x**q
        P=x*(-w).hypgeom([d,d],[d+1,d+1])
        m=d*w.gamma_lower(d)/(w**d)
        return P,m,(-w).exp()
    def shape(t):
        D=1-4*t+t*t
        return [1/D,t*t/D,(1-t)**2/D]
    def value(t):
        X,Y,S=map(vals,shape(t))
        r=b(t)
        D=1-4*r+r*r
        return (X[0]+Y[0]-2*S[0]+vals(F(1))[0],
                ((4-2*r)*X[1]+2*r*(1-2*r)*Y[1]-4*(1-r*r)*S[1])/(D*D))
    w=value(F("-0.00391498892010296128"))[0]
    print("witness excess",w)
    if not upper:
        assert w>0
        return
    assert w<0
    _,m,f=vals(F(1))
    print("binary coefficient",1+4*f-5*m)
    assert 1+4*f-5*m<0
    assert 9*(3*d).gamma()/(2*B(1).exp()*d.gamma()*a**(2*d))<2
    stack=[(F(-1),F(0)),(F(0),F(1,4))]
    n=0
    while stack:
        l,h=stack.pop()
        assert h-l>F(1,10**20) and l*h>=0
        r=b(l).union(b(h))
        D=b(1-4*l+l*l).union(b(1-4*h+h*h))
        X=1/D
        Dp=2*r-4
        # x,y,s are respectively (u+v*r)^2/D.
        second=B(0)
        for j,(u,v,c) in enumerate(((1,0,1),(0,1,1),(1,-1,-2))):
            R=u+v*r
            t=R*R*X
            ratio=X*(2*v-R*Dp*X)**2
            tpp=2*X*(v*v-2*v*R*Dp*X-t+t*Dp*Dp*X)
            left,right=vals(shape(l)[j]),vals(shape(h)[j])
            p=left[1].union(right[1])
            f=left[2].union(right[2])
            second+=c*(p*tpp+(f-p)*ratio)
        mid=(l+h)/2
        if l*h==0:
            good=second<0
        else:
            P,Q=value(mid)
            e=b((h-l)/2)
            good=P+e*abs(Q)+e*e*abs(second)/2<0
        if good:
            n+=1
        else:
            stack.extend(((l,mid),(mid,h)))
    print("upper leaves",n)

test("0.62774388432182114186",False)
test("0.62774388432182114187",True)
test("218880758367647442136704614647/348678440100000000000000000000",False)
test("14592050557843162809113643161/23245229340000000000000000000",True)
```

## Response

The proof restricts its perturbation to the linear addition, discusses strict concavity in the presence of two endpoint atoms, and includes the refinement algorithm. The original proof.md is supplied as solution.md.
