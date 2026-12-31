# Independent review of the Plummer aperture bounds

I compared these files to [PC-91555](https://github.com/OpenRSI-Foundation/physics-commons/issues/15697), the [construction](https://github.com/DelicateNorman/plummer-aperture-deficit/blob/f89c57ff9d7442dea938bf8424e23a7caa1ad141/proof.md) and the [necessary bound](https://github.com/DelicateNorman/plummer-aperture-deficit/blob/f89c57ff9d7442dea938bf8424e23a7caa1ad141/lower.md) of Zhang and Cui. File identifiers are SHA-256.

| File | Digest |
|---|---|
| upper.md | FBDF057DEFC1B64A9154A4F312B6E54C049D574DB8B779228EFBBC27BAEF2BC5 |
| lower.md | 697C0CD41BA2506986B5A45FA6A6177161AAB2186679F2E30B98A1454397EEEB |
| check.py | BB2A4201493E1A2E2EED19C4FCEE64AE93C9D5B22D58DC040A3EB3D60730CF49 |

**Finding.** The two improvements are supported. I found no gap in the stated bounds. The exact expressions bound the infimum from below and above. The displayed decimals are approximate. A positive gap remains, so these results alone do not determine the sharp coefficient or give certified convergence to it.

## Construction

The two radial signs and azimuthal integration give $d^3v=2\pi\,dE\,dj/(r^2\sqrt V)$, with $V=2(x-E)-j/r^2$. With $h=8\pi^2 f$ the density in the manuscript is thus $4\pi$ times the volume density. The tangential moment is the same integral weighted by $j$. For the isotropic operators, interchanging the two integrations gives the kernel $2\mathrm B(1/2,3/2)(x-u)/\pi=x-u$. The subtraction at escape therefore only requires zero initial value and first derivative.

For $Q=E-j$, tangential rescaling multiplies density by $(1+2r^2)^{-1}$. The geometric series at $u$ have ratios in modulus bounded by $\lambda<1$ on the relevant domain. Their product with the power $3/2$ from a step produces the inverse coefficients $(5/2)_j/j!$ as claimed. In $\partial_u T_u(E)$ the negative term dominates by $(1+\lambda E)/(1-\lambda E)\ge(1+\lambda u)/(1-\lambda u)$. The step comparison below independently checks the positive reserve. The background slope integral is the weighted integral of $c_5\rho/8$ with the stated limit.

For the compact correction, $W'$ has magnitude at most $D$ and becomes a polynomial in $v^2$ at zero because $P'$ vanishes near the origin. The support of $l$ is compact where the slope margin is strict. Uniform convergence of $g'(E-j)$ to $g'(E)$ for $j=O(\delta)$ preserves that margin. Monotonicity and eventual zero give nonnegativity of the sum of these two angular terms, even on inaccessible orbits. The weak component vanishes uniformly as $E\downarrow0$ because $\alpha-1>0$.

In the outer expansion the Jacobian and the $z^k$ power give first variation $-(k+\alpha)v u^{k+\alpha-1}$. Integration supplies the angular beta integral in $\beta$, with the factor $1/2$ from $d$. The correction $\beta E^m$ cancels this loss to $O(x^2d+d^2)$ in the absence of the cutoff. For bounded $t$ the two residual powers $m+2=19/4$ and $2m=11/2$ exceed $n=7/2$, including after scaled derivatives. The cutoff inequality uses $3n^2/2=147/8<20$. On the overlap $x\ge T_0\epsilon$ the second-derivative estimate relative to $x^3$ is $O(T_0^{-7/2})$. Choosing $T_0$ before taking $\epsilon$ small suffices.

Near the centre, at $x=1,\epsilon=0$ the two terms of $J$ are the same function $W$ with opposite coefficients. In the first term after subtracting $P(0)$, the substitution $u=v^{4/7}z$ gives exactly a factor $v$. Its remaining integral has bounded derivatives in $v^{4/7}$ through order two, including the mixed first derivative in $\epsilon$. This gives the worst second derivative $O(v^{-3/7})$. Cancellation supplies the additional factor $1-x+\epsilon$. In the chain rule the cost of two derivatives in $\tau$ is $O(1/\delta)$ after restoring the density prefactor. For $\tau\ge1$ the scaled bounds divide this term by $\tau^2$, and $1-x=O(\delta\tau)$. For smaller $\tau$ the singularity of $(\tau s)^{-3/7}$ is integrable against $s^2ds/\sqrt{1-s}$. In the Abel integral the worst power near the endpoint is $-1/2-3/7=-13/14>-1$. The error $\epsilon/\sqrt\delta=O(\epsilon^{1/8})$ vanishes. These estimates justify the reserve argument and continuity at $E=1$. Interior regularity uses the smooth amplitude in the variable $x-u$ locally at the upper limit. At arbitrarily small energies for fixed interior $x$, the angular support is sufficiently narrow to give the direct nonsingular kernel estimate.

The isotropic moment is $2r^2\int_0^x G(u)du=O(x^{15/2})$, of higher order than $x^{27/4}$. Weighting by $j$ in the weak term yields $\mathrm B(21/4,1/2)$ with prefactor $aC\mu/\sqrt2$. The projected integral yields $\mathrm B(31/8,1/2)/27$. Their product is $2LC\mu$. The aperture limit precedes the parameter limits, as required for a fixed model.

## Necessary bound

The central measure has total mass one by the exact density at $r=0$. Continuity on the closed energy segment bounds $h(E,0)$. The Abel derivative at the centre is then finite and $B'(1)=(3/2)\int c\,d\nu$, giving $15/2-(3/4)\int c\,d\nu$. The terminal drop at maximal accessible $j$ is required for the angular mixture, and truncation there affects the velocity integral only on a null set. Formula (2) follows by subtracting the two square roots before integrating over intervals.

For the dual certificate, $U_x$ increases in $v$ and is unimodal in $A=1-(1-x)c$ for fixed $v$. Thus the lower endpoint in $v$ and the two endpoints in $A$ suffice for negative weights. For a positive weight the peak must also be allowed. The printed weights, shifts and rational lower value agree. The original checker processes positive weights first and drops only nonpositive remaining contributions after success. All subdivisions before the depth limit preserve exact endpoints.

The halo argument uses Zhang and Cui's logarithmic averaging. I checked the changes of variables, including the angular term $R^{-1-\alpha}zy^2$, the factor $y/2$ in the aperture and the scale factor on the measure. Local mass bounds include $e=0$. The tail estimate for unbounded angular widths follows from the uniform mixture, and the integrated tail for the kernel follows from finite limsup after decreasing the aperture by a fixed factor. The Abel integral against $(b-y)^{-1/2}$ determines the first marginal including the absence of an atom at zero. Under log averaging the boundary intervals of each fixed rescaling have vanishing relative mass on compact sets. Thus the ratio law separates as stated. At $r^2=R^{-\alpha}$ the nonnegative central integrand after division by $r^2$ is $2\sqrt{[2(x-e/R)-\ell]_+}/\ell$ against $\lambda_R$. Regularizing the denominator before passing to the limit gives $D_0\int C^{-2}dP$. No pointwise tail asymptotic is used. Combining this with the aperture bound and Jensen gives the asserted inequality.

## Reproduction and independent arithmetic

Running `python -I -B check.py` gave 56,285 boxes of depth at most 14 and 8,200 step intervals. I repeated the finite checks below with a different initial cover and endpoint evaluator. The lower cover uses $c\le6$, since the positive weights plus the shift are below 6000. The upper comparison uses narrower rational brackets, 16,400 intervals and algebraic signs after squaring twice. If $A,B$ are upper bounds on the two squared terms, the target is $\sqrt A+\sqrt B<2+d\sqrt D$. With $H=4+d^2D-A-B$, the two required sign tests are $H+4d\sqrt D>0$ and $(H+4d\sqrt D)^2-4AB>0$.

Run the following in ordinary Python with assertions enabled. My run gave $602433389635493/320000000000000$, 30,524 boxes, greatest depth 11, and all step inequalities passed.

~~~python
from fractions import Fraction as F
from math import isqrt
x=list(range(10,191,10))+[195,198,199]
w=[-1274185,-192700,-51303,-28469,-13340,-9467,-6875,-3957,-3125,-2041,-1752,-1464,-1439,-1056,-2666,2220,1344,553,368,228,91,95]
assert len(x)==len(w)==22
assert 996+sum(max(a,0) for a in w)<6000
assert all(i*i>=40000-i*i for i,a in zip(x,w) if a>0)
print((996+sum(F(i,200)**5*a for i,a in zip(x,w)))/1000)
# c from 1 to 6 in five equal initial pieces. v in four.
Q=2**34
regs=[(Q*p,Q*(p+1),Q*r//4,Q*(r+1)//4,0) for p in range(1,6) for r in range(4)]
count=depth=0
while regs:
    a,b,c,d,m=regs.pop()
    count+=1
    depth=max(depth,m)
    lhs=996*Q
    for i,weight in zip(x,w):
        den=40000-i*i
        t=i*i*200*(d if weight>0 else c)
        lo=(200*Q-(200-i)*b)*den
        hi=(200*Q-(200-i)*a)*den
        # upper or lower endpoint, and a possible interior turning point
        args=[lo,hi]
        if weight>0 and lo<t<hi:args.append(t)
        def val(z):
            return isqrt(max(0,z)*Q//(200*den))-isqrt(max(0,z-t)*Q//(200*den))
        bound=(max(map(val,args))+1 if weight>0 else max(0,min(map(val,args))-1))
        lhs+=weight*bound
    if lhs>1000*a:
        assert m<24
        p,q=(a+b)//2,(c+d)//2
        regs.extend((l,r,u,v,m+1) for l,r in [(a,p),(p,b)] for u,v in [(c,q),(q,d)])
print(count,depth)
# sign of a+b sqrt(D), for D>0
def pos(a,b,D):
    if b==0:return a>0
    if b>0:return a>=0 or b*b*D>a*a
    return a>0 and a*a>b*b*D
r,s=F(70710678118654,10**14),F(70710678118655,10**14)
assert 2*r*r<1<2*s*s
u=F(9,50); d=F(16*999,1000)
for i in range(3600,20000):
    l,h=F(i,20000),F(i+1,20000)
    A,B=(1-r*u)**3/(1-s*h)**5,(1+s*u)**3/(1+r*l)**5
    D=l**7
    H=4+d*d*D-A-B
    assert pos(H,4*d,D)
    assert pos(H*H+16*d*d*D-4*A*B,8*H*d,D)
print("16400 step inequalities passed")
~~~
