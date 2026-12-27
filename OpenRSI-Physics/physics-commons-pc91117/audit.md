The reviewed manuscript is distributed as `solution.md`. References to `proof.md` in the local work record and reports denote the manuscript at the indicated revision. The independent report is reproduced below.

# Independent review of the single-onset proof for PC-91117

Reviewed 27 December 2026 UTC against the [problem statement, Issue 9834](https://github.com/OpenRSI-Foundation/physics-commons/issues/9834) and [Zhang and Cui's pinned manuscript](https://github.com/DelicateNorman/membrane-sleeve/blob/688e33cfb566bdd72997f938273eac84ad0c3d87/proof.md). This review includes the complete proof with SHA-256 `1b82584a6118735733ca8ba4f5b010a7d8b5aa6cf1df70f1d1a7a6fc122e8b9f`. Sections 1–4 were first checked at revision `08c1288b496749a0502e18aff8384ab30670fbe5a00b5e24d3acc47a55a28632` and revisited after the endpoint estimates were added.

**Assessment.** I find both parts of the phase diagram established by the computer-assisted proof. The all-radius exclusion, uniqueness and continuity follow from Sections 1–4. A separate check of the finite inequalities using exact polynomial coefficients appears in Section 5 of this report. Sections 6–8 below check the linearization, comparison, tail control and orientation of each zero. I found no necessary correction. This is a mathematical review with an independent exact calculation of the barrier bounds. It does not provide formal verification of the analysis.

## 1. Admissibility and release

The conformal map and its inverse preserve local absolute continuity because $a\le r\le a+s$ on the arclength side and $a\le r\le ae^t$ on the time side. The total times and arclengths are both infinite. The cross term integrates on $[0,T]$ to $-\kappa\sin\theta(T)$, even before separate integrability of the other two bending terms is known. Hence the nonnegative decomposition is valid by passage to the limit. These are precisely the endpoint conditions of the question. In particular the competitor may change the height at infinity.

I checked the inputs in Sections 3–6 of the pinned manuscript. The global $1/2$-Hölder modulus and finite integrals force the limiting fields of the direct method to have the required endpoint values. The even, clipped extension of the composition potential has locally Lipschitz first derivative, sufficient for ODE uniqueness at either contact. Thus $\dot u>0$ and $V(u)>0$ at finite positive times. Sorting reflected pairs of angles preserves the derivative-square integral because gradients of the two compared functions coincide almost everywhere on their equality set. It decreases every prefix integral of $\sin\theta$ weakly and some strictly when an inversion is present. The strict decrease of the potential energy uses both $V(u)>0$ and the freedom to keep $u$ fixed as a function of conformal time.

For a positive angle portion, compact perturbations can be reflected at the upper obstacle with no change in $\sin\theta$, $\cos^2\theta$ or the derivative square. The tail variation is justified by multiplying $r^2 V(u)$ by a bounded factor. ODE uniqueness at a hypothetical upper contact takes $Q(t)$ as an already given continuous coefficient. The constant upper angle is then a solution and would contradict the zero angle at release. Thus $\cos\theta>0$. The interior-zero test for $d$ is strict since $\dot Q=-r^2g^2<0$. At $t_e>0$ the derivative jump contributes the distribution $-\kappa d(t_e+)\delta_{t_e}$, incompatible with the nonnegative first variation if positive. This argument cannot be applied at $t_e=0$, where the angle is prescribed. The draft correctly distinguishes these cases.

Finally the derivative of $(\cos\theta-d)/r$ is $-Q\cos\theta/(\kappa r)$. Its monotonicity and the existence of a sequence tending to infinity with $d$ tending to zero fix the integration constant. In time coordinates $J(t_e)=\kappa(1-d(t_e+))$. Along a positive sleeve $J(0)>J(t_e)$, giving $d(0+)=(1-J(0)/\kappa)_+$ in all cases. The use of time instead of arclength in $J$ accounts for one factor of $r$.

## 2. An independent positive deficit formula

There is a second way to obtain the sharp comparison, with an explicit expression for the deficit from $K$. Let $p=u_s$, $A=rp$, $D=Q/A$, $b=-g'/g$ and $\alpha=g^2/p^2$ as in the draft. Here primes in this section refer to the composition argument. For every finite arclength,
$$
 \frac{p^2}{2}-V(u)=\int_s^\infty\frac{r_z}{r}p^2\,dz>0 .
$$
Indeed $p$ decreases to zero by the composition equation and $\int p\,ds=1$, and the strictly free portion has $r_z>0$ on a tail. The velocity $A=\dot u$ decreases to zero by concavity and boundedness of $u$. From $\dot A=b(u)\dot Q$ we obtain
$$
 A(t)=\int_t^\infty b(u(y))r(y)^2g(u(y))^2\,dy>b(u(t))Q(t).
$$
The strict inequality uses strict increase of both $b$ and $u$. Thus $0<\alpha<1$, $0\le bD<1$ and $D\to0$ as $u\uparrow1$. Direct differentiation gives
$$
 (gD)'=-g+g(1-\alpha)(1-bD).
$$
Since $gD$ tends to zero and $gD_0=\int_u^1g(y)\,dy$, it follows that
$$
 g(u)(D_0(u)-D(u))
 =\int_u^1 g(y)(1-\alpha(y))(1-b(y)D(y))\,dy .
$$
This uses $g$ as the integrating factor. The draft instead moves the term involving $b\alpha(D_0-D)$ to the left. Both give a positive kernel with vanishing terminal term.

Put $W=a\cos\theta/r$. The conversion to the variable $u$ gives $J(0)=\int_0^1 WD\,du$. Tonelli's theorem and $\int_0^y du/g(u)=\sqrt2\,\operatorname{atanh}y$ give
$$
 K-J(0)=\int_0^1(1-W)D\,du
 +\int_0^1\sqrt2\,\operatorname{atanh}(u)\,g(u)(1-\alpha)(1-bD)\,du>0.
$$
Here $D_0=(-u+2/(1+u))/3$ has integral $(4\log2-1)/6$. Both terms are finite and positive, the first from the free interval and the second from the strict comparisons above. In particular at the borderline $\kappa=K$ the initial angular derivative is strictly positive at every finite $a$. The wide-neck limit in Section 10 of the pinned manuscript gives sleeves for all sufficiently large $a$ at each $\kappa<K$, so the constant of all-radius exclusion is sharp.

## 3. Inverse-variable interpolation and strictness

At finite times after release $d>0$ and $\cos\theta>0$, so $v=\sin\theta$ has an inverse $\tau$ smooth on $(0,1)$. Its lower limit may be positive, whereas the corresponding inverse $T$ for $u$ has lower limit zero. The change of variable in the angular kinetic energy indeed gives the density $1/((1-v^2)\tau')$, since $d=1/(\sqrt{1-v^2}\,\tau')$. The plateau has zero kinetic energy. Its contribution to the angular potential is included by the layer integral $\int_0^1 2v\tau(v)\,dv$. Similarly the composition kinetic density becomes $1/T'$. The layer formula for the potential follows by writing $V(u(t))=\int_0^1 f(y)\mathbf1_{t<T(y)}\,dy$. In (7) the integrand after subtracting one vanishes for $z\ge T$, since every inverse angle time is nonnegative.

The interpolated inverses remain strictly increasing with positive derivative on the open interval and divergent upper limits. At a finite lower endpoint, the inverse fields are smooth on the interior and continuous up to the endpoint. Their derivative-square integrals remain finite by convexity on the inverted side. Passing to the lower endpoint in the fundamental theorem of calculus by Cauchy–Schwarz shows that no singular part is introduced. Extending the angle by zero is therefore admissible. The time-to-arclength correspondence then gives an admissible original competitor, including the free-height condition.

Both derivative contributions are strictly convex as functions of positive derivatives. Equality at a midpoint thus forces $T_1=T_2$ and $\tau_2=\tau_1+c$ on the open interval, using the lower endpoint of $T$ to remove its additive constant. If $c>0$ and $T(y)>\tau_2(0)$, then for $0<z<T(y)-\tau_2(0)$ the inner layer integrals in (7) differ strictly on account of the positive interval where $\tau_2(v)<T(y)-z$. These $(y,z)$ have positive measure. Strict convexity of the exponential and positivity of $f$ prohibit equality. Interchanging the pair excludes $c<0$. This addresses the only additive degeneracy, including where one release time is zero and the other is positive.

### A reproducible check of the additive case

At $a=1$ take $T(y)=-\tfrac12\log(1-y)$ and $\tau_h(v)=h-\log(1-v)$ for $h=0,1/2,1$. These admissible test fields are chosen to make all derivative terms equal and the remaining bending term affine. The radius exponent is $X_h(t)=0$ for $t\le h$ and $t-h-1+e^{-(t-h)}$ thereafter. Here $V(u(t))=e^{-4t}-e^{-6t}+e^{-8t}/4$. Changing variable to $x=e^{-(t-h)}$ after release gives
$$
 \int_0^\infty e^{-nt+2X_h(t)}\,dt
 =\frac{1-e^{-nh}}n+e^{-nh}\int_0^1 x^{n-3}e^{2x-2}\,dx .
$$
The following calculation uses python-flint 0.9.0 and the integration-by-parts recurrence for the last integral.

```python
from flint import arb, ctx
ctx.prec = 128
i = [(1-arb(-2).exp())/2]
for m in range(1,6):
    i.append((1-m*i[-1])/2)
def moment(n,h):
    e = (-n*h).exp()
    return (1-e)/n + e*i[n-3]
def pot(h):
    return moment(4,h)-moment(6,h)+moment(8,h)/4
w = [pot(arb(k)/2) for k in range(3)]
gap = (w[0]+w[2])/2-w[1]
assert gap > 0
print(w,gap)
```

The potential energies are approximately $0.14027150$, $0.11872716$, and $0.11518082$, with midpoint gap $0.00899899955895376$ to the displayed precision. The test uses exact trial profiles. No claim that these profiles are stationary is needed.

## 4. Parameter limits

The direct-method bounds are uniform on compact positive parameter sets, including a uniform square-integrability bound for $V(u)^{1/2}$ by $r\ge a_{\min}$. For a fixed pair of fields in time coordinates only the coefficients $\kappa$ and $a^2$ vary in (1). Testing the minimizer at the limit parameters gives the matching upper bound on the limiting energies. Nonnegativity and separate lower semicontinuity then imply convergence of each component, including the potential. Together with local uniform convergence, this gives $L^1$ convergence of $r^2 g^2$ by splitting into a compact interval and its tail. Hence $Q$ converges uniformly.

The estimate $X(t)\ge t-\int\cos^2\theta$ gives a common integrable bound for $e^{-X}\cos\theta\,Q(t)$ and yields uniform convergence of $J$. Strict decrease in its lower endpoint proves stability of the root when present. At $J(0)=\kappa$, every fixed $t>0$ has $J(t)<\kappa$, forcing any nearby positive root to approach zero. Thus both sleeve length and initial derivative are continuous. Strict signs at the two ends of the radius range follow from Sections 7 and 10 of the proposal. These facts do not by themselves control the sign at intermediate radii as $a$ varies.

## 5. Independent check of the piecewise affine barriers

I reran the integer certificate with SHA-256 `48a9cdaba771b900f1304f83dc6f805e3ece5fa9e98527f96d740f5dab6c894a` and reproduced the three final values $0.871651,\ 0.900689,\ 0.678641$. Its methods use interval bounds on the real variables. I also extracted just the three sequences of increments and verified the following inequalities by polynomial sign tests on a separate subdivision.

Here $t$ in the certificate means $\sqrt v$, distinct from conformal time. The three cases prescribe $(h_{\min},j_*)=(0.34,0),(0.125,0.5),(0,4)$, with $j\ge j_*$. Put $S=1-t^4$. For $0<t<1$ and $\max(t,h_{\min})\le h\le\sqrt{1+t^2}$, on each affine piece of $b(t)$ there exists $0\le k\le1$ satisfying
$$
 D_k(t)=(k-b)^2-b(1-b)\le0,
$$
$$
 b'(t)S\ \ge\ \frac{2h(1-k)^2 S}{h^2+t^2}
                      +4hk(k-t^2)+2hj_*D_k(t).
$$
The inequalities hold from both sides of any internal knot. Increasing $j$ can only lower the right side.

For the supplied certificate, the derivative on each piece is the integer increment divided by $10^4$. Rounding the scaled $b$ endpoints outwards encloses every value. For fixed $k$, the defect is convex in $b$, so the larger of the endpoint defects bounds it above. The square roots rounded down select feasible values for both endpoints. Replacing the lower bound on $h$ by its maximum with the lower bound on $t$ is valid by $h\ge t$. The ratio $h/(h^2+t^2)$ is bounded by first lowering $t$ and then lowering $h$ within the region of decrease. If both lower bounds are zero the singular case uses $k=1$ or is subdivided further. Testing the sign of the remaining coefficient before choosing the endpoint of $S$ gives a lower bound even when this coefficient is negative. The outer factor $h$ in the other terms uses the opposite sign convention for an upper bound. All products have the same scaling by the fourth power of the denominator after clearing the rational prefactor. Thus I found no roundoff or domain gap in the supplied verification.

For the independent calculation, set
$$
 A=b'S,\qquad B=-4k(k-t^2)-2j_*D_k(t).
$$
Clearing the positive denominator gives the polynomial
$$
 P=(A+hB)(h^2+t^2)-2h(1-k)^2 S .
$$
When $k=1$ use $A+hB$ directly. For each rectangle with scaled limits $[l,r]\times[m,n]$ and scale $D$, substitute
$$
 t=\frac{l+r z}{D(1+z)},\qquad h=\frac{m+n w}{D(1+w)}.
$$
Nonnegative polynomial coefficients after clearing denominators imply positivity in the weak sense throughout the closed rectangle, including endpoints by continuity. The powers of $t$ have degree at most six. The powers of $h$ have degree at most three. The test performs these two coefficient transforms separately. It uses a different scale, subdivision and rounding of the trial $k$. Only the input constants are read from the supplied certificate.

Run the following from the directory containing `check.py` with Python 3.10 or later. The access to that file parses the literal data without executing its functions.

```python
import ast
from pathlib import Path
from math import comb,isqrt
from functools import lru_cache

tree=ast.parse(Path("check.py").read_text(encoding="utf-8"))
cases=next(ast.literal_eval(q.value) for q in tree.body
           if isinstance(q,ast.Assign) and q.targets[0].id=="CASES")
unit=10**6
D=unit*2**20

@lru_cache(None)
def weights(lo,hi,n):
    # coefficients of (lo+hi*z)^i D^(n-i) (1+z)^(n-i)
    return [[D**(n-i)*sum(comb(i,k)*lo**(i-k)*hi**k*comb(n-i,j-k)
                 for k in range(max(0,j-n+i),min(i,j)+1))
                 for i in range(n+1)] for j in range(n+1)]

def prove(l,r,m,n,a,s,j):
    # b(t)=(a+s*t)/unit. Each t-power polynomial scaled by unit^2.
    u0,u1=a*D+s*l,a*D+s*r
    z=unit*D
    def ab(u):
        y=isqrt(u*(z-u))
        return ((u-y+D-1)//D,(u+y)//D)
    l0,r0=ab(u0)
    l1,r1=ab(u1)
    left,right=max(l0,l1,0),min(r0,r1,unit)
    if left>right:
        return False
    h,t=m+n,l+r
    d=2*D
    e=d**4-t**4
    f=h*h+t*t
    num=2*unit*e+f*(2*t*t*unit+j*d*(a*d+s*t))
    den=2*e+f*(4+j)*d*d
    k=right if m==0 else min(right,max(left,(2*num+den)//(2*den)))
    for u in (u0,u1):
        if (D*k-u)**2>u*(z-u):
            raise ArithmeticError("defect")
    A=[s*unit,0,0,0,-s*unit,0,0]
    B=[-4*k*k-j*((k-a)**2-a*(unit-a)),
       -j*s*(4*a-2*k-unit),4*k*unit-2*j*s*s,0,0,0,0]
    if k==unit:
        P=[A,B]
    else:
        e=2*(unit-k)**2
        P=[[0,0]+A[:5],[-e,0,B[0],B[1],B[2]+e,0,0],A,B]
    for wt in weights(l,r,6):
        q=[sum(x*y for x,y in zip(wt,p)) for p in P]
        for wh in weights(m,n,len(P)-1):
            if sum(x*y for x,y in zip(wh,q)) < 0:
                return False
    return True

def run(low,j,b,inc):
    depth=ok=empty=0
    if not (len(inc)<=100 and all(i>=0 for i in inc) and
            0<b<=b+sum(inc)<unit):
        raise ArithmeticError("data")
    for i,step in enumerate(inc+(0,)*(100-len(inc))):
        stack=[(i*D//100,(i+1)*D//100,low*D//unit,3*D//2,0)]
        while stack:
            l,r,m,n,level=stack.pop()
            m=max(m,l)
            n=min(n,isqrt(D*D+r*r)+1)
            if m>n:
                empty+=1
                continue
            if prove(l,r,m,n,b-i*step,100*step,j):
                ok+=1
                depth=max(depth,level)
                continue
            if level>28:
                raise ArithmeticError((i,l,r,m,n))
            if 32*(r-l)>n-m:
                z=(l+r)//2
                stack.extend([(l,z,m,n,level+1),(z,r,m,n,level+1)])
            else:
                z=(m+n)//2
                stack.extend([(l,r,m,z,level+1),(l,r,z,n,level+1)])
        b+=step
    print(low,j,ok,empty,depth,b)
for case in cases:
    run(*case)
```

The columns give the lower bound on $h$ in millionths, twice $j_*$, certified rectangles, discarded rectangles, maximal subdivision depth and final barrier in millionths. The output was

```text
340000 0 205 0 2 871651
125000 1 278 0 4 900689
0 8 341 0 6 678641
```

## 6. Critical data, barriers and linearization

I checked the added endpoint argument in Section 4 of the proof. At small $a$, the zero-bending trial gives an energy tending to zero, bounding $Q(0)$ by twice that energy. The uniform bound on $\int\cos^2\theta$ makes the remaining factor in $J(0)$ integrable uniformly. At large $a$ the identity in Section 2 above bounds $p^2-g^2$ by $2p(1-u)/a$. Since $p\ge g(u)$, this gives $0\le1-\alpha\le2(1-u)/(a g(u))$. In the positive deficit formula the integral involving $1-\alpha$ therefore vanishes. The geometric term vanishes by $0\le\theta_s\le1/a$ and the fixed-$u$ arclength bound, with domination by $D_0$. The signs at the ends are strict for every fixed $0<\kappa<K$.

In the notation of Section 5 of the proof, at a critical radius $d(0)=v(0)=0$. The derivative of $X-q$ is $-2vq$. Differentiating $\kappa(S-d^2)+2vQ$ gives exactly the same derivative since $P=cd$ and $\kappa\dot d=c(Q-\kappa v)$. The terminal values are all zero, using $q\le X$ and $d\le c$. This verifies (8), including the version for shifted free portions. As a function of $v$, the derivative of $d^2/2$ is $Q/\kappa-v$, so (9) follows. The integral of decreasing $Q/\kappa$ on $[0,v]$ is at least $v/2$. Thus $v(1-v)\le d^2\le2\beta v$, giving the claimed bounds on $h=\sqrt v/F$. For $\beta\le4$ and $\sqrt v\le0.34$ the lower bound $h^2\ge(1-0.34^4)/8$ exceeds $0.34^2$. For $\beta\le24$ and $\sqrt v\le1/8$, the lower bound $(1-(1/8)^4)/48$ exceeds $(1/8)^2$. Beyond either interval $h\ge\sqrt v$ suffices.

To check the positive lower bounds on $j$, use $g^2/G=3(1+u)^2/(\sqrt2(2+u))\ge1$. The two contributions to $Q$ in arclength are at most $rG$ and $\int_u^1 G/g\le G$. For $\beta\ge4$, integrating $\dot F\ge Q/\kappa-v$ on $[0,2/\beta]$ with $v\le\beta t^2/2$ and $q(t)\le q(0)e^{\beta t^3/3}$ gives
$$
 j(0)\ge\frac{\beta}{2}\left(1-\frac{4}{3\beta^2}\right)
                e^{-8/(3\beta^2)}
 \ge\frac\beta2(1-4/\beta^2)\ge\frac{3\beta}{8}.
$$
Also $\int_0^1g^2\,du=4/15$ and $A$ is decreasing, so $A(0)\ge8j(0)/15$. From (8), $A(0)^2/q(0)=1+1/(\beta j(0))\le7/6$. Therefore $a\ge(8/15)\sqrt{12/7}\,j(0)\ge\beta/4$. The bound $j\ge r^2/(r+1)$ then gives $j\ge1/2$ for $\beta\ge4$ and $j\ge36/7>4$ for $\beta\ge24$. This covers all three cases in the certificate, including their common endpoints. In that check $b(t)$ denotes the proof's $\rho(\sigma)$ with $\sigma=\sqrt v$.

For the linearization in conformal time, the variation $\delta+w\,d/dt$ fixes $u$ and maps $v,d,X,Q$ to $-PY,-\dot dY-dU,-2XW,\lambda_1$. It maps $q$ to $2qR$. Differentiating (8) with this variation cancels the $Y$ terms since $\kappa(vP+d\dot d)=PQ$. This gives $XW=-qR-v\lambda_1+\lambda_2$. Directly,
$$
 \lambda_2=\kappa(d\,\delta\dot\theta-\dot d\,\delta\theta),\qquad
 \dot\lambda_2=cd(\delta Q-qz)=P(\lambda_1-qY).
$$
The other costate satisfies $\dot\lambda_1=-2qR-qW$. The states satisfy $\dot R=-PY+vW$ and $\dot Y=U-W$, using $\delta\dot x=-Pz$. Substitution in $-(\lambda^t y)^{\cdot}$ leaves
$$
 BU^2+X(W+qR/X)^2+q(2-q/X)R^2+qP Y^2.
$$
This confirms the sign and strict positivity for every finite $t>0$ in (12).

## 7. Independent matrix calculation

Define the constant-in-controls matrices
$$
 A_1=\begin{pmatrix}0&-P\\0&0\end{pmatrix},\quad
 D_1=\begin{pmatrix}0&v\\1&-1\end{pmatrix},\quad
 E_1=\begin{pmatrix}0&q\\0&0\end{pmatrix},\quad
 R_1=\operatorname{diag}(B,X),\quad C_1=\operatorname{diag}(2q,qP).
$$
Then $\dot y=A_1y+D_1(U,W)^t$, and the last two equations in (11) say
$R_1(U,W)^t=-E_1^t y-D_1^t\lambda$. The matrix on the right of $-\dot M$ is
$$
 C_1+A_1^t M+M A_1-(E_1+M D_1)R_1^{-1}(E_1+M D_1)^t .
$$
Its off-diagonal is $\dot l$ when $M_{12}=-l$, agreeing with (13). For differences the linear coefficient is $A_1-D_1R_1^{-1}(E_1^t+D_1^t M_{\rm avg})$ evaluated at the matrix average. Propagating a vector by this coefficient proves backward comparison by integrating the derivative of its quadratic value. A piecewise smooth barrier only requires splitting at its finitely many knots.

For the lower matrix,
$$
 \dot\nu/\nu=(2-\nu)v-2(1-\nu)Ab(u)+\nu P Q/q .
$$
After completing the $Y$ square the coefficient of $R^2$ in its residual is $2\nu(1-\nu)(X-QAb(u))>0$ by $bD<1$. For the upper matrix the lower diagonal residual is
$$
 -P Q\, v(1+F^2)/F-(PQ)^2/X .
$$
It is strictly negative. Eliminating it by a Schur complement and multiplying by $\rho^2/Q$ gives the right side of (16) minus $\dot\rho$. With $r_*=\rho j+v$, the minimum of $(1-k)^2/L+Hk^2-2kr_*$ over real $k$ is $(H-2r_*-Lr_*^2)/(1+LH)$. Consequently any certified $k$ gives an upper bound for the required fraction. The inequality $H\le j+2$ follows by integrating $\dot X-\dot q=-2vq$ and using $v\le1$. The defect sign and the lower bound on $j$ yield (17), and $\dot\sigma=S/(2h)$ gives exactly the polynomial test in Section 5 of this report.

These comparisons keep each finite-terminal solution in a compact matrix interval on compact positive time ranges. Its derivative is bounded there by (13), allowing diagonal extraction. The strict residual of the lower matrix gives strict domination on any interior interval by propagating from a slightly later time. In (18) the source is at least
$$
 Pm-(q+vm)P Q/X=P(1-vQ/X)(m-m_0)>0.
$$
The scalar integrating factor gives $l>0$ before the terminal time for each finite-terminal solution and $l\ge0$ on passage to the limit. Applying the source estimate again on a compact interval gives strict positivity in the limit. Near zero, $n/B\le Q/(\kappa F)=1/t+O(1)$ and all other terms in the bracket are bounded. Propagating $l(t_1)>0$ back from fixed small $t_1$ gives a lower bound proportional to $t$. The estimate $n\le PQ=O(t)$ supplies the other half of (19).

## 8. Tail control and orientation

The release shift is important. A sleeve gives initial $\eta>0,\delta_0=0$ on its shifted free portion. A no-sleeve solution has $\eta=0,\delta_0\ge0$. Normalizing the difference of the full initial six-vector avoids any assumption that a derivative in the radius exists. Its compact-time limit has unit initial norm by finite-dimensional compactness. Positivity and (8) determine the limit of the shifted initial composition speed. Each shifted solution solves the classical equations up to the new initial time by right extension.

I checked (21) before passage to the limit. After shifting, $x-t$ remains uniformly bounded by the integrated bending bound and the convergent radii. The composition approaches one at least at a rate $C\exp(-\gamma e^t)$ by integrating $u_s\ge g(u)$. The deficit $\pi/2-\theta$ satisfies the stated comparison inequality on a common late tail. Its bound by a decaying exponential makes the coefficient of the angle difference in $\dot H$ integrable with arbitrarily small tail integral. For the $D_Q$ inequality the derivatives of $e^{2x}g(u)^2$ in both variables are bounded along joining segments by $C e^{2t}\exp(-\gamma e^t)$ after decreasing $\gamma$. For the remaining scalar comparisons the coefficients in front of the unknowns in $-\partial_t^2+a(t)$ are at least $1/2$ and $c_3^2e^{2t}$, respectively. The forcing in the composition comparison is at most $C e^{2t}\exp(-\gamma e^t)|H|$.

For any fixed pair of solutions these normalized differences have finite suprema, though the initial bounds might depend on the pair. The two normalized angle and composition differences vanish at infinity for each pair. Thus the maximum principle with constant barriers applies there. Substituting the last two bounds of (21) into the first two gives a system for $(\|H\|,\|D_Q\|)$ with arbitrarily small coefficients on its right side. This justifies absorption before taking limits. Adding the exponentially decaying boundary term at a later endpoint $T_1$ is valid since both scalar coefficients exceed $1/4$. The remaining constant barrier can be taken to be the supremum of the absolute forcing divided by its coefficient, tending to zero uniformly as $T_1$ increases. This yields decay of the limiting angle and composition fields without interchanging convergence on compact intervals and convergence at infinity. Finally,
$$
 L_* A=-2r^2vV'(u),\qquad L_* \delta u=-2r^2V'(u)\delta x .
$$
The first expression is positive. With $v\ge1/2$ eventually and $\delta x$ bounded, a multiple of $A$ dominates the source and boundary data for both signs of $\delta u$. Both functions tend to zero, giving the ratio bound for $w$.

For the resulting linearized field $R$ is bounded and $Y=O(e^t)$ by $c\ge e^{-t}$ and $d\ge c/2$ eventually. Boundedness of $\delta\theta$ and its second derivative on the tail bounds its first derivative. Hence $\lambda_2=\kappa(d\delta\dot\theta-\dot d\delta\theta)\to0$. Integrating $\dot\lambda_2=P(\lambda_1-qY)$ from infinity improves the rate to faster than every exponential. The same holds for $\lambda_1$ and $My$ since $M$ is bounded by the upper matrix of size $O(Q)$. Eliminating the controls in the matrix equations above gives $C_0=A_1-D_1R_1^{-1}E_1^t$ and $G_0=D_1R_1^{-1}D_1^t$. Thus the derivative of $\lambda-My$ is $-(C_0-G_0 M)^t(\lambda-My)$. Although $B,X$ vanish at infinity, the coefficient is bounded by the ratios $q/X\le1$, $Q/X\le(r+1)/r^2$ and $Q/B\le4e^{2t}Q/\kappa$ on the tail. Backward propagation from arbitrarily large times therefore gives $\lambda=My$ identically.

At zero the quotient $z=-\delta\theta/d$ extends smoothly because $\delta\theta(0)=0$ and $\dot d(0)=\beta>0$. This justifies both $Y(0)=-d_0/\beta+e_0/A(0)$ and $\lambda_2=O(t^2)$. For $r_0>0$ the identity $nY=\lambda_2+lR$ gives $nY\ge c t$ near zero, so $0\le n\le C t$ implies $Y(0)>0$. The negative case reverses the sign. If $r_0=0$ both endpoint values of $\lambda^t y$ vanish. Integrating the strictly positive form from Section 6 forces $R=Y=U=W=0$ throughout positive time. Then $z=w$ is constant and $d_0=\beta e_0/A(0)$. Complementarity of $e_0,d_0$ forces the constant to vanish. The definitions and $\lambda=My$ now make the entire initial variation zero, contradicting the unit normalization.

It follows that every subsequential normalized limit from larger radii has $r_0>0$ and $e_0>0$, excluding an approaching sequence without sleeves. From smaller radii every such limit has $r_0<0$ and $d_0>0$, excluding an approaching sequence of vanishing initial slope. Thus every zero of the continuous testing function is crossed from negative to positive. Two such zeros would force a first intervening return from positive values to zero, a contradiction. This proves the single onset, with no assumption of smooth parameter dependence or numerical continuation.
