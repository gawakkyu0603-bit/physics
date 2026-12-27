The reviewed proof.md is distributed as solution.md. References in the supplements and work log use the distributed filenames. The original audit-red.md, audit-num.md and audit-upper.md follow here in that order. The review hashes refer to the originals before the link edit. The two numerical contributions were reviewed across the two separate AI workers.

# Independent audit of PC-91098

Reviewed proof.md, SHA-256 2501199C2B1C9D0B0ADAC7D67C4A4152BE60CBCE1B9CC2AC6C58E3D8B222E8CA, against [Issue 9639](https://github.com/OpenRSI-Foundation/physics-commons/issues/9639) and the [pinned Zhang–Cui proposal](https://github.com/DelicateNorman/wave-resistance-disk/blob/6eecb5be8a651eabb41233a3c0eacee95c60c313/proof.tex).

**Finding.** I found no necessary mathematical correction in §§1–7. The two semidecision procedures, interleaved and stopped at a prescribed gap, meet the question's criterion for a sharp answer. The proof supplies no useful complexity guarantee. This audit includes two simple exact witness checks, but does not claim to have run a high-precision search for the optimum.

## The obstacle and the reduction to uniform attenuation

Reflection of either spatial coordinate takes real curve data to data at $-t$ or their conjugates, and leaves the disk invariant. Thus even symmetrization is available. The identity $k\cdot k=w^2$ together with $|k|^2=|w|(1+|t|^2)$ gives the proposed $H^2$. In the translated upper half-disk, the map $(1+z)/(1-z)$ takes the diameter to the positive real axis and the arc to the positive imaginary axis. The central harmonic measure of the arc is $4\arctan y/\pi$. This verifies the continuous majorant even immediately above the real line. Taking the radius twice the height at $i$ also gives a finite a priori bound.

The decreasing iterates are locally uniformly bounded above and bounded below by $-\xi$. Along a subsequence using any one rational radius infinitely often, averaging commutes with the limit. For real radii the upper semicontinuity of the limiting function and reverse Fatou give the inequality in the needed direction. The symmetry ensures the second node condition. These arguments preserve all real directions. The interpolation in §1 agrees with the pinned proposal's §2. In particular the interval length contributes precisely $D_p^{-1/(4n+2)}$ to the first term, yielding the power $n/(2n+1)$ before taking infima. Convolution powers use a fixed witness followed by the limit in total radius, so they cover all large radii.

## The critical minimum lemma

A putative strict failure on every sufficiently small circle persists under smoothing for each arbitrarily long compact interval of log radii. To see the uniformity, in log-polar coordinates use a small rectangle of strict failure with slack about each selected point. Smaller rectangles still cover the compact radial interval after a finite selection. A single Euclidean smoothing radius can then be chosen for that interval. The radius need not be uniform as the interval length grows. The bounds on $e^{-s/2}M$, in contrast, are uniform by taking that smoothing radius smaller than the innermost radius and using the submean inequality at zero.

For each fixed $s$ the circle can be cut at any zero of $U$, giving two zero endpoint values on length $2\pi$ and hence the Dirichlet constant $1/4$. No derivative of the cutting angle occurs. For $I=\int(F_+)^2$ one has almost everywhere
$$
 I''/2=\int U_s^2+\int U F_{ss}.
$$
This follows from the locally Lipschitz derivative of $(x_+)^2$ and the vanishing of the first derivatives of $F$ almost everywhere on its zero set. Integration in the angular variable gives $-\int U F_{\theta\theta}=\int U_\theta^2$. The submean lower bound on $\int U$ gives $M>0$ and the upper bound $M\le C_1 e^{s/2}$ makes the inhomogeneous term in $M''-M/4$ at least $(\pi c^2/(2C_1))e^{s/2}$. For $m=e^{-s/2}M$ the resulting $m''+m'\ge c_1$ contradicts uniform boundedness on arbitrarily long intervals. In fact a rescaled fixed nonnegative test bump of width $L$ has derivative norms in $L^1$ of orders $1$ and $1/L$, whereas its integral grows linearly. The strict forcing from $c e^{s/2}$ is essential at this critical exponent.

## The growth margins and order of choices

The sphere projection has uniform density $1/(\pi R^2)$ in the first two coordinates, since their squared radial fraction is uniform on $[0,1]$. Conditional averaging of the tilt produces exactly the $I_0$ density. The complex frequency has bilinear square $w^2-\epsilon^2$. For $|w|\ge 2\epsilon$ the sine bound for the inverse powers in the binomial series controls the imaginary part uniformly even as $\operatorname{Im}w$ tends to zero.

The gap formula (3) follows from $(1+|t|^2)^2-|w|^2=4y^2$. Away from the nodes on a compact set one can write $H^2=(4x^2+c(t))y^2$ with $c(t)$ bounded below by a positive constant. Thus the ratio bound remains valid on approaching the real axis. On the large annulus $c(t)$ remains bounded below, so the relative gain at least of order $L^{-2}$ offsets the $O(L^{-4})$ relative Poisson loss. At $i$ the leading term of $H^2$ is $2|t-i|$. The minimum lemma and evenness suffice for both small circles simultaneously. The derivative jump for $U$ is positive once the scale $M$ dominates the prescribed depth, as the derivative of the rescaled smooth Poisson data is $O(C_0/M)$ at the boundary.

The order of choices works as follows.

1. Given $a<\xi$ and a positive extra radius fraction, fix the tail threshold $T$. Choose $b,\lambda$, the Poisson scale, the outer annulus and the common small radius.
2. The resulting compact set $K$ determines a uniform relative saving. Shrink by a fixed $\delta$ before choosing $\epsilon$. The outer margin persists where $\operatorname{Im}w\ne0$. Where it vanishes, the reference growth $B$ is zero on $K$. The two small circles have a strict margin throughout.
3. Now $d$ and $\epsilon$ fix the strictly positive growth constant $c$ of the spatial reference in §6. The second Poisson function can be chosen with depth adequate for all $0<\eta\le1$, and large fixed outer radius. Take $\eta<c$. Smoothing the first weight locally preserves its lower bound by the submean inequality and preserves the strict band inequality by upper semicontinuity and compactness. The second weight dominates it on the gluing collar. Thin inner cutoff annuli are available after this smoothing by continuity.
4. Only then let $R$ grow. All dependence of polynomial constants and cutoff norms on the earlier parameters is harmless. The eventual limit of vanishing extra radius fraction requires no uniformity in these constants.

## Independent derivation of the weighted estimate used twice

I could not inspect the cited scan of Hörmander's Theorem 4.4.2 directly. For completeness the following argument verifies (8) in exactly the needed case of continuous plurisubharmonic $\phi$ on $\mathbb C^n$.

First take smooth $\phi$ and put $\Psi=\phi+2\log(1+|z|^2)$. Use the coefficientwise $L^2(e^{-\Psi})$ norms. Let $T$ and $S$ be distributional $\bar\partial$ on functions and $(0,1)$-forms, with their maximal domains in these spaces. For a compactly supported smooth $(0,1)$-form $f$, the weighted adjoint on a component is $-\partial_{z_j}+\Psi_{z_j}$. Commuting this past $\partial_{\bar z_k}$ in the squared norm and adding the antisymmetric derivative terms from $Sf$ gives
$$
 \|T^* f\|^2+\|Sf\|^2
 =\sum_{j,k}\|\partial_{\bar z_k}f_j\|^2+
 \int\sum_{j,k}\Psi_{z_j\bar z_k}f_j\bar f_k\,e^{-\Psi}.
$$
The last integral dominates $2\int |f|^2(1+|z|^2)^{-2}e^{-\Psi}$ by the eigenvalues of the logarithmic Hessian. The inequality extends to the joint domain by cutoffs with bounded gradients tending uniformly to zero and then by compactly supported mollification, since the derivative parts have constant coefficients and the other coefficients are locally smooth.

For $f\in\operatorname{Dom}T^*$ let $f_0$ be its orthogonal projection to $\ker S$. Since $\operatorname{ran}T\subset\ker S$, the difference lies in $\ker T^*$, so $T^*f_0=T^* f$. For the closed datum $g$, Cauchy–Schwarz gives
$$
 |\langle g,f\rangle_\Psi|^2
 =|\langle g,f_0\rangle_\Psi|^2
 \le \tfrac12 \left(\int |g|^2 e^{-\phi}\right)\|T^* f\|^2 .
$$
Riesz representation on the closure of $\operatorname{ran}T^*$ gives $Tu=g$ with the corresponding norm bound. Finally smooth the continuous weight by radial nonnegative probability kernels. The resulting plurisubharmonic weights majorize $\phi$ and converge locally uniformly to it. Thus the right sides are uniformly bounded by the original integral, and a weak local $L^2$ subsequential limit solves the same equation. Lower semicontinuity on compact sets followed by exhaustion gives (8).

## Entire extension, positivity and tail

In §5 the division by $w$ occurs only away from the nodes on the differentiated cutoff. The solution is holomorphic near both nodes and on a neighborhood of the closed band. The oscillation of $H$ on the prescribed tiny disks is $O(R^{-1})$ by the Lipschitz estimate for $H^2$. This gives polynomial losses only in the passage to a pointwise bound. Averaging the entire correction over the two symmetries preserves the band error because the reference has both symmetries.

In §6 the crucial tube estimate uses the product of the two factors $z_1t-z_2$ and $z_1t+z_2$. Its absolute value is $|P|$, so at least one factor has modulus at most $R^{-1}$. The argument remains valid at $z_1=0$. Evenness makes $G_0$ single-valued through both branch points. The ambient datum is closed because the derivative of the cutoff is multiplied by a holomorphic factor away from $P=0$, and it vanishes on a neighborhood of that zero set. In four real dimensions the polynomial part of its squared weighted integral at infinity has radial power at most $2N+9-2m$, which is integrable at the stated $m$. The holomorphicity of the solution near $P=0$ ensures interpolation also at the node. The Fourier reflection preserves interpolation since $G_0$ is even and real under conjugation.

The negative imaginary shift in Fourier inversion is correct for the sign convention in the question. Integration by parts against the bump can use the coordinate with largest complex modulus, giving rapid decay with the stated exponential type. The two unit-radius allowances in the positivity check fit inside $dR/2$ once $R\ge4/d$. The reference dominates the signed correction on its entire support and $F(0)=0$ ensures unchanged total mass. The final sphere filter has real spherical frequency beyond $T$ and exponentially growing normalization by a cap of fixed probability. Both normalized factors have Fourier modulus at most one on all real frequencies. This yields a smooth positive-load construction controlling the entire curve.

## Effective tests and two exact checks

The Lipschitz constant of $H^2$ on a disk of radius $Q$ is at most $4Q(1+Q^2)$. Together with the polynomial term in $B_\xi$ this is within the proposed modulus. Minima and averages are nonexpansive in uniform error on the nested disks. On the real curve $|k'(t)|^2=1+4t^2$, so the given lower-test Lipschitz bound suffices. The fixed box gives a uniform tail bound even when the atom discretization is refined. The strict margins in both tests permit dovetailing without deciding equality.

As small independent checks of the signs of the two tests, consider the following deliberately loose witnesses.

- For the first radius $1$ use $t=i(1-e^{i\theta})$, so $y=1-\cos\theta$ and $H\le1+2y$, whose circle average is $3$. On $|\theta|\le1$ the difference between this majorant and the second entry of $B_\xi$ is at least $1+\xi-(\xi+2)\theta^2-2\theta^4$ by $y\le\theta^2/2$. Hence $A_1 B_{15}(i)\le3-149/(15\pi)<0$.
- The sole atom at zero, $S=2$ and $b=1$, gives $M\le\sin 1$ since $k_1\ge1$, sinc decreases on $[1,\pi]$ and its absolute tail is at most $1/\pi$. Thus $M\le101/120<7/8\le e^{-1/8}$, a strict lower witness for $a'=1/16$.

The sharper prior numerical brackets remain those of the proposal. These checks exercise the witness definitions only. The proof of arbitrarily small certified gaps depends on the recovery argument and on the density of rational lower witnesses with a uniform tail.

---

# Independent numerical audit of PC-91098

The reviewed files are numerical.md (SHA-256 1A534F7711D3AE44A28741D949CA3A8C88BE8FC92834F1D595BD8B3C2A229106) and check.py (SHA-256 E93ABBB94232756C22D227A9A4B345CB4E186F6324480C63BEB7380F429DC2B0). The obstacle characterization in proof.md was reviewed separately in audit-red.md.

**Finding.** I found no required correction. The supplement certifies $3.24805<\Xi<3.252472$. A separate calculation in upper.md and upper.py sharpens the upper bound. The checks below concern the original supplement. They can be run from the directory containing numerical.md with Python 3 and python-flint 0.9.0.

## Replaying and checking the original calculation

The unmodified checker returned 1 and 11 successful axis intervals with depths 0 and 7, then 50,140 squares at maximum depth 23. The value of $a$ was $3.248050469909323941499$ to the precision shown there. The finite strip integral was enclosed by $2.469964738625577\pm 5.63\cdot10^{-16}$ and the resulting upper certificate by $3.252471792319960\pm8.15\cdot10^{-16}$.

The normal derivatives are taken into the first quadrant. For $h$ on the imaginary-axis image, $h'=-(1-u)h$, giving the negative sign in the second axis polynomial. The integer subdivision algorithm correctly scales all Bernstein values at the same level by the same power of two. In the square tests the coordinates, half-widths and comparisons with the node neighborhood are dyadic. The factor $2r$ dominates the distance from center to corner. The two derivative bounds follow by the chain rule from $|h'|=4/|z+2|^2$ and $|h''|=8/|z+2|^3$. For $D$ in numerical.md differentiating $m^2=Z^2-4Y^2$ gives $m_X=2XZ/m$ and $m_Y=2Y(Z-2)/m$, reproducing both claimed formulas for $D_X,D_Y$. These estimates are applied only where $m$ is bounded away from zero. The direct test bounds $V(4XY+V)$ only where $V>0$ is relevant. The exterior and the exceptional square about $i$ satisfy the stated elementary bounds, including $150\cdot158<2^{15}$. The strip calculation uses growth strictly below the critical exponent $2$, checks the two square roots analytically inside the quadrature routine and adds an upper bound on the omitted tail before comparison.

## Independent axis and normalization checks

Set $s=2u-1$. For the first axis use $\sum_j j n_j s^{j-1}$ and for the second use $8\cdot10^{12}-99992(1-s)^2\sum_j j n_j U_{j-1}(s)$. I used Sturm remainders over the integers, normalizing by positive factors only. The endpoint variation pairs were $(15,15)$ and $(17,17)$, with strictly positive endpoint values. The exact values obtained by rational arithmetic were
$$
 a=\frac{295408469347360000165204796840381}{90949470177292823791503906250000},
 \qquad P'(1)=\frac{1162027767841}{15625000000}.
$$

```python
from ast import literal_eval
from pathlib import Path
from fractions import Fraction as F
from math import gcd
N=literal_eval("["+Path("numerical.md").read_text("utf-8").split(chr(96)*3)[1]+"]")
def add(a,b,c=1):
    t=a+[0]*max(0,len(b)-len(a))
    for i,v in enumerate(b): t[i]+=c*v
    return t
def clean(q):
    while q and not q[-1]: q.pop()
    if not q: return []
    d=gcd(*q)
    return [x//d for x in q]
def nrem(a,b):
    a=a[:]
    while len(a)>=len(b):
        k=len(a)-len(b)
        lc=a[-1]*(1 if b[-1]>0 else -1)
        a=clean(add([x*abs(b[-1]) for x in a],[0]*k+b,-lc))
    return [-x for x in a]
def variation(q,t):
    s=[sum(v*t**j for j,v in enumerate(p)) for p in q]
    s=[w for w in s if w]
    return sum(x*y<0 for x,y in zip(s,s[1:]))
def sturm(p):
    q=[p,clean([j*x for j,x in enumerate(p)][1:])]
    while (r:=nrem(*q[-2:])): q.append(r)
    print(len(p)-1,variation(q,-1),variation(q,1),p[0])
    assert abs(q[-1][-1])==1 and len(q[-1])==1
    assert all(sum(x*t**j for j,x in enumerate(p))>0 for t in (-1,1))
A=[j*x for j,x in enumerate(N,1)]
C=[];u=[];v=[1]
for b in A:
    C=add(C,v,b)
    u,v=v,add([0]+[2*t for t in v],u,-1)
B=add([8*10**12],add(add(C,[0]+C,-2),[0,0]+C),-99992)
sturm(A)
sturm(B)
x=y=0
for b in reversed(N):
    x+=b
    x,y=-F(3*x+4*y,5),F(4*x-3*y,5)
print(y*F(99992,10**12),sum(A)*F(99992,10**12))
```

## Independent lower certificate on a bounded half-disk

A way to avoid the two distance radicals and their derivative bounds is to use $h=u+iv$ as coordinate in the closed upper half of the unit disk. The inverse map gives
$$
 S=1-u^2-v^2,\quad D_0=(1-u)^2+v^2,\qquad
 X=2S/D_0,\quad Y=4v/D_0,\quad
 m^2=\frac{|5h^2+6h+5|^2}{D_0^2}.
$$
At $h=1$ the correction $p=\operatorname{Im}P(h)-a$ is negative. At all other points where $p>0$ put $A=p(4XY+p)$. Since $D=(mZ-m^2)/2$ in the original variables and $Z^2-m^2=4Y^2$, the inequality $A\le D$ is equivalent to $m^2Y^2\ge A(m^2+A)$ by squaring two nonnegative sides. Clearing the denominator gives the real polynomial condition
$$
 Q=|5h^2+6h+5|^2,\quad C=p(32Sv+pD_0^2),\qquad
 F=Q(16v^2-C)-C^2\ge0 .
$$

The node is $h_0=(-3+4i)/5$. Write $r_0=|h-h_0|$. For $r_0\le2^{-14}$ within the half-disk, $16r_0^2\le Q\le100r_0^2$ by factoring at the two conjugate roots. Also $S\le2r_0$, $|p|\le75r_0$ and $D_0\le4$. Thus for $p>0$ we have $0\le C\le94800r_0^2$ and
$$
 F\ge16\cdot16\cdot0.7^2 r_0^2-(100\cdot94800+94800^2)r_0^4\ge0.
$$

The following separate subdivision uses this exception, a centered complex Taylor bound for $p$ and the gradient of $F$ on squares in the $h$-plane. In the code, $R=1.415r$ exceeds the corner distance, and $K=P''(|c|+R)$ bounds the modulus of the second derivative by positivity of the coefficients. Then $E=R(|P'(c)|+KR/2)$ bounds the change of $p$. The two squares at the start cover the entire half-disk. The computation accepted **27,845 leaves at maximum depth 16**.

```python
from flint import acb,acb_poly,arb,arb_poly,ctx
from ast import literal_eval
from pathlib import Path
N=literal_eval("["+Path("numerical.md").read_text("utf-8").split(chr(96)*3)[1]+"]")
ctx.prec=140
p=arb_poly([arb(0)]+[arb(k)*99992/10**12 for k in N])
P=acb_poly(p)
P1=P.derivative()
p2=p.derivative().derivative()
h0=acb(-3,4)/5
a=P(h0).imag
print(a)
def check(u,v,r):
    if max(arb(0),abs(u)-r)**2+(v-r)**2>1:
        return True
    R=arb("1.415")*r
    c=acb(u,v)
    if abs(c-h0)+R<arb(1)/16384:
        return True
    p=P(c).imag-a
    b=P1(c)
    K=p2(abs(c)+R)
    E=R*(abs(b)+K*R/2)
    if p+E<0:
        return True
    U=arb(u,r)
    V=arb(v,r)
    A=arb(p,E)
    J=arb(b.imag,K*R)
    L=arb(b.real,K*R)
    D=(1-U)**2+V**2
    S=1-U**2-V**2
    h=acb(U,V)
    q=5*h*h+6*h+5
    M=q.real**2+q.imag**2
    T=A*(32*S*V+A*D**2)
    if M*(16*V**2-T)>T**2:
        return True
    Z=(10*h+6)*q.conjugate()
    Tu=J*(32*S*V+2*A*D**2)+A*(-64*U*V+4*A*D*(U-1))
    Tv=L*(32*S*V+2*A*D**2)+A*(32*(S-2*V**2)+4*A*D*V)
    Fu=2*Z.real*(16*V**2-T)-(M+2*T)*Tu
    Fv=-2*Z.imag*(16*V**2-T)+32*V*M-(M+2*T)*Tv
    t=p*(32*(1-u*u-v*v)*v+p*((1-u)**2+v*v)**2)
    w=abs(5*c*c+6*c+5)**2
    return w*(16*v*v-t)-t*t>r*(abs(Fu)+abs(Fv))
Nboxes=depth=0
stack=[(arb(u)/2,arb(1)/2,arb(1)/2,0) for u in (-1,1)]
while stack:
    u,v,r,k=stack.pop()
    if check(u,v,r):
        Nboxes+=1
        depth=max(depth,k)
        continue
    if k>28: raise ArithmeticError((u,v,r,k))
    h=r/2
    stack.extend((x,y,h,k+1) for x in [u-h,u+h] for y in [v-h,v+h])
print(Nboxes,depth)
```

## Independent upper integral without a tail estimate

For the original strip set $r=e^{-s/20}$, $d=r^{34}$, and $r^{17}t(\pi/2+is)=-x+iy$. Then $x=A(1-d)$ and $y=B(1+d)$ with $A,B$ below. Write $W=d+x^2-y^2$, $v=2xy$ and $M=\sqrt{W^2+v^2}$. The unscaled identity defining $H^2$ yields
$$
 r^{34}H=\sqrt{[M(d+x^2+y^2)-W^2+v^2]/2}.
$$
Multiplying the Poisson kernel by the Jacobian gives the power $r^5$ and the factor $80\sin(2u)/(\pi-2u)$. This compactifies the full integral, including the infinite tail. A separate 160-bit calculation gave $3.25247152457036688459475014176448518595244404\pm1.17\cdot10^{-45}$.

```python
from flint import arb,acb,ctx
ctx.prec=160
rho=arb(17)/20
u=arb(13)/16
pi=arb.pi()
beta=pi*rho/2
A=beta.cos()/(2*(rho*u).sin())
B=beta.sin()/(2*(rho*u).sin())
c=(2*u).cos()

def f(z,analytic):
    d=z**34
    x=A*(1-d)
    y=B*(1+d)
    L=x*x+y*y
    W=d+x*x-y*y
    v=2*x*y
    M=(W*W+v*v).sqrt(analytic=analytic)
    H=((M*(L+d)-W*W+v*v)/2).sqrt(analytic=analytic)
    return z**5*H/(1+2*c*z**40+z**80)

U=80*(2*u).sin()/(pi-2*u)*acb.integral(f,0,1)
print(U)
assert U.real<arb("3.252472")
```

---

# Independent review of the refined upper certificate

2026-12-27 08:10 UTC. I reviewed the following files against [Issue 9639](https://github.com/OpenRSI-Foundation/physics-commons/issues/9639) and the strip comparison in [the proposal, §§3–4](https://github.com/DelicateNorman/wave-resistance-disk/blob/6eecb5be8a651eabb41233a3c0eacee95c60c313/proof.tex).

* upper.md SHA256 B0D8A0DB0A0A78255AEE4F0A349527D8466D18BE01C9254B667E55582A8DB96A
* upper.py SHA256 7072A5A705B1CDEEADAF96194EB8AA99D8986F27FBFC83649ED190B3FED29B67

I found no required correction. The curve is holomorphic and nonconstant with value $i$ at $u$, and the left edge lies on the real axis. Its right-edge obstacle is even by conjugation and sign symmetry. The composition of the subharmonic majorized function with this curve remains subharmonic, including at critical points. The largest sine frequency $30/31$ makes the obstacle growth exponent $60/31<2$. The barrier on the proof's long rectangles is strictly positive on the entire strip closure and dominates that growth at both ends. The Poisson comparison therefore uses the ordinary strip extension, with left-edge mass $1-2u/\pi$. The use of this upper certificate is independent of the recovery argument.

The scaled polynomial on the right edge is $r^{n-1}t=-X+iY$, as follows by expanding each sine in exponentials. Multiplying the formula for $H^2$ by $r^{4n-4}$ gives the displayed radicand for $D$ in upper.md. The Poisson denominator contributes $2r^{2n}$ and the Jacobian contributes $n/r$, leaving $2nr$ against $D$. At $r=0$ the degree-30 frequency contributes nonzero real and imaginary parts and the scaled denominator is positive. The 16 integrations cover the entire interval. Their square roots use the analytic-check flag, and the strict comparison uses the complete enclosure.

I reran upper.py at its supplied 144-bit precision and reproduced its enclosure. As a second calculation I used $h=e^{-s/(2n)}$ and evaluated the complex exponential coefficients as a single polynomial in $h$. Its real part in this calculation is $-X(h^2)$. The scaled modulus factors as the product of distances to $\pm i h^{2(n-1)}$. The kernel denominator factors over the two conjugate complex phases. This gives the same certificate at 224 bits on 32 intervals, with real part $3.24998088394380404770\pm2.47\cdot10^{-21}$ and an imaginary enclosure of radius $7.26\cdot10^{-22}$ about zero. Directly differencing the high powers in the alternative identity for $H^2$ initially yielded an inconclusive enclosure. The factored formula below avoids this cancellation.

Run this independent calculation in the directory containing upper.py with python-flint 0.9.0.

```python
from flint import arb as A, acb as C, acb_poly as Poly, ctx
from upper import B
ctx.prec=224
n=len(B)+1
pi=A.pi()
u=A(1631)/2000
L=sum(b*(j*u/n).sin() for j,b in enumerate(B,1))
print("L",L.str(24))
print("C", (sum(map(abs,B))/abs(L)).str(18))
h=Poly([0,1])
W=Poly()
for j,b in enumerate(B,1):
    p=C(0,j*pi/(2*n)).exp()*b/(2*L)
    W+=p*h**(2*(n-1+j))-p.conjugate()*h**(2*(n-1-j))
total=C(0)
X=Poly([q.real for q in W.coeffs()])
Y=Poly([q.imag for q in W.coeffs()])
A1=C(0,2*u).exp()
A2=A1.conjugate()
for m in range(32):
    h0=A(2*m+1)/64
    p,q=X(h+h0),Y(h+h0)
    def f(v,analytic):
        x,y=p(v-h0),q(v-h0)
        d=v**(2*(n-1))
        m=((x*x+(y-d)**2).sqrt(analytic=analytic)
           *(x*x+(y+d)**2).sqrt(analytic=analytic))
        H=(y*y).sqrt(analytic=analytic)*(4*x*x+
            2*m*d*d/(d*d+x*x+y*y+m)).sqrt(analytic=analytic)
        return 2*v**3*H/((1+v**(4*n)*A1)*(1+v**(4*n)*A2))
    total+=C.integral(f,A(m)/32,A(m+1)/32,abs_tol=A('1e-25'),rel_tol=A('1e-25'), eval_limit=10000)
cert=4*n*(2*u).sin()/(pi-2*u)*total
print(cert)
assert 0 in cert.imag and 0<cert.real<A(3249981)/10**6
```
