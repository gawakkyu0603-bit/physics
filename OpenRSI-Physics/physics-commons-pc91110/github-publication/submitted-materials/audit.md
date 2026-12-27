# Independent adversarial review of PC-91110

**Verdict.** I find no blocking defect in `proof.md`. The theorem proves that the answer to [Issue 9750](https://github.com/OpenRSI-Foundation/physics-commons/issues/9750) is negative. It also proves the stated bound $\liminf_{c\downarrow0}D(c)/\log^2(1/c)\ge 1/36$. The proof establishes eventual injectivity on every fixed strength ball. The existence of ambiguities at a fixed positive tilt and the sharp rate of divergence remain outside this conclusion.

## 1. Data reduction and scope of the earlier note

I compared the derivation with the [pinned source of Zhang and Cui](https://github.com/DelicateNorman/neutrino-matter-ambiguity/blob/31f0ff2330e13a5419d71ecfe5d34b3502d1742b/proof.tex), in particular pages 2–3 and 11–13. The two normalized amplitudes, high-frequency entrance phase, single-pole exclusion, and final Volterra step have the same incident state, normalization and time interval. The earlier argument for columns at most $\pi$ uses a count of individual zeros. The present proof controls the common divisor with the reflected competitor directly. The previous numerical contour certificate, maximal-mixing example and shortest-path result are unnecessary here.

The data on the given interval identify both entire products $HH^*$ by unitarity on the real axis and the identity theorem. Real zeros have twice their original order in these products, so they cancel in the ratio. On the closed upper half-plane the normalized two-component solution has norm at most one. In the integral for $B_x$, the derivative of $V(t) A_t e^{-icS(t)}$ is uniformly bounded for any fixed common strength bound. Integration against $e^{ik(x-t)}$ gives the uniform $O(1/|k|)$ estimate, including the real axis. Removing the finitely many upper zeros and applying the maximum principle on growing half-disks to the remaining ratio and its inverse leaves a constant equal to one. A zero-free exponential factor cannot survive this limit.

At real high frequencies the improved derivative bound $A_x'=O(1/k)$ leaves an integrable fixed Fourier amplitude up to $O(1/k)$ in $L^1$. The exit term in $B_1$ has a positive sign and the entrance term carries $-e^{i(k+c\mu)}$. Taking real phases modulo $2\pi$ determines $V(1)$ and $V(0)e^{ic\mu}$. If either column is above $5/3$ then both entrance values are positive, since the larger is at least its column minus $1/2$ and the two moduli agree. The phase identifies the two columns because $0<cL<2\pi$. This step would fail at $c=0$.

For $\gamma=-c$, conjugation and the basis change $\operatorname{diag}(1,-1)$ verify $G(k,c)=\overline{F(-\bar k,-c)}$. This also preserves the multiplicity of each reflected common zero under $z\mapsto-\bar z$. A rational ratio has no real poles after cancellation. If $z$ is a pole of order $j$, then
$$
 j=\operatorname{ord}_z H_V-\operatorname{ord}_z H_W
   =\operatorname{ord}_z H_W^*-\operatorname{ord}_z H_V^* .
$$
Hence $H_V$ and $H_W^*$ both vanish at $z$ to order at least $j$. This applies in either open half-plane.

## 2. Perturbation and the small-column case

The raw amplitude includes the factor $\sqrt2$. After this factor the Duhamel bound is $\sqrt2(1/\sqrt{48}+c(\mu+1))$. The variance estimate uses the squared Lipschitz constant one. The two differentiated propagators in a Duhamel term have a total duration one, so the sum of their derivative bounds costs a factor $1/2$. The same applies to the detector perturbation. All these estimates are for complex $z$, since the logarithmic norm of the generator in either time direction is $|\Im z|/2$.

For a real zero with $\mu>0$, the ratio $|1-r|/\sqrt{1+r^2}$ at $r=-\xi/\mu>0$ would first be at most $0.205$. Its larger endpoint is below $1.344$. Thus $\mu\le5/3$ gives $\omega<2.792$, where $\cos(\omega/2)>0.16$. Reinserting that lower bound gives $r<1.204$ and $\omega<2.608$, incompatible with $|\cos(\omega/2)|\le0.205$. At $\mu=0$ nonnegativity forces the zero potential. The exclusion for the whole closed upper half-plane follows from scaling the profile to zero, using a common large semicircle and absence of real zeros. This covers two small columns even if the entrance phase is unavailable.

## 3. The scalar identity and the near-axis exception

Here both columns are $\mu\ge5/3$, and $m=\mu-1/2\le V,W\le\mu+1/2=M$. In particular all divisions by $V,W$ are legal. Let $d=sV$ and $q_0=z+\gamma V$. The first-order system yields
$$
 a=\frac{q_0 b+2ib'}d,\qquad
 b''=\frac{V'}V b'-\frac{q_0^2+d^2}{4}b
       +\frac{i}{2}\left(q_0'-q_0\frac{V'}V\right)b .
$$
Because $q_0'-q_0V'/V=-zV'/V$, the term in $Q$ is $+izV'/(2V)$. At a detector zero the exit ratio $a/b=-\sqrt{(1-\gamma)/(1+\gamma)}$ gives $b'(1)=i(z+v)b(1)/2$ for either signed tilt. Invertibility of the propagator excludes $b(1)=0$. After normalization to $b(1)=1$ the integrated identity is
$$
 0=\frac{-\eta+i(\xi+v)}{2v}
   -\int_0^1\frac{|b'|^2}{V}
   +\int_0^1\left[
      \frac{\xi^2-\eta^2+2\gamma\xi V+V^2}{4V}
      -\frac{\eta V'}{2V^2}
      +\frac{i}{2}\left(\eta(\xi/V+\gamma)+\xi V'/V^2\right)
     \right]|b|^2 .
$$
This confirms both the real boundary term and (5). The competitor uses the conjugate spectral parameter with the same tilt. The separately normalized weights need not agree.

In the exceptional region $|\xi|\le200cM$ choose the member whose parameter has imaginary part $\eta\ge0$. Its real identity requires $\eta^2\le M^2+0.01+2\eta/m$. Otherwise the right-hand integral in the real energy identity is strictly negative, while the other side is nonnegative. At $\eta=\mu+2$ the opposite strict inequality holds already at $\mu=5/3$. Its margin grows with $\mu$, and the quadratic is increasing for larger $\eta$. This gives $\eta<\mu+2$.

For the norm $E$ of Section 3 the crossed terms combine to
$$
 2\lambda^{-2}\Re\big((\lambda^2-Q)b\overline{b'}\big).
$$
The residual term is $2(V'/V)|b'|^2/\lambda^2$. The choice $\lambda^2=\mu+(\mu^2-\eta^2)_+/4$ is constant in position, is positive, and works on both sides of $\eta=\mu$. Dividing the displayed bound on $|\lambda^2-Q|$ by $\mu$ leaves terms bounded by decreasing functions of $\mu$ upon using $c\le10^{-6}/\mu^2$, $|\xi|\le260\cdot10^{-6}/\mu$ and $\eta\le\mu+2$. At the worst endpoint I get a sum below $3.834$, a bound below $5.161$ for the growth coefficient divided by $\sqrt\mu$, and $E(1)/\mu<3.674$. Using the manuscript's looser constants, the integral in (5) has modulus bounded by
$$
 5\left(260\left(\frac{22}7+\frac{36}{49}\right)+\frac{11}5\right)
 c\mu^2 e^{6\sqrt\mu}<0.005052.
$$
This is incompatible with $|1+\xi/v|>0.99$. No division by $\xi$ has been used yet, so $\xi=0$ is covered.

Outside that region $\gamma/\xi\ge-1/(200M)$. The two signed integrals after division by $\xi$ cannot have the same value if $0.995m|\eta|>1$. In the remaining strip the positive-imaginary member's integrand before weighting is bounded below by
$$
 \frac{0.995uV-1}{V^2}\ge-\frac{1-0.995um}{m^2},\qquad u=|\eta|.
$$
This uses nonnegativity of the numerator on the right after the minus sign is factored out. The other member gives the opposite one-sided inequality. Their exit vectors have squared norm $2/(1+\gamma)$. Backward propagation costs at most $e^u$ in squared norm. Since $0.995m>1$, $e^u(1-0.995mu)$ decreases from one up to the strip edge. This proves (4) even at $u=0$ and at the strip endpoints.

## 4. Frequency windows and the common multiplicity

Averaging the squared moduli of the two constant comparison functions exactly cancels the cross term. This uses the common column and the conjugate-reflected argument. In the strip $p>|\xi|$ follows from $p^2=\xi^2+\mu^2-u^2+q^2$ with $\mu>u$. Thus the positive-real-part branch is continuous throughout the line segment used later. From the two squared terms in (6), $|\cos(p/2)|\le\delta$ and $|\sin(\Omega/2)|\ge\sqrt{1-\delta^2}$. These give (7) without needing the real part $\xi$ to be separated from zero by a fixed constant.

I checked the window estimates separately using the inverse endpoints
$$
 r_\pm(t)=\frac{1\pm\sqrt{1-(1-t^2)^2}}{1-t^2}
$$
for $|1-r|/\sqrt{1+r^2}\le t<1$. Using the unrounded intermediate bounds in (7) gives the following outward estimates.

| Column range | Upper bound on $u$ | Upper bound on $2\arcsin\delta$ | Upper bound on frequency span | Lower bound on window separation |
|---|---:|---:|---:|---:|
| $[5/3,\pi]$ | 0.861451 | 0.641686 | 2.520 | 4.702 |
| $[\pi,9]$ | 0.380462 | 0.501135 | 4.972 | 5.234 |

For $\mu\ge9$ the lower endpoint $1/v-2.01/m^2$ is strictly positive since $2.01M/m^2<1$. The span in $|\xi|$ is below $5.399$, hence that in $\omega$ is below $4.464$ using the ratio endpoint $1.47$. This proves separation at all columns, including both junctions.

For two putative common zeros the line segment retains $\xi<0$, and $\omega$ stays between its endpoint values. Even if the imaginary parts have opposite signs the estimate $p\ge\sqrt{2.48^2-0.862^2}$ holds throughout. It gives the shift bound without assuming that interior points are zeros. On the resulting interval around a single odd multiple $J$ of $\pi$, the sign of $\sin(p/2)$ is constant. The identity
$$
 \Re(z/\Omega)=\frac{\xi}{p}\frac{p^2+\eta^2}{p^2+q^2}
$$
gives the needed negative sign. With the unrounded elementary estimates in the check below, the signed derivative after perturbation is greater than $0.0365$. The manuscript's more conservative margin also suffices. The divided difference of $T$ at two distinct zeros is the integral of $T'$ along their affine parametrization. Its real part would have strict sign. At a single common zero, $T'\ne0$ excludes simultaneous multiplicities of two or more. One of the two amplitudes can have a higher-order zero without affecting this argument. The minimum of the two orders bounds a pole order of the ratio, exactly as required.

Thus each normalized ratio has at most one pole, simple if present. The rational product and its normalization at infinity force such a ratio to be $(k-\bar z)/(k-z)$. It cannot equal one at $k=0$ for a nonreal $z$. At large column the previously recovered common column gives equality at zero for both amplitudes. The two-small-column case was handled separately.

## 5. Closing the inverse problem

The special unitary form gives the second row of $U_W^\dagger$ as $(-b_W,a_W)$. The off-diagonal entry of the differentiated relative propagator therefore produces precisely the stated bracket with the two minus signs in the $c$ term. Parallel exit columns suffice and no assumption of known absolute exit phase is needed.

A nonempty sequence of mass-state switches has an absolutely continuous Fourier measure by changing the last switch time, with Jacobian of magnitude one. The factorial simplex bound gives summable uniform density bounds. Only the zero-switch product has an atom, of weight $s e^{-ic(S_V+S_W)/2}$ at delay $x$. Integration against the continuous difference $g$ makes this contribution an ordinary density in the positive delay variable. Every other term is a bounded integral from the delay to one. Fourier uniqueness and $s>0$ give the backward Volterra inequality and hence equality of the profiles.

Finally, $L=a\log^2(1/c)$ gives $cL^2 e^{6\sqrt L}=a^2\log^4(1/c)c^{1-6\sqrt a}\to0$ when $0<a<1/36$. A bound on the sup norm bounds the column, and taking the infimum over distinct profiles preserves the weak lower bound even if no pair realizes it.

## 6. Reproducibility of the checks

I ran `python -B check.py` and `python -B check_ode.py`. The rational inequalities passed. The nine optional ODE cases had largest printed residual $1.76\times10^{-13}$. These are floating-point diagnostics and do not certify the continuum statement. The following additional computation uses 192-bit Arb balls via `python-flint` 0.9.0. It evaluates the elementary estimates directly, including the alternative inversion of the frequency ratio. The strict tests use balls throughout and the decimal windows printed as floats are for readability.

```python
from flint import arb as B, ctx
ctx.prec=192
pi,eps,small=B.pi(),B('0.205'),B('1e-6')
a=B(5)/3
m=a-1/2
M=a+1/2
# perturbation
err=B(2).sqrt()*(1/B(48).sqrt()+small*(a+1)/a**2)
print("error",err)
assert err<eps
def ratios(t):
    discr=(1-(1-t*t)**2).sqrt()
    return ((1-discr)/(1-t*t),(1+discr)/(1-t*t))
r=ratios(eps)[1]
w=a*(1+r*r).sqrt()
print("small1",r,w,(w/2).cos())
assert w<B("2.81") and r<B("1.35") and (w/2).cos()>B("0.16")
t=((eps**2-B(".16")**2)/(1-B(".16")**2)).sqrt()
r=ratios(t)[1]
print("small2",t,r,a*(1+r*r).sqrt())
assert t<B("0.14") and r<B("1.23") and a*(1+r*r).sqrt()<B("2.65")
# energy
Y=a+2
X=260*small/a
Z=a+B("2.01")
c=small/a**2
assert X**2+2*c*X*M<B(".01")
assert Y**2-2*Y/m>M**2+B(".01")
Q=1+(Y**2-a**2+M**2-a**2+X**2+2*X*Y+2*c*Z*M+2*Z/m)/(4*a)
der=2/m/a.sqrt()+Q
init=1/a+(Z+M)**2/(4*a**2)
rhs=5*(260*(Y/m+1/m**2)+Y/a)
print("energy",Q,der,init,rhs)
assert Q<B('3.834') and der<B('5.161') and init<B('3.674') and rhs<B('5052')
# common zeros
for lower,upper in [(a,pi),(pi,B(9))]:
    u=1/(B(".995")*(lower-B(".5")))
    delta=eps*(u/2).exp()
    width=2*delta.asin()
    p=max(pi-width,(lower**2-u**2).sqrt())
    omega=max(pi-width,lower)
    offset=u*u/(2*p)
    ratio=delta*((1+(u/omega)**2)/(1-delta**2)).sqrt()
    lo,hi=ratios(ratio)
    separation=2*pi-2*(width+offset)
    span=upper*((1+hi*hi).sqrt()-(1+lo*lo).sqrt())
    print("window",*[float(x) for x in (u,delta,width,p,offset,ratio,lo,hi,span,separation)])
    if upper<4:
        assert u<B('.861451') and width<B('.641686')
        assert span<B('2.520') and separation>B('4.702')
    else:
        assert u<B('.380462') and width<B('.501135')
        assert span<B('4.972') and separation>B('5.234')
    assert span<separation
d=B("2.01")/B("8.5")**2
xspan=2*d*B("9.5")**2/(1-(d*B("9.5"))**2)
wspan=xspan*B("1.47")/(1+B("1.47")**2).sqrt()
assert xspan<B("5.399") and wspan<B("4.464")
print("large spans",xspan,wspan)
# independent slope estimate using the paper's intentionally loose endpoints
u=B(".862")
p=(B("2.48")**2-u**2).sqrt()
width=B(".66")+u**2/(2*p)
margin=(B(".57")/(1+B(".57")**2).sqrt()*(width/2).cos()-(u/p)*(width/2).sin()*(u/2).sinh()-eps*(u/2).exp())/2
print("signed margin",margin)
assert margin>B("0.0365")
```

## Response

The reviewed proof.md is distributed here as solution.md. The mathematical scope is unchanged. The exact rational inequalities are checked separately from the optional ODE test.
