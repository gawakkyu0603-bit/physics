# Independent audit of the two bounds for PC-91146

Reviewed on 27 December 2026 UTC.

| File | SHA-256 |
|---|---|
| [lower.md](lower.md) | 918CEADFF659B0440EED19339615083938489163EA2268E22E836AEE91A1E7BD |
| [upper.md](upper.md) | 14BF1C8F6EFD73E28256DA7601F573CCBAA631D323DA37E11DDDCBB1B42B0B45 |

**Conclusion.** I find no required correction. Both estimates are partial results for the [question](https://github.com/OpenRSI-Foundation/physics-commons/issues/10140). They improve its two endpoint bounds. The exact values of the limits and their equality remain open in these manuscripts. The upper improvement in this version is strict and existential. It does not certify a particular decimal below the old bound.

## Prior work and scope

I checked the [fixed proposal by Xinglang Zhang and Zhiqing Cui](https://github.com/DelicateNorman/one-photon-band/blob/c11022e3ec9f119cd34a196a478d3e5c1db57c72/proof.md), Git blob 0c3a1a308457558423bc92e324ad665a40256584. Its §§1–4 supply the count model. Sections 5–9 already use a cut, the integrated coherence, a filtered drive and the harmonic measure of the band. Sections 10–15 establish the optimized upper coefficient for a fixed hyperbolic secant sweep and explain why the integrated coherence enters its count. The new lower bound uses the backward row as the second part of the path, removes the fixed loss of the cut and replaces the frequency filter with a direct Bloch comparison. The new upper bound varies both the field and time law away from the optimized family. It needs its own uniform exponential estimate.

I searched the Physics Commons repository for PC-91146, the question number, the detuning phrase and the linked project name around 11:19 UTC. I found the proposal and its [acceptance](https://github.com/OpenRSI-Foundation/physics-commons/issues/10140#issuecomment-8118575755), with no competing solution identified. Related literature includes [Miao and Zheng](https://www.nature.com/articles/srep32827) on counting under rapid passage, [Joye and Pfister](https://arxiv.org/abs/math-ph/9807031) and [Hagedorn and Joye](https://arxiv.org/abs/math-ph/0309012) on exponentially small transitions, and [Magland](https://arxiv.org/abs/0903.4363) on inverse scattering for NMR pulse design. These methods have prior history. I found neither of the two new bounds for this minimax counting functional in the material checked. This is a limited search.

## Lower bound

* The reversed density has the correct sign. Writing the forward no-emission generator as $G$, the adjoint column satisfies $(R^\dagger)'=-G^\dagger R^\dagger$. Its skew part agrees with that of $G$, while its Hermitian damping changes sign. In the second half of (1), the mixed densities $\gamma ZpHq$ cancel and the new cost minus the old one integrates $P\,dH-Q\,dP=-d(PQ)$. The terminal product vanishes.
* For an absolutely continuous, nondecreasing $P$, the logarithmic mass of the prescribed interval is exactly $\log(1/\varepsilon)/3$ when it is traversed. Plateaux have zero measure for this integration. The split gives $Z,H\ge1-\varepsilon^{1/3}$ on their respective pieces. The two weighted squared errors in (2) follow from contractivity and $|Ru|^2=\varepsilon_0$ on both pieces. In particular there is no hidden uniform bound on the duration or on the unweighted integrated population.
* The sign $\delta=-iy$ adds $y$ to the excited damping. Direct differentiation of $\chi_e\overline{\chi_g}$ gives the transverse drive $(-2\operatorname{Im}v,2\operatorname{Re}v,0)$. For $z$ just below $1/\sqrt2$ the lower bound on $z'$ is positive. An absolutely continuous crossing from above is therefore impossible. The logarithm in (3) includes the final ground fraction. Subharmonicity in (4) applies to the square modulus with the stated regularization and gives the band weight exactly once. Zero error is impossible by analyticity and (3).
* I checked the determinant in (6) by putting $x=zc+\sqrt{1-z^2}\,u$, $c^2+u^2\le1$. The two diagonal entries sum to one and the determinant excess factors as $(1-z)(z-a)(2az-1)=2a(1-z)(z-a)^2$. The collinear case follows directly from $x=c$ when $z=1$. Also $z-xc=z(1-x^2)-x(n-xk)\cdot(m-zk)$. The last term costs at most $(1-x^2)/2+(1-z)$ in absolute value. Thus the opposite signs of $\sigma$ on the two pieces generate only absorbable errors, and the jump of the splice is covered by two separate endpoint estimates for $c^2$.
* Taking drives within $\gamma$ of the infimum changes the normalized result by at most $1/\log(1/\gamma)$. The coefficient obtained independently is $0.11824412200127242\ldots$.

## Upper bound

1. With $b$ replaced by $b e^{-i\varphi}$ in the moving coordinates the detuning increases by $\dot\varphi$. The gap and angular derivative in (2) and (6) follow, including the factor of two for the half angle. Since $\beta>1$, the coherent eigenstate starting at the ground level at the left ends at the excited level for all real detunings in the band.
2. At the real minimum of $D_0$ the linear correction to $D$ is $8\delta^2(1-\delta^2)c$. The term $2B\delta^2 c^{3/2}$ dominates the possible negative $O_R(c^2)$ uniformly near the band edges. Thus the central pair is nonreal and simple for small positive $c$. The only interior branch point in the upper half disk gives local continuation $F\mapsto2F_*-F$. Its square is the identity. There are no additional generators from the two poles on the boundary.
3. The logarithm near $+1$ has coefficient $-(\beta+\delta)/2$. In the upper half-plane the argument of $1-z$ tends to $-\pi$ on the right. The other logarithm has coefficient $(\beta-\delta)/2$ and argument $+\pi$ on the left. The semicircle on the exterior sheet contributes $-\pi\sigma$ in imaginary part. This recovers the signs in (4). Expanding $\sqrt{D_0}=z+B\delta+(1-\delta^2)/(2z)+O(z^{-2})$ verifies the three terms of the vanishing first variation of $\sigma$.
4. For the large-circle barrier, the nonnegative real square root at $c=0$ on an exterior interval can have a cusp at a double root. Its integral is nevertheless the uniform limit of the direct real-axis integrals, which is all the proof uses. For $c>0$ the real square root is positive there. Choosing the radius first avoids using the Laurent expansion at infinity of the perturbed polynomial. Both values on the arc stay excluded. On the remaining sheet at an exterior contact the vertical velocity has positive imaginary part. Such a first hit from within the upper half disk would imply negative imaginary part immediately before contact. Compactness on the two-sheeted surface then allows continuation. Local inverse charts along the full lifted segment give agreement for neighboring starting points. The two tails use a simple zero after exponentiation, with a uniform nonzero derivative and bounded holomorphic remainder. This also justifies compact parameter dependence on each closed substrip for fixed $c$.
5. The strip is simply connected and the square-root arguments have no zeros there. The time coupling is integrable on both displaced horizontal lines. Fixing the real successive gaps in an odd Dyson term reduces the shift to a single contour translation. Its alternating phase has net frequency $\pm\tau$, including the terms of length greater than one. Absolute convergence on the shifted line follows by integrating the product of the absolute coupling over the ordered simplex. There is no need for a uniform estimate on the vertical ends as functions of all the gaps.
6. The discarded coupling integrals are $O(e^{-L})$ at each end. Duhamel on each truncated subinterval costs at most $\gamma T/2$. If a unitary two-level evolution has final ground survival amplitude $O(\sqrt\gamma)$, its final ground row equals the initial excited row times a phase up to $O(\sqrt\gamma)$. Back propagation gives the required population, and the induced count error is $O(\gamma T(\sqrt\gamma+\gamma T))=o(\gamma L)$. The pointwise adiabatic bound applies to absolute coherence by choosing a phase for the instantaneous dominant eigenstate. Its cross term integrates against a uniformly integrable hyperbolic secant. The square term costs $O(L/\tau^2)$ in the rescaled variable.
7. For (9) set $D_1=2z^2(1-z^2)+2Bz(1+Bz)$ and $w=z+B$. Direct expansion gives
$$
 (5-3z^2)w^2-D_1=-w^4-2Bw^3+17w^2-6Bw .
$$
Dividing by $4w^4$ and integrating between the reciprocal endpoints $B\pm1$ yields $2-B\log(1+B)=0.7535495197\ldots$. The right derivative of the ratio in (10) is about $-0.73277828$. The maximum of $I_c$ follows from a positive derivative near the right endpoint, evenness and a strict compact gap elsewhere. Taking the small-rate limit at fixed $c,m$ first avoids any requirement of uniformity as the two central roots approach one another.

## Numerical cross-checks

These independent double-precision checks are diagnostics. The mathematical conclusions above use the analytic estimates.

* I used matrix exponentials and 48-point Gauss–Legendre integration on each of the three segments in Zhang and Cui §20. Across the two rates, four dark waits through 80 lifetimes and all segment boundaries, the largest absolute residual of (1) was below $1.7\cdot10^{-16}$.
* I tested (4) at $c=10^{-4},10^{-3},0.004$ on $\delta=-1+j/20$ for $0\le j\le40$. Let $x+iy$ be the upper central root and $r_j$ all six roots. I integrated
$$
 \operatorname{Re}\frac{h(x+it)\sqrt{D(x)}\prod_j\sqrt{1+it/(x-r_j)}}
 {1-(x+it)^2}
$$
from $0$ to $y$, adding the explicit boundary imaginary part when $|x|>1$. Principal factors give continuation along that segment. I compared twice this value with $\pi(\beta-\sigma)$, using 1024 equally spaced circle nodes at radius four and continuous unwrapping of the argument of $D$ to compute (3). The largest difference was below $1.2\cdot10^{-12}$. The sampled ratios in (10) were about $0.384161,0.383508,0.381409$. This sampling supplies no rigorous finite parameter cutoff for the strip argument.

# Independent audit of the explicit pulse

On 27 December 2026 UTC I reviewed [certified.md](certified.md) and [certify.py](certify.py) after reviewing [the analytic argument](audit.md).

| File | SHA-256 |
|---|---|
| certified.md | 0D73B5654442B93669D83AFD2C4451643F6173DF70B4666C67B6C4F8F1D04B5F |
| certify.py | 61F283B146115DF364DD44A2564C69A1F5CC797C823F88E5326C4B22E86205B8 |

**Conclusion.** I find no required correction. The coefficient below $0.323844$ is a rigorous upper bound subject to the stated computer-assisted arithmetic. The convergence argument remains analytic. These bounds do not determine the [unrestricted optimum](https://github.com/OpenRSI-Foundation/physics-commons/issues/10140).

## From the arc crossing to a strip

The drive is common to the band. The restrictions on $a,b,\beta$ keep the physical amplitude within its bound and the endpoint logarithms nondegenerate. On the annulus $\operatorname{Re}W>1/8$ gives a single principal square root. Along the upper semicircle the lift $\sqrt D=z\sqrt W$ agrees at the right endpoint with the positive diameter choice and arrives with negative sign at the left. Winding of $D$ is two. The two zeros in the disk must be simple and conjugate since the real diameter has none. The two zeros of $h$ are outside by direct calculation.

The imaginary part on the arc has derivative $-\pi\operatorname{Re} H$. The same Laurent coefficient argument as in the analytic proof gives $\mu=\pi(\beta-\sigma)/2$, so the initial height above $\mu$ divided by $\pi$ is $(\sigma+\delta)/2$. The endpoint separation uses the strictly stronger fact $\sigma>1$ for the entire band. The crossing identity and its reflection follow with the signs in the manuscript.

On the two-sheeted disk near its unique branch point, the factors $\sqrt D$ and $dz/du$ each supply one zero in a square-root coordinate $u$. The primitive has a cubic critical point. Its critical imaginary level has six local arms. Each logarithmic lift supplies exactly one boundary end by strict angular monotonicity on small semicircles. The other ends are the two transverse crossings on the arcs. None can end at either corner of the disk by strict separation of the boundary values. The level away from these neighborhoods is a compact regular one-manifold. A return to the branch point or a closed regular component would contradict the maximum principle. Counting ends now matches all six arms bijectively to the six ends.

The two arms to the outer boundary are exchanged by the sheet involution. A projection self-intersection would either repeat a regular point of the arm or meet the other arm. Both are impossible. The projected slit therefore leaves a simply connected region carrying the physical branch. Its two sides are both at height $\mu$, and each part of the exterior arc starts at height $A_\pm>\mu$ and can hit $\mu$ only at the slit. This excludes all exits of a vertical lift below $m_*$. The compact-parameter inverse charts need only follow a particular lifted path, avoiding any global regularity assumption on the moving slit. Thus the strip, its exponentially decreasing coupling and the iterated-integral estimate in the analytic proof apply at every fixed $m<m_*$. No interchange of the limits in $m,\gamma$ is needed.

## Interval proof

I ran the final checker with Python assertions and python-flint enabled. The mean and cost error allowances were respectively $0.00014956654544\ldots$ and $0.00010755327013\ldots$. The upper ratio was enclosed at $0.32384375416974208533269973958\ldots$.

* The annular real-part test covers both signs of the detuning by conjugation and a half rotation. The radial box includes the whole closed annulus. Cauchy's coefficient bounds control both directions of aliasing of the circular average, giving the factor $2$. Direct differentiation gives $H_{\delta\delta}=-h(1+az^2)^2/(z^2 W^{3/2})$. The bound $120$ is conservative.
* For each initial subinterval, using the interval upper bound for $P$ gives a linear majorant of the integral including interior points. The majorant stays strictly below the threshold by the node checks, even on cells having negative upper bound. Every cell in the final half-block has a strict positive lower bound on $P$. Reflection with $-\delta$ joins two such blocks across the midpoint and the endpoint signs are opposite. Hence there is exactly one crossing and its derivative is nonzero.
* With $V=(1+ax^2)^2$, one has $V''=4a(1+3ax^2)$. Differentiating $Df=hV/4$ twice in each variable independently reproduces both derivative enclosures. The midpoint error uses $2^3/24$ on the length-two interval, and detuning interpolation uses $2\sup|f_{\delta\delta}|/(8 M^2)$. All real and complex enclosures used by the checker are compared in the strict direction with rational thresholds. Disabling assertions aborts before the checks.

## Independent interval calculation

I also used real Arb arithmetic at 144 bits, separate meshes, both halves of the mean circle and the right-half-plane square root formula. For $q=1-z^{-2}$ the prefactor in $H$ simplifies to $1/q-bz^2$. For $W=c+id$ the square root is $s+i d/(2s)$ with $s=\sqrt{(|W|+c)/2}$. In the mean calculation the same annulus directly gives $|H|<36$ and $|H_{\delta\delta}|<100$ on the required circles. This check gave
$$
 \operatorname{Re}W>0.2103382,\qquad
 1.01823798<\sigma<1.02233395,\qquad I<0.71955271
$$
and a single transverse crossing. The following is the reproduction code. The printed decimal extrema are diagnostics. The assertions use ball arithmetic.

```python
from flint import arb as A,ctx
ctx.prec=144
a,b,B,R=A(4)/25,A(32)/25,A(173)/100,A(33)/25
one=A(1)
def midrad(j,n):
    return (2*j+1+A(0,1))/(2*n)
def orbit(t,r=R):
    X,Y=t.cos_pi()/r,t.sin_pi()/r
    u,v=(2*t).cos_pi(),(2*t).sin_pi()
    r2=r*r
    X2,Y2=r2*u,r2*v
    c,d=1-u/r2,v/r2
    q2=c*c+d*d
    U,V=1+a*X2,a*Y2
    U2,V2=U*U-V*V,2*U*V
    return X,Y,c*U2-d*V2,c*V2+d*U2,c/q2-b*X2,-d/q2-b*Y2
def w(o,x):
    X,Y,u,v,*_=o
    C,D=B+x*X,-x*Y
    return C*C-D*D-u,2*C*D-v
def p(o,x):
    c,d=w(o,x)
    s=(((c*c+d*d).sqrt()+c)/2).sqrt()
    return o[4]*s+(-o[5]*d/2)/s
for i in range(173):
    x=1+(R-1)*midrad(i,173)
    assert (B*x-1)**2>(x*x-1)*(1+a*x*x)**2
lb=1.
for i in range(384):
    for r in (A(131,1)/100,A(133,1)/100):
        o=orbit(midrad(i,384),r)
        for j in range(77):
            u,v=w(o,midrad(j,77))
            assert u>A('0.2103382')
            lb=min(lb,float(u.lower()))
print('real lower',lb)
# theta for whole circle, real formulas, exact node counts
N,M=960,512
grid=[orbit(A(2*i)/N) for i in range(N)]
err=72/((A(203)/200)**N-1)+A(100)/(8*M*M)
assert (1+b*(1+R*R))*(1+a*R*R)**2/(R*R)*A(8)**A('1.5')<100
assert (1+b*(1+A('1.34')**2))/(1-A('1.3')**-2)*A(10).sqrt()<36
lo,hi=10.,-10.
for j in range(M+1):
    d=A(j)/M
    x=sum(p(o,d) for o in grid)/N
    assert x-err>A('1.01823798') and x+err<A('1.02233395')
    lo=min(lo,float((x-err).lower()))
    hi=max(hi,float((x+err).upper()))
print('mean',lo,hi)
# Any cells where M could be nonpositive must have strictly positive P subsequently
n=1800
grid=[orbit(midrad(i,n)) for i in range(n//2)]
for j in range(151):
    d=2*midrad(j,151)-1
    val=(A('1.017')+d)/2
    in_slope=False
    for o in grid:
        P=p(o,d)
        val-=P/n
        if not val>0:
            in_slope=True
        if in_slope: assert P>0
    assert P>0
print('single crossing')
# exact quotient-rule recurrence
K,L=127,68
for i in range(K):
    x=midrad(i,K)*2-1
    E=1-x*x
    V=(1+a*x*x)**2
    Vx=4*a*x*(1+a*x*x)
    Vxx=4*a*(1+3*a*x*x)
    G=E*V
    Gx=E*Vx-2*x*V
    Gxx=E*Vxx-4*x*Vx-2*V
    P,Px,Pxx=[(f+b*g)/4 for f,g in ((V,G),(Vx,Gx),(Vxx,Gxx))]
    for j in range(L):
        z=B*x+midrad(j,L)
        D=G+z*z
        Dx,Dxx=Gx+2*B*z,Gxx+2*B*B
        f=P/D
        fx,fd=(Px-Dx*f)/D,-2*z*f/D
        fxx=(Pxx-2*Dx*fx-Dxx*f)/D
        fdd=(-4*z*fd-2*f)/D
        assert D>0 and abs(fxx)<500 and abs(fdd)<40
n=2304
grid=[]
for i in range(n):
    x=A(2*i+1)/n-1; J=1-x*x
    V=(1+a*x*x)**2
    grid.append(((1+b*J)*V,V*J,B*x))
err=A(500)/(3*n*n)+A(10)/(M*M)
hi=0.
for j in range(M+1):
    d=A(j)/M
    cost=sum(y/(u+(z+d)**2) for y,u,z in grid)/(2*n)+err
    assert cost<A('0.71955271')
    hi=max(hi,float(cost.upper()))
print('cost',hi)
assert A('.7198')/(A.pi()*(B-A('1.0225')))< A('0.323844')
```

# Independent review of the polynomial pulse for PC-91146

**Scope.** Checked [the problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/10140), the assumptions transferred from [the slit proof](certified.md) and [the analytic argument](upper.md), and the new pulse and interval computation. The reviewed SHA-256 identifiers are

| File | SHA-256 |
|---|---|
| polynomial.md | 841E6C4E345361C7C5B365A5DE7AF6A50EF7DB791EAEE6C4498C039AA5ABB218 |
| polynomial.py | CC6920835D0789BA57695F14CD65708046381A34664212EEDE02EF1EB5B9AF1A |
| certified.md | 0D73B5654442B93669D83AFD2C4451643F6173DF70B4666C67B6C4F8F1D04B5F |
| upper.md | 14BF1C8F6EFD73E28256DA7601F573CCBAA631D323DA37E11DDDCBB1B42B0B45 |

**Finding.** I found no required correction to the upper coefficient $<0.299$. The exact coefficient and the equality of the lower and upper limits remain open.

## Transfer to this pulse

Writing the excited amplitude as $b=e^{i\varphi}\widetilde b$ gives detuning $\delta+\dot\varphi$. A constant phase yields a symmetric two-level coherent Hamiltonian with gap $\sqrt D$. The prescribed pulse and clock are independent of the detuning. The inequalities on the physical interval imply the amplitude constraint and a strictly positive gap, uniformly by compactness. The finite cutoff incurs $O(e^{-L})$ in eigenvectors even with the degree-seven amplitude polynomial.

The annulus need only contain the two comparison circles and admit the chosen branch of $\sqrt W$. The winding of $z^2W$ is two. Real positivity and conjugation force a single simple upper root. Neither $h$ nor the poles introduce a new interior critical point. On the upper semicircle continued from $R$, $\sqrt D=z\sqrt W$ and $dF/dt=-i\pi H$, so the height at the end is $A_+-\pi\sigma$. The continuation along the opposite side has height $2\mu-A_-$ there. Thus $2\mu=\pi(\beta-\sigma)$ with the stated sign. The old numerical bounds on $\Re W$ and $\sigma$ have no separate role in the slit argument. In particular $\sigma>1$ guarantees both exterior heights strictly above $\mu$, including at the band edges.

The branched double cover has the topology of a disk. Each critical arm either reaches a boundary end or returns to the branch point, since the level away from small excluded neighborhoods is a compact regular one-manifold. A return would enclose a region of constant harmonic height. The six ends therefore suffice. The deck mate of the arm reaching the outer boundary is distinct, preventing an interior self-intersection of the projected slit. Both slit banks have height $\mu$. The two portions of the outer boundary stay above that height by the single transverse crossing. Local inverse continuation up the strip avoids the branch point and poles. Dependence on detuning on compact substrips uses compact lifted segments. At the endpoints $J(0)=1$ gives the original logarithms with coefficients bounded away from zero, so the exponential tails and the uniform estimates of the analytic proof apply.

For the coherent scattering expansion, translating all interaction times preserves the positive real gaps, and the alternating odd sum changes by exactly the contour shift. With fixed $m$ the omitted amplitude is $O(\sqrt\gamma)$. The no-emission propagator differs by $O(\gamma L^2)$ throughout. For a coherent unitary $U$, inversion makes the ground row of $U(T,0)$ a phase times the excited row of the identity up to $O(\sqrt\gamma)$. Multiplying by $U(t,0)^*$ gives the required ground return probability $p(t)+O(\sqrt\gamma)$ before decay corrections. The counting functional therefore integrates $p(1-p)$ at leading order. Squaring the adiabatic coherence $A/(2\sqrt D)$ and multiplying by $dt$ cancels $1-z^2$ exactly. This gives the stated $I$ without any assertion about the location of its maximum. The limsup precedes the choice of $m$ approaching its endpoint.

## Arithmetic and separate checks

I reran `python -B polynomial.py` with assertions enabled and python-flint 0.9.0. All tests passed. The bound for the angular integral of the second detuning derivative was about $79.51754$ rounded up. The mean and cost error allowances were below $0.000464$ and $0.000461$. The program enclosed the upper coefficient at $0.29897999876371963147504092265$ with radius below $4\cdot10^{-30}$.

* Independently expanded the clock test with integer coefficients $c_k=(-107^2)^k100^{14-2k}\sum_{j=k}^7\binom jk B_j$, using the scaled clock list $B$. The seven exact Schur comparisons all passed. The largest trailing-to-leading absolute ratio, $|c_{\rm last}/c_0|$, was below $0.877$.
* The annulus recursion sums the angular bins separately at each radial half and takes the maximum. This suffices for fixed radius. Twice differentiating the square root gives $-hP^2/(z^2W^{3/2})$. The node-wise lower bounds include both errors before taking the minimum at adjacent endpoints. For the second half of the crossing test the identity is $M_\delta(1-t)=-M_{-\delta}(t)$. The reflected statements give a strictly decreasing middle block between positive and negative portions, including when the crossing is at $1/2$.
* The differentiated Horner recurrence uses the previous triple on its right side. Recomputing the chain rule gives $(P(x^2)^2)''=4PP'+8x^2((P')^2+PP'')$. The detuning derivative of order two of $p/D$ is $p(8(\delta+\beta x)^2-2D)/D^3$. The cost error includes both the length-two midpoint factor $1/(3n^2)$ and the length-two integral of the detuning derivative bound.

As an independent floating-point diagnostic I expanded $D$ in powers of $z$ at all 513 detunings $j/256$, $-256\le j\le256$. At every node exactly two numerical roots lay in the disk. A midpoint sum of $\Re H$ on 8192 upper-arc cells using $W=D/z^2$ gave means between $1.19788$ and $1.21449$ and a single crossing in each cumulative sum. A 240-point Gauss–Legendre integration on the straight segment from zero to the upper root, taking half the unwrapped argument of $D$ to continue the square root, gave $\operatorname{Im}F_*$ within $2.34\cdot10^{-8}$ of $\pi(\beta-\sigma)/2$. The same order of Gauss–Legendre quadrature on the real diameter gave maximum sampled cost below $1.00683$. The uniform proof uses the interval tests.

**Optional sharpening.** The same finite check permits slightly tighter numerical cutoffs. I also ran the following with assertions enabled in a fresh interpreter. The crossing inputs are unchanged because the two cutoffs enter only comparison assertions in these routines. The earlier full crossing replay thus applies. This gives $0.29847570739684$ as an upper bound for the same construction.

```python
import polynomial as p
from flint import arb
p.mean_max = arb('1.214944')
p.cost_max = arb('1.00729')
err = p.geometry()
p.means(err)
p.cost()
print(p.cost_max / (arb.pi() * (p.beta - p.mean_max)))
```
