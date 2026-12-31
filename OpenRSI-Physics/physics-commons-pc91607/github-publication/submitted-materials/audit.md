# Independent review of the finite-displacement beam theorem

I checked [PC-91607](https://github.com/OpenRSI-Foundation/physics-commons/issues/15787), the [fixed local proof of Zhang and Cui](https://github.com/DelicateNorman/acoustic-pulling-restoration/blob/de715c706b05ca111c9e6d7a594eadf02cd414eb/proof.md) and the versions below, identified by SHA-256.

| File | Digest |
|---|---|
| proof.md | 97C97D572BA1973DC07D294F85F3922A417532B19DE352E70450A1932DACA37B |
| check.py | 6285029840C08EE068E8D38E81D13550F59288C6948E3C81AF48CD8F15C41E69 |
| diagnostic.py | BD0A480DCF51189FEFE7B54668BD2ED079E89814CE096F02577F0A34140B5385 |

**Finding.** I found no gap. The proof uses the stipulated complex angular spectra and scattering operator. It bounds every admissible beam, supplies a family with the required aperture support and obtains a strict restoring sign over the entire interval including the derivative at zero. The prior local result alone does not imply these assertions.

## Derivative and localization

Writing $B=S^*XS$, the derivative of the outgoing term with its negative sign is $-ix[B,X]$, and the incident term is constant. The measure of force used here is twice the derivative averaged from zero to the specified displacement. A raised degree acquires the ratio $\bar r_l$, so the two-step raised coefficient is $-ix(\bar r_{l+1}-\bar r_l)$ and the diagonal contribution via degree $l+1$ is $2x\sigma_l A^*A$. The return via degree $l-1$ has opposite sign. Taking the difference of the two squared ladder coefficients around the first axis gives (4), including $l=0$. Near the grazing degrees the two-step coefficient divided by $R$ tends to $+G(u_l)$ and the leading diagonal part to $-2G(u_l)A^*A$. This is precisely $-V^2G(D_L)$ up to the commutator error and the bounded shifts of the slowly varying coefficient. Uniformity follows from the two tail bounds in ZC §3.

The two cutoffs in (6) preserve zonality. The loss in commuting them through the conjugated derivative is $O_\eta(R^2/x)=o(1)$ uniformly. They need not preserve the aperture, since the deficit estimate is applied to the original $f$. On the compact interior band the potentially order-one commutator term from the degree-dependent ladder must be retained. Its coefficient in front of $M_X^2/x^2$ is $\sin\delta(b)/b^3$, as given. This factor is smooth there and $M_X$ commutes with $X$. Smooth-band approximation and the factorial tail estimate therefore preserve the ZC interior contribution $T_0$ uniformly for the displaced beam. In particular the specialization of (6) to each $\rho$ does not assume a regular phase of the input.

## Grazing transport and the two bounds

With the stated harmonic phases, $A_0$ has symbol $-i e^{i\alpha}\sin\beta/2$. Thus $\partial_\alpha X_0=V_0=\cos\alpha\sin\beta$. The input is initially supported at $m=0$. All terms of the exponential through degree $\lceil10R\rceil$ lie within the band where the shift approximation has operator error $O_\kappa(R/x)$. The tail bound and Duhamel integral give error $o(1)$ for the normalized response even when the starting degree is unbounded. Translating $\alpha$ by $z/R$ yields the sign $+sv$ in (7). Each Fourier character approximation is uniform in $s$ and the input vector. Truncating the exponential series for the multiplier gives finite sums of shifts whose discarded norm is uniform at fixed $z$, and the sliding-window commutator bound is summable over the windows by Cauchy–Schwarz. Fourier inversion for smooth compactly supported functions, then sup-norm approximation, therefore justifies passage to $G$ on the full real line.

The window measure has total mass one. At fixed $a=|\cos\alpha|$, the product of the factor $2v^2$ with the average over the segment from zero to $v$ gives the density $2\sqrt{a^2-w^2}/\pi$ on $[-a,a]$ for the displacement variable $w$ before multiplying by $\rho$. Its mass is $a^2$. Pointwise domination by the radius-one density at the endpoint uses $G>0$ and gives the claimed universal lower bound on the deficit. The $o(1)$ in (7) is multiplied by $R\|Qf\|^2=O_\eta(1)$. The order of limits, first $x$ large then $\eta$ small, is sufficient.

In the construction, the degree moment estimates of ZC §6 give the stated tails for the two packets at separated fixed-ratio bands. The grazing centre may be any fixed $u_*$ in that argument. The windows displace the scaled degree by at most $h/R$, and each neighboring pair occurs in exactly $h-1$ windows. The observed expectation of $Z$ tending to one therefore forces $\cos\alpha\to1$ in probability. The function $G$ is bounded and uniformly continuous, making the convergence in (9) uniform for $0\le\rho\le1$. A strict choice $\gamma>T_0/M$ keeps the entire response negative for sufficiently large $x$. The beam is chosen once for that $x$, before the displacement is varied.

## Shape and numerical checks

The gamma identity gives $p(0)p''(0)=2p'(0)^2=8/3$. The symmetrized moment expression has factor $2((v+w)^2-6vw)$ and the conditional mean of $z(1-z)$ increases strictly in $s^3$. Thus the sign-change argument proves strict unimodality. The comparisons in (11) constrain all maximizers to the stated open interval. For a maximizer the paired response decreases with the symmetric offset by concavity on the same side or by unimodality on opposite sides. This is the needed statement over the whole displacement interval.

I reran both supplied programs under Python with the flags `-I -B`. Their outputs matched the saved text. I checked the coefficient rounding directions, the three-step ratio for the series remainder and the monotonic endpoint choices in the original verifier.

For an independent rational check of (11) I used degree-64 series for each jet of $P$ through derivative three, with initial moments integrated on $[0,5/2]$. The tail beyond $5/2$ for the first three moments is bounded by $e^{-(5/2)^6/3}$ by comparison with $2y^5e^{-y^6/3}$. The subsequent series bound uses the ratio after three indices, less than $1/2$ from index 65 onward on $|u|\le3/2$. The code checks each uniform error below $10^{-18}$ and bounds both approximations and exact values in magnitude by $10^5$. The error of a product of three is consequently at most $3\cdot10^{-8}$, and the sum of absolute multipliers is at most 13. A margin of $10^{-6}$ suffices for each comparison after clearing positive denominators. On each of the three entire intervals transform the resulting degree-192 polynomial to Bernstein form. All 193 lower coefficient bounds were strictly positive for each test. The code uses ordinary Python with assertions enabled.

~~~python
from fractions import Fraction as F
from math import comb, factorial

n = 64
Q = 10**38
R = F(5,2)
y = R**6/3
assert sum(y**i/factorial(i) for i in range(120)) > 10**30

def moment(j, last):
    return 2**j*R**(2*j+1)*sum((-y)**i/((6*i+2*j+1)*factorial(i))
                         for i in range(last+1))

bounds = [(moment(j,351), moment(j,350)+F(1,10**30)) for j in range(3)]
for j in range(n+4):
    bounds.append(tuple((8*j+4)*w for w in bounds[j]))

def poly(j):
    coeff = []
    err = F(0)
    M = F(0)
    for i in range(n+1):
        l,h = bounds[i+j]
        val = (l*Q)//factorial(i)
        assert val>=0
        coeff.append(val)
        M += F(val,Q)*F(3,2)**i
        err += (h/factorial(i)-F(val,Q))*F(3,2)**i
    err += 2*sum(bounds[i+j][1]*F(3,2)**i/factorial(i)
                 for i in range(n+1,n+4))
    assert err < F(1,10**18) and M+err<10**5
    return coeff

P = [poly(j) for j in range(4)]
def compose(j,a,b):
    # Polynomial at (a+bx)/100 scaled by D.
    return [sum(P[j][k]*comb(k,i)*a**(k-i)*b**i*100**(n-k)
                for k in range(i,n+1)) for i in range(n+1)]
D = Q*100**n
def mult(p,q):
    v = [0]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):
            v[i+j] += x*y
    return v

def triple(a,b,c):
    return mult(a,mult(b,c))

def verify(p):
    m = len(p)-1
    p[0] -= (D**3)//10**6
    # Lower Bernstein coefficients.
    b = [sum((p[j]*comb(i,j))//comb(m,j) for j in range(i+1))
         for i in range(m+1)]
    assert min(b)>0
    print("positive Bernstein coefficients",len(b))

a,b,c,d = [compose(j,-66,106) for j in range(4)]
verify([6*x-6*y-z for x,y,z in zip(triple(a,b,c),triple(b,b,b),triple(a,a,d))])
for m,sign in [(-33,1),(20,-1)]:
    a,b = [compose(j,m+abs(m),100-abs(m)) for j in range(2)]
    c,d = [compose(j,m-abs(m),abs(m)-100) for j in range(2)]
    verify([sign*(x-y) for x,y in zip(triple(b,c,c),triple(d,a,a))])
~~~
