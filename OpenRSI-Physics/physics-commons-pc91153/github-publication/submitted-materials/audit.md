# Independent review of the spectral gap proof for PC-91153

## Scope and conclusion

I compared §§1–6 of *A spectral gap at the reactor trough* with [proposal #10057](https://github.com/OpenRSI-Foundation/physics-commons/issues/10057) and [the fixed note by Xinglang Zhang and Zhiqing Cui](https://github.com/DelicateNorman/reactor-trough/blob/08d6e07fe07ec20c9575fc8bacca2da9a89b829c/proof.md). The SHA-256 digests of §§1–3 and §§4–6 reviewed here are respectively

- `5BF8210531C8287FAC07EB82B01A44311ADF0792319476C3101A7E7E17FB2770`
- `138721647AECC48552DFD8A3B5D2EA84994CF8B6392CC6156EF541DCBB24D5FE`

I find the characterization by $K_*/6$ and the enclosure argument valid for each fixed $\sigma>0$, including $1/10$. The proposal expressly allows such a characterization. This review concerns the limiting theorem and its algorithm. Separate numerical optimizations require their own checks.

The fixed note already proves two bounds, independence of fixed resolution for liminf and limsup, and an admissible construction using one fit. Its §§5, 9–13 contain the Gaussian identity, the oscillatory moment construction and the moving stationary contact. The necessity of a line gap for arbitrary pairs, the regularization of a general feasible profile, and the realization of all subcritical gaps with both fits are the key additional claims checked here.

## Scale, parity and the limiting obstruction

At $R=65/2$ one has $\exp(iR\pi)=i$. Evaluating the original amplitudes and differentiating the interference terms gives
$$
 \frac{\Delta_h(0)}{h^3(1-h^3)}=\frac{2(1+\sqrt5)}5=A,\qquad
 \frac{(p_-'+p_+')(0)}{2h^3(1-h^3)}
 =-2R(a-b)\cos(\pi b)\simeq-15.28241656 .
$$
The positive second derivative of the common limiting spectrum is $\lambda\cos x$ on the full interval. Thus the zero of the averaged first derivative lies to the right of zero and is of order $h^3$. No endpoint constraint or extra Jacobian is allowed by the model. Compactness in $C^1$ and continuity near the nonzero anchor justify taking positive minima before forming subsequences.

Each calibration has deviation at most $x^2/40$ and derivative deviation at most $|x|/20$. The second derivative bound for their difference is $B=1/10$ almost everywhere. Dividing by $h^2$ after $x=ht$ leaves this same bound in $t$. The common part of the displacement contributes only a vanishing error on compacts. Indeed the derivative of the limiting spectrum anywhere between the two arguments is $\lambda ht+O(h^2)$ there. On the entire expanding interval it is $O(h|t|)$, giving the integrable majorant after multiplication by a Schwartz test.

The translated Gaussian product integrates to $(2\sqrt\pi\,\sigma)^{-1}\exp(-(x-y)^2/(4\sigma^2))$. Expanding only the mixed exponential gives (3) with $j!(2\sigma^2)^j$ in the denominator. The norm takes the square root, and $\log(1/\eta)=3\log(1/h)$. Thus a degree $K/h+O(1)$ contributes $K/6$. Polynomial coefficient sums exponential in that degree and the factor $h^{-4}$ in the pairing do not change the coefficient. This last power accounts for both the amplitude $h^3$ and the measure $h\,dt$.

The reflection fold retains even cosines and odd sines. For example $\cos(m(\pi/2-y))$ is a signed member of this list at every $m$, with degree $m$ in $x=\sin y$. There is no factor two in the cutoff. The distance of every image except the central one from zero before division by $h$ is at least $\pi/2$ throughout the integration interval. Summing the image bounds and using $|\arcsin x|\ge |x|$ controls the endpoint regions. This tests the full distributional gap, even along an arbitrary subsequence exceeding the claimed rate.

## Preserving a strict gap

Replacing $w$ by its odd part preserves both the bound and the gap. Dilation costs the cube of its factor in the curvature norm, so it provides slack while leaving a spare band. Multiplicative smoothing averages $s w(st)$ in the quotient, with the same cubic factor for its second derivative. The growth bound and compact smoothing in $\log|t|$ justify derivatives on both open half-lines.

The inner cutoff changes $U$ in $L^1$ by $O(\epsilon^4)$. The outer cutoff acts on $U$ and gives the additional quotient $(\rho(t/M)-1)A/(\lambda t)$, of curvature $O(M^{-3})$. The other cutoff errors are bounded by a constant times $B\delta$ using the two anchored growth bounds. For the projection step one can fix a frequency cutoff equal to one near the support of the tempered distribution $\widehat U$ and zero near the compact projection band. Applied to the translated convolution kernel it gives rapid decay in every Schwartz seminorm uniformly on that band. The inner change is supported where the outer cutoff equals one. These two estimates control the projection in uniform $C^3$. Restoring the two even jets by separated carriers gives a combined small correction $E$ with $E(0)=0$. The bound
$$
 \|(E/t)''\|_\infty\le \|E'''\|_\infty/3
$$
then prevents a curvature singularity. Only strictly subcritical gaps are needed.

## Exact moments, coalescing contacts and global inversion

Four differentiations by $h(\cos y)^{-1}\partial_y$ leave at least seven powers of cosine in (6). The factors from differentiating a scaled image use at most one $h^{-1}$ per differentiation. This gives regular endpoints and the uniform rapid tails used for the quotient. The extra cosine from $dx$ gives exponent 16 in the moment test. For a monomial of degree $k$, the largest possible frequency is $k+16$, hence at most $N+15$.

I checked this cutoff with integer Laurent coefficients. Discard the common factor $i^{-k}2^{-k-16}$ and form
$$
 C_e=\sum_{k+16-2(i+j)=e}(-1)^i {k\choose i}{16\choose j}.
$$
For every $0\le k\le64$ and $k+17\le m\le k+32$ the folded product has constant coefficient $C_m+(-1)^m C_{-m}=0$ in these units. All 1,040 cases passed. Its absolute value at $m=k+16$ was two in all 65 cases. The spare band covers exactly this possible boundary term and all lower ones.

For the two collapsing nodes the last two Hermite rows are
$$
 \frac{f(\tau)-f(0)-\tau f'(0)}{\tau^2},
 \qquad
 \frac{f'(\tau)+f'(0)-2(f(\tau)-f(0))/\tau}{\tau^2}.
$$
Their limits are $f''(0)/2$ and $f'''(0)/6$ under the stated local convergence. With $f(t)=5+4t-2t^2+t^3/3$ I obtained $-2+\tau/3$ and $1/3$ in exact rational arithmetic for $\tau=10^{-j}$, $2\le j\le12$. The two cosine and two sine columns have nonsingular limiting jet blocks. Evenness and the prescribed second derivative make all four limiting errors zero, which is needed for vanishing correction coefficients.

The quadratic term of $\Phi_h$ is $\Delta_h''d^2/8=O(h^3)d^2$. Dividing the residual equation by $h^3(t-\tau)^2$ gives precisely $h^4$ times the quadratic coefficient after extracting $h^3$, and $h^3(t-\tau)$ on the cubic. The latter is uniformly $O(h^2)$ even at the remote endpoints. Mixed derivatives through order two satisfy the same estimates on bounded $v$ intervals. The double contact at $\tau$ allows the integral formula for $J_h$ through two derivatives. The direct quotient away from the center gives the uniform $O((1+|t|)^{-2})$ estimates there.

The bracketed root therefore exists on the whole interval with uniformly positive derivative in $v$ of the defining right side. Implicit differentiation preserves the same decay through order two because pure $t$ derivatives on that side vanish at $v=0$. This yields the tail bound for $z_h''$ before using local convergence and strict slack. Since $\tau\ne0$, the other double contact gives $v(0)=v'(0)=0$. The fits have exactly the required derivatives at zero, curvature less than $B/2$ each and positive first derivatives everywhere. The exact equation at $\tau$ follows by continuity. This recovers all the weighted cancellations for every sufficiently small $h$.

## An alternative dual test and effective enclosure

This review proposed the single-test dual criterion in place of a mesh search. The revised §6 adopts it as (9). In a mesh approach a symmetric two-sided remainder estimate on each step would be important when bounding the negative side of an anchored grid. The adopted argument avoids any need to pass from discrete jets to a continuous calibration.

An odd anchored $w$ is specified by an arbitrary real $f\in L^\infty(0,\infty)$ of norm at most $B$ by integrating twice and reflecting oddly. Across zero the derivative remains Lipschitz by the triangle inequality. Every real even Schwartz test with smooth spectrum compactly inside the gap gives the constraint
$$
 2\lambda\int_0^\infty f(s)J_V(s)\,ds=-A\int_{\mathbb R}V,
 \qquad
 \|J_V\|_1\le\tfrac12\int_0^\infty t^3|V(t)|\,dt .
$$
The inequality follows by interchanging integrals of the absolute majorant. Thus each constraint is weak-star closed. If they have no simultaneous solution in the compact ball, a finite subfamily already fails. Strict separation of its target vector from the compact convex image gives one real linear combination violating (9), since the support function is attained by $B\operatorname{sgn}J_V$ up to sign. Real and imaginary parts and even projection suffice for all tests.

One independent scaling check is the formula over unit-band real even tests
$$
 K_*^3=\frac{2\lambda B}{A}
 \inf_{\substack{\int V=1\\\operatorname{supp}\widehat V\Subset(-1,1)}}\|J_V\|_1 .
$$
Indeed $V_K(t)=K V(Kt)$ preserves the integral and has $J_{V_K}(s)=K^{-2}J_V(Ks)$. Zero-integral tests cannot violate the criterion. This check also shows why restricting the upper search to nonnegative tests would require additional justification.

For a strict violation, approximation in eight derivatives on a common compact spectral interval suffices by integration by parts. Truncating $V$ to $[0,T]$ in the half-line integral changes the $L^1$ norm of $J_V$ by at most $\tfrac12\int_T^\infty t^3|V(t)|\,dt$, including the change for $s<T$. For a strict lower certificate, weighted spectral $L^1$ approximation with weight $1+|\xi|^3$ gives the three derivatives needed for the quotient. The value and second derivative corrections use a fixed nonsingular system with computable entries. Verified quadrature and compact subdivision with converging remainders thus suffice on both sides. Dovetailing the trials over precision, test and rational band avoids any equality decision.

## Checks against the earlier bounds

As a coarse independent check, insert the three-frequency profile $U=A W(Kt)$ from §§12–13 of the fixed note into (1). The tail sums of its weights are $1,-1/2,1/10$ and integrating their absolute values against $t^2$ gives $32/15$. The resulting lower bound on $K_*/6$ is
$$
 \frac16\left(\frac{\lambda B}{A(32/15)}\right)^{1/3}
 \simeq0.04129395 ,
$$
a factor $2^{1/3}$ above the one-fit construction. Conversely the nonnegative test proportional to $(\sin(t/6)/(t/6))^6$ recovers the earlier upper bound. To use it in the unit-band formula, shrink its bandwidth slightly, multiply by a bounded nonnegative even Schwartz factor of still smaller bandwidth tending pointwise to one, and normalize. For example one may scale a squared real inverse bump of value one at zero. The finite third moment permits passage to the limit. In the notation $I_j$ of the fixed note, its limiting $\|J_V\|_1$ is $6^3 I_3/(4 I_0)$, giving
$$
 \frac{K_*}{6}\le\left(\frac{\lambda B I_3}{2A I_0}\right)^{1/3}
 \simeq0.19932963.
$$
Here $I_0=11\pi/20$ by convolving six interval indicators at the origin, and $I_3=(96\log 2-36\log 3)/32$ by integrating twice by parts and using cosine differences. These checks test normalization independently of the finer optimization of the two variational bounds.

# Independent verification of the enclosure and finite norm problems

## Scope

For [PC-91153](https://github.com/OpenRSI-Foundation/physics-commons/issues/10057) I checked the analytical implications in the two supplements and reran both the supplied checker and an independent computation. These are the SHA-256 digests of the reviewed material.

| Item | SHA-256 |
|---|---|
| Enclosure §§1–5 | `D54368A8912E4B592003ABD1D3263C404922A66E97BD0A6AA33C1981F7B2895E` |
| `check.py` | `2B3F5DDEC7EBF96A5E140680B7CBC778E7572D9134E7CBC0B1741CC787420309` |
| `proposal.txt` | `4DB187ED6EAE348AC1D3D66991D46539D1D8E66F7D035F135A2019178A04C8F2` |
| Finite norm problems, (7)–(8) | `B62B758B6E64A44ACEC5B7CC9BB784F2C078CEE975F5D1303B24AED09A35C57A` |

I found no necessary correction. Assuming the separately proved identification with the angular gap, the resulting rigorous enclosure is
$$
 0.086973699<K_*/6<0.087058923 .
$$
The data need only specify a trial spline and test. I did not rely on convergence of the optional generator or optimality of its proposed coefficients.

## Normalization and feasible trial

With $x=Kt$ the change $u(x)=10K^2w(x/K)$ multiplies the curvature by ten. The gap is that of $C+xu$ where $C=AK^3/0.042$. Its Fourier condition reads $2\pi C\delta_0+i\partial_\xi\widehat u=0$, giving (2) by oddness. A sine of frequency $a>0$ transforms to $-i\pi(\delta_a-\delta_{-a})$, so a constant positive-axis sine density $-c$ gives the correct sign.

The jumps in $f$ at the interior knots are $2(-1)^{k+1}$. Integrating from the left endpoint gives
$$
 U(x)=v_0x-\frac{x^2}2+
 \sum_{0<t_k<x}(-1)^{k+1}(x-t_k)^2 .
$$
Imposing $U(L)=0$ recovers the stated $v_0$. Odd extension at both endpoints preserves the derivative. A sine coefficient $a_j$ of $f$ gives $-(n/j)^2 a_j$ for $U$, so the correction of each low mode and the remaining slope correction in §2 have the asserted signs. On the first frequency cell the density of $QV$ is $-cn\xi$ and the explicit integral supplies $-c(1-n\xi)$. Its derivative cost at zero is $c/(6n^2)$. At the opposite end the free coefficient at $j=n$ can influence the entire last cell. The restriction to $r=(n-1)/n$ is essential to this argument and is applied in both the proof and the checker.

The normalized triangular frequency law for $Q$ has second moment $1/(6n^2)$. Writing $y=\sqrt{1-Q}$, the first two product terms in $H''$ cost at most
$$
 1+E-(1+E)y^2+\frac{2(2+E)y}{\sqrt3n}
 \le 1+E+\frac{(2+E)^2}{3n^2}.
$$
Adding the $Q''$ term and $c/(12n^3)$ gives $B$. The factor $r^2/B$ in front of $H(x/r)$ controls its curvature, and the additional $r$ in the Fourier scaling yields (3).

## Dual test and absolute integral

Convolution of $u$ with an even unit-mass Schwartz kernel supported in frequency strictly inside the band gives a bounded function with bounded derivative by (2). The curvature bound controls the difference from $u$ by the second absolute moment divided by two, and the derivative difference by the first absolute moment. This supplies the bounds used in integrating against $g$.

In the distributional identity for $g''$ the term $-2\delta'_0$ acts on a smooth function as twice its derivative at zero. It therefore disappears at the anchored contact in the mollified limit. The continuous piecewise smooth density $\xi^2\Lambda$ vanishes at the endpoints and has piecewise bounded first and second derivatives. Two integrations by parts bound $J$ by $O(|x|^{-2})$ at infinity, including finite slope jumps. The extra open band allows the compact frequency cutoff after multiplication by $\chi(\epsilon x)$. Its convolution kernel in frequency is an approximate identity with the claimed $L^1$ convergence. With the stated transform convention the whole-line pairing is $\pi C\int_0^1\xi^2\Lambda(\xi)d\xi=2Cm$, verifying the half-line factor in (4). Taking smaller gaps recovers the supremum.

The sawtooth has sine coefficients $-2/(\pi j)$ and the interpolation uses $n b_j$ as heights. The omitted half of the last hat in the integral for $m$ gives the factor
$$
 \int_0^1(n-s)^2(1-s)\,ds=n^2/2-n/3+1/12.
$$
The tail correction is positive since the linear interpolant to $1/\xi$ lies above that function. Its vanishing at each knot makes its piecewise derivative a weak derivative. Bounding $1/(\xi a(a+h))\le(1+h)\xi^{-3}$ and integrating $\xi^{-6}$ from one gives $1/5$ for the common squared weight. Half-line Plancherel followed by weighted Cauchy–Schwarz gives the factor $(1+h)\sqrt{(1+h/4)/10}$ in front of $h^{3/2}$. This is less than $0.4$ already at $n=8$ and decreases thereafter.

Nonnegative periodization of $Q$ gives $\int_0^\infty Q|p|=\int_0^L |p|$. The $n-1$ disjoint sign brackets together with $p(L)=0$ yield $n$ distinct roots on $(0,L]$. Another one would force at least $n$ distinct roots of a nonzero polynomial of degree at most $n-1$ in the strictly decreasing coordinate $\cos(x/n)$. Thus all mismatches with $f$ occur within the brackets. Each bracket costs at most $4e^2$ when replacing $\int |p|$ by $\int fp$, accounting for the factor two from opposite signs. The expression for $\int fp$ follows directly from the moments of $f$. All terms in (6) were included.

## Convergence without an optimizer assumption

The moment body in (7) is full dimensional since a vanishing test has $\lambda_0=0$ by the right limit at zero and all other coefficients zero by orthogonality. Weak-star compactness gives the maximum. Using only the final moment gives $C_n\le 2n^3/(n-1)^2\le8n$ by bounding the integral by $L$. The tail bound for $U$ follows by summing $2n^2/j^2$ for $j\ge n$. Inserting $\|U\|_\infty\le12n$ and $\|U'\|_\infty^2\le 4\|U\|_\infty$ in the window estimate gives the asserted denominator.

For $\|p\|_1=1$ the coefficient at $j=n$ gives $|\lambda_0|\le1$. Substitution of $b_n=-2\lambda_0/(\pi n)$ in (5) leaves
$$
 m-m_0=\frac{\pi}{12n^2}\sum_{j=1}^{n-1} b_j
     +\lambda_0\left(\frac{1}{6n^2}-\frac{1}{12n^3}\right).
$$
The error is at most $1/(3n^2)$ so $1/C_n-1/(3n^2)>0$ for every $n\ge8$. The ratio in (8) tends to one with the stated relative error. On the signed coefficient simplex the norm lower bound follows by summing $|\lambda_j|\le |b_j|+2|\lambda_0|/(\pi j)$. Thus the displayed Lipschitz bound for the quotient is uniform. Also $|p'|\le1$ there, so the claimed midpoint error applies directly to $|p|$ even in cells containing zeros. These facts justify the finite search and the passage to arbitrary precision.

## Independent interval calculation

The supplied checker passed with assertions enabled. I repeated the calculation with Python 3.14.11 and python-flint 0.9.0 at 168 bits. I parsed the decimals as rational numbers, evaluated sines at both ends of each bracket directly, integrated the sine on each original interval using its two cosines, and used Simpson integration for $\xi^2b(\xi)$, which is cubic on each cell. The independent code below reads the data from the working directory.

| Quantity | Approximate value |
|---|---:|
| Maximum absolute nodal $U$ | 1.5213355983344 |
| Maximum absolute nodal $U'$ | 1.9598273961504 |
| Minimum signed bracket value | $1.54881109866515\cdot 10^{-13}$ |
| $E$ | $1.40629555228115\cdot10^{-8}$ |
| $m$ | 0.5037233037224118609 |
| $N$ | 2.2126564985082127910 |
| Lower trial endpoint | 0.08697369912499206282 |
| Upper trial endpoint | 0.08705892272188966625 |

Both final comparisons use cubes before numerical display.

```python
from flint import arb as R,ctx
from fractions import Fraction as F
from pathlib import Path
ctx.prec=168
def r(s):
    a=F(s)
    return R(a.numerator)/a.denominator
D=[list(map(r,s.split())) for s in Path('proposal.txt').read_text('ascii').splitlines()]
n=len(D); assert n==1024
c=D[0][0]
assert c>0 and all(len(x)==2 for x in D[1:])
pi=R.pi(); L=pi*n; e=r('0.0000001')
t=[R(0)]+[i[0] for i in D[1:]]+[L]
w=[R(0)]+[i[1] for i in D[1:]]+[R(0)]
jumps=[(-1)**(k+1) for k in range(n)]
h=[t[k+1]-t[k] for k in range(n)]
v0=-sum(jumps[k]*(1-(t[k+1]+t[k])/(2*L))*h[k] for k in range(n))
assert all(2*e<d<4 for d in h)
us=[];vs=[]
for j,x in enumerate(t):
    du=x*v0-x*x/2; dv=v0-x
    for k in range(1,j):
        y=x-t[k]
        du+=jumps[k]*y*y
        dv+=2*jumps[k]*y
    us.append(abs(du));vs.append(abs(dv))
assert all(max(u,v)<2 for u,v in zip(us,vs))
print('node suprema',max(us),max(vs))
assert 1/L+sum(abs(w[j])*j/n for j in range(1,n))<1
brackets=[]
for k in range(1,n):
    for s in (1,-1):
        x=t[k]+s*e
        y=x/L-1+sum(w[j]*(x*j/n).sin() for j in range(1,n))
        brackets.append(s*jumps[k]*y)
assert all(x>0 for x in brackets)
print('sign lower',min(brackets))
# Directly integrate sine over each original panel.
A=[R(0)]
for j in range(1,n):
    alpha=R(j)/n
    vals=[(alpha*x).cos() for x in t]
    A.append(2/(L*alpha)*sum(jumps[k]*(vals[k]-vals[k+1]) for k in range(n)))
# Shift each old sine coefficient to -c/n.
z=[-c/n + A[j]*(R(n)/j)**2 for j in range(1,n)]
z.append(c/6/n**2-v0-sum(j*a/n for j,a in enumerate(z,1)))
E=sum(abs(x) for x in z)
B=1+E+((2+E)**2/3+(4+E)/6)/(n*n)+c/(12*n**3)
# Simpson is exact for interpolated b(xi) times xi squared.
b=[R(0)]+[n*(w[j]-2/(pi*j)) for j in range(1,n+1)]
m=R(1)/2
for j in range(n):
    mid=R(2*j+1)/2
    m+=pi*(j*j*b[j]+2*mid**2*(b[j]+b[j+1])+(j+1)**2*b[j+1])/(12*n**3)
I=v0+L*sum(w[j]*A[j] for j in range(1,n))/2
N=I+4*n*e**2+r('.4')/(32*n)
assert m>0
print('E m N',E,m,N)
A0=2*(1+R(5).sqrt())/5
lo=r('.042')*((R(n-1)/n)**3*c/B)/(A0*216)
hi=r('.042')*(N/m)/(A0*216)
assert lo > r('.086973699')**3 and hi < r('.087058923')**3
print('endpoints',lo**(R(1)/3),hi**(R(1)/3))
```
