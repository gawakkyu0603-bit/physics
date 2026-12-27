The manuscript proof.md is distributed as solution.md with its reviewed hash.

# Independent audit of PC-91127

Reviewed on 2026-12-27 at 07:15–07:18 UTC. Scope is [Issue 9794](https://github.com/OpenRSI-Foundation/physics-commons/issues/9794), the [pinned proposal](https://github.com/DelicateNorman/collider-moments/blob/78f9b09d98670250da00a6ae1eddb91ffccba473/proof.md), and the two local files below.

| File | SHA-256 |
| --- | --- |
| `proof.md` | `1ABCFBAA06110CD87C73DAA3E7B25764AF0735CD32D0653AF8D9B2D66CB1F99D` |
| `check.py` | `F80E4B0873B8ED2F1614B658B3F72B1E714BA066910475961F3FD6C94D2B91A9` |

**Verdict.** No mandatory mathematical correction found. The arguments give both bounds for each fixed $0<\tau<\log(3+\sqrt8)$, including $\tau=\log 2$. I independently recovered the stated decimal enclosure. The reference to [Magnússon, Sigurðsson and Snorrason, Section 3](https://arxiv.org/pdf/2306.02486v3#page=7) provides appropriate background for the weighted construction. The argument in Section 4 proves its own estimate for the varying target.

## 1. Scope of the result

The proposal already gives the modulus and dual formula, the rescaled entire-function obstruction and the full-precision regime. Proposal Section 10 extends a capped boundary bound into the slit disk. The new step here is the joined growth function on the entire plane, with an interior arc of equality in the circle constraint and a compatible sign of the radial jump. Section 4 proves attainability on the slow side. I did not need the proposal's finite-order certificates.

On the positive axis $|1+i\sinh(\pi y)|=\cosh(\pi y)$, so the two gamma moduli give exactly $A(y)$. All gamma arguments avoid poles on the real compact interval used in the cutoff and hence in a sufficiently small complex neighborhood. The convex difference body in the dual calculation has a positive height separator coefficient by strict separation and inclusion of the origin. Centering the residual by a free constant gives the factor two. The push-forward weights for the $k$th moment are $\binom{k}{j}b^{k-j}(1-b)^j$, including $j=0$, so no moment tolerance is relaxed. Carathéodory's theorem applies at each fixed $N$ before $b\to0$.

## 2. Complex branches and contact

The radial slit joins zero to the boundary, leaving a simply connected domain. At zero the integrable $|z|^{-1/2}$ singularity gives a common limit on the banks, by an arc of length at most $2\pi |z|$. Outside, the derivative after subtracting $1/z$ has zero period. Both choices of additive real constant are thereby legitimate.

Here is an independent boundary check. For $0<\theta<\pi$ put $s=\sin(\theta/2)$ and $q=\eta/s$. The radial approach from within sends the radicand of $R$ to $1-q^2$ from above. The factor $\sqrt{-z}/(1-z)$ tends to $1/(2s)$. Consequently the traces of (6) are

$$
 \begin{aligned}
 H_i=H_o&=\tfrac12(\sqrt{1+q}-i\sqrt{q-1}),&&q>1,\\
 H_o,H_i&=\tfrac12(\sqrt{1+q}\ \pm\sqrt{1-q}),&&q\le1 .
 \end{aligned}
$$

The plus sign is exterior. This proves matching of tangential derivatives, a nonnegative jump $\sqrt{1-q}$ on the contact arc and strictly increasing boundary height on the upper noncontact arc. There is no jump at either contact endpoint. Conjugation handles the other side. Around $1$ one can reach the slit from each side along a small circle crossing only the noncontact part of the unit circle. Integration costs $O(\sqrt{|z-1|})$. The radial and normal derivative bounds imply vanishing endpoint fluxes in distributional integration by parts. In particular there are no omitted point masses. The opposite normal derivatives on the slit give the factor $2\sigma$.

As another check, for $\mu=\Delta V/(2\pi)$ the Cauchy transform recovers $H(z)=\int z/(z-\zeta)\,d\mu(\zeta)$ off the two cuts, by integrating the jumps of $H/z$ and using its decay at infinity. The first two exterior expansion terms require $\int d\mu=1$ and $\int\zeta\,d\mu=\eta^2/2$. I tested these and the transform at $z=-1/2,-2,1/2+i/4,1+i$ by midpoint quadrature with 16,384 equal panels on each component. For reproduction the interval substitution $x=\sin^2 t$, $0<t<\pi/2$, gives density
$$
 \frac{2\eta}{\pi}
 \sqrt{\frac{2}{\cos^2 t+\sqrt{\cos^4 t+4\eta^2\sin^2 t}}}\,dt.
$$
For the upper arc use $\theta=\theta_0+(\pi-\theta_0)u^2$, $\theta_0=2\arcsin\eta$, $0<u<1$, and density $\sqrt{1-q}\,d\theta/(2\pi)$, reflected for the lower arc. The largest absolute discrepancy over the six checks and $\eta\in\{0.001,0.125,0.43574412650262323,0.75,0.9999\}$ was below $6.3\cdot10^{-10}$ in double precision. This is a diagnostic only.

## 3. Lower and upper bounds

The difference $\log|p_N|-NV$ is bounded above near infinity for each $N$ and subharmonic away from the two cuts. Extension at infinity is what avoids any $N$-dependent loss of the constant in (9). The local bound after rescaling has the same constant for each fixed $w$ in the entire limit. The frequency test can therefore use arbitrarily large Jensen circles **after** taking that limit. Choosing the center at a real extremum prevents a zero at the center. A limiting objective strictly below $2A$ would force strict sign alternation and hence the impossible slope inequality. Substitution of $x\omega=Y/2$ into the quartic relation for $x\sigma$ gives precisely (2). As $\eta\uparrow1$ it gives $Y^2=(1+\sqrt{17})/2$, in agreement with the proposal at the upper precision boundary.

For the upper bound, the comparison (8) is valid because the Green function on the circle is at most $\tau_*$ and the difference grows to positive infinity. For $r=|z-1|$ small it gives $V\ge c|\operatorname{Im}z|/\sqrt r$, including points outside the disk. This controls the entire right edge of the cutoff rectangle. The remaining compact interval admits a uniform strict slope margin for a fixed $\alpha<1$. Its choice precedes $N\to\infty$ and can depend on $a$.

The Taylor cutoff leaves exactly $(iv)^4\chi^{(5)}(x)/(2\cdot4!)$ before multiplication by $\xi$ and the holomorphic factor, plus a term supported where $|v|$ stays away from zero. Thus (11) holds. The weighted adjoint identity is valid on test functions and the log correction in $\Phi$ gives the required strictly positive curvature everywhere. No boundary assumption on a global primitive of the data is needed. The mollification changes the exponent by $O(N^{-1})$. For an entire representative the radial integrability test at infinity is $2k-2\alpha N-3<-1$, giving the stated degree bound even at integer $\alpha N$.

On disks of radius $N^{-2}$ the local variation of the exponent is bounded by the global half-Hölder estimate. Converting the weighted norm to an area average costs $O(N^2)$ on $E$. The error from $u_N$ is then $O(N^{-2})$. The separate $O(N^{-1})$ variation of $F_N$ allows the mean-value identity for the holomorphic difference, so one never assumes a pointwise mean-value property of $u_N$. On the unit circle the same estimate costs $O(N^2 e^{\alpha\tau N})$, which still gives a vanishing penalty after summing all $N$ coefficients. Only then are real parts taken and $b$ moved to the threshold. These orders of limits give the claimed sharp value without any uniformity assumption at $x_c$.

## 4. Independent decimal check

I ran `python -B check.py` and reproduced its three intervals. To avoid relying on its differential recurrence, integrate the noncontact angular derivative in Section 2 of this audit. Substituting $s=\eta\sin^2t$ yields
$$
 T(\eta)=2\eta\int_0^{\pi/2}
 \frac{\cos^2t}{\sqrt{1-\eta^2\sin^4t}}\,dt,\qquad
 \frac{2T(\eta)}{\pi\eta}
 =\sum_{j\ge0}\frac{\binom{2j}{j}\binom{4j}{2j}}{(2j+1)64^j}\eta^{2j}.
$$
The second formula follows by the binomial expansion and the even sine moments. Each coefficient is at most one. I used the alternate identities $\pi=4(\arctan(1/2)+\arctan(1/3))$, $\log 2=\sum_{k\ge1}2^{-k}/k$ and $2Y/\sinh(\pi Y)=4Y/(e^{\pi Y}-e^{-\pi Y})$. The exponential tail below is bounded by twice its first omitted majorant because $x<5$. The following standalone exact check passed with assertions enabled.

```python
from math import comb, factorial
from fractions import Fraction as Q
def atan(q, n):
    return sum(Q((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(n))
p, P = (4*(atan(2, m)+atan(3, m)) for m in (68, 69))
l = sum(Q(1, k*2**k) for k in range(1, 152))
L = l + Q(1, 2**151)
def S(h):
    return sum(Q(comb(2*j, j)*comb(4*j, 2*j), (2*j+1)*64**j)*h**(2*j) for j in range(52))
a, b = Q("0.435744126502623246867268"), Q("0.435744126502623246867269")
assert P*a*(S(a)+a**104/(1-a*a))/2 < l < L < p*b*S(b)/2
y, Y = Q("1.3146292600769106952998"), Q("1.3146292600769106953000")
assert (y*y-1)**2*(y*y+4) < 16*a*a < 16*b*b < (Y*Y-1)**2*(Y*Y+4)
def E(x):
    assert 0 < x < 5
    return sum(x**k/factorial(k) for k in range(77))
d, D = E(p*y), E(P*Y)+Q(2*5**77,factorial(77))
assert Q("0.08459146592637892455") < 4*y/(D-1/D) < 4*Y/(d-1/d) < Q("0.08459146592637892456")
print("independent rational bounds passed")
```
