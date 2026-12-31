# Independent audit of the recovery argument for PC-91597

**Verdict.** I found no gap in §§1–3 of [the phase profile](proof.md), SHA-256 `237D017D7858127E5BE95467EAC56CB11E24751470970CE48B22D42FC70B6408`. The conclusions cover the original two-channel supremum and the version with the second channel exactly zero. For the explicit evaluation of the analytic extremum see [the separate audit](audit-extrema.md).

## Scope and prior result

I compared the statement with [Zhang and Cui's original problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/15798) and [gitchw's solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/15974), using the [pinned proof G](https://github.com/gitchw/physics-commons-contributions/blob/451c3867b2ec761375307c9c4d6ebcc3fd0ca12d/pc91597/proof.md). G already gives nonconvergence, the upper limit, a sequence attaining it with exact second moment, and a second sequence with strict separation. The extension uses G's necessary bounds and finite-mode construction. It proves sufficiency for every admissible limiting coefficient, including an outer norm deficit, and derives a limit at every phase. The two-sequence separation in G alone would not determine that limit.

## Checks on the transfer from G

* The factor $2$ in $B_i$ is required. In G §3 the real oscillating trace has limiting range of length $4|F|$ and the permitted interval has length $2d/v_0$. For the inverse the reflected summands in G (11) give the matching upper bound. The factor $w$ in $E(w)$ annihilates the additive $H(0)$ term in the first channel for every corrected polynomial. The outer change of variable $dt=\psi'(\theta)d\theta$ reduces the fifth power in G (8) to the fourth in $B_o$. Division by $(z-z_0)^2$ costs no singular boundary factor.
* In G (11)–(15) any fixed finite real Laurent support works once $N+j>0$ on that support. The order-six zeros at $\pm1$ persist after adding both lower jets and after any fixed upward mode shift. Thus the low Taylor coefficients are recovered and $\mu(\pm1)=0$. The inverse has $f(0)=f(1/2)=0$. Even reflection and extension by zero preserve the Lipschitz bound on the half belt. That bound is a polynomial in $N$ times $U_N=N^{-7}\rho^N$ for fixed support and bounded coefficients. The objective convergence in G (14) is convergence of quadratic forms on this finite space, hence uniform for bounded coefficients.
* With $g_P=G_P(z_0)>0$ the determinant of the limiting three-moment Jacobian in the order $(u,v,\lambda)$ equals $-D_0(z_0)^2g_P$. Indeed the top two equations have no $\lambda$ derivative and the last equation at $u=v=0$ is $\lambda g_P-c\lambda^2 b(G_P)^2=0$. The minus sign follows from $(-1)^{N+1}z_0^{-N}=-\rho^{-N}$. The quadratic coefficient limits are in $C^1$ on bounded sets by polarization. The simple positive root therefore provides exact vanishing of the three jets in G (19), equivalent via G §2 to the exact second channel. Neither this Jacobian nor the finite inverse requires proximity to the zero-winding extremal.

## Limits and admissibility

The outer boundary quotient by $G_*$ has squared norm under $\Pi_o\,dm/m$ equal to $b(G_1)^2/a_0^2$. This controls ordinary $L^2$ since $\Pi_o$ has positive minimum. On the inner circle $G_*$ is bounded away from zero. The damped quotients in §2 belong to annular $H^2$ for each fixed damping parameter. Their trace norms stay bounded by the ratio estimate, so Fatou on both Laurent lists justifies the division even at the two outer zeros. The inner pointwise constraint is a closed convex subset of $L^2$ and thus weakly closed. The evaluation and outer norm bounds give a bounded maximizing sequence. Convex mixing proves concavity of $U$, and the multiplier used to exclude outer slack has real part of its exponent zero on the inner boundary and positive at $z_0$.

For fixed $r$, $A_r/D_0$ is bounded through the closed ring. The inner trace of $Y$ is bounded because $B_i$ has a positive minimum. The Fejér estimate uses uniform continuity of $w$ and positivity of the kernel, without requiring uniform convergence of $Y_i$. Its error can depend on $r$ because the polynomial degree goes to infinity first. The outer multiplier $B_o|D_0|^2$ is bounded at both singular endpoints.

Mixing with $0<t<\min(1,D)$ gives a strict margin in each constraint since $t^2<t$. For each fixed sufficiently accurate approximant the cross term from $D_0z^j$ is a Fourier coefficient of an $L^1$ function by weighted Cauchy–Schwarz. The added term vanishes at the inner boundary in the limit at rate $\sigma^j$, and its value at the pole at rate $\rho^j$. Its outer squared norm supplies exactly the missing amount up to that cross term. Consequently the correction factor tends to one in the indicated successive limits. With mixing held fixed one can choose a single polynomial for which $\lambda_P i(G_P)<d$. For any $d_N\to d>0$ the same polynomial then works for every sufficiently large $N$. Increasing these thresholds along a compact exhaustion gives a recovery sequence for all large $N$, with no uniform inverse estimate in the growing degree. The zero profile covers $a=0$.

Finally $(\rho\sigma)^p=\rho$ and $\beta=9/2-7p$ cancel both powers in the normalization. The map $h\mapsto-\rho z h$ scales the inner bound by $\rho\sigma$, the outer squared norm and the evaluation by $\rho^2$, and has bounded inverse on the ring. Thus (7) has period $\Lambda$. Pointwise convergence along every converging positive multiplier sequence, together with continuity of $U$, rules out failure of uniformity on a compact phase interval by subsequence extraction. The ratios $e_{N-1}/e_N$ stay bounded for large $N$, as needed for the unrestricted cluster set.

## Reproducible finite checks

I reran `python -I -B check.py` and obtained the text in [check_output.txt](check_output.txt), including $[0.815220057339,0.815220057340]$ for the ratio. As a separate exact test of the inverse in G §4 I used $B=w^d(1-w^2)^6$ for $1\le d\le24$. The following Python code computes the kernel coefficients by the differential equation in $w$ and integrates the reconstructed polynomial density termwise. All 1,176 coefficient comparisons and 48 endpoint checks passed. The six leading shift sums in G (15) agreed. These finite tests check algebra and do not establish asymptotic convergence.

```python
from fractions import Fraction as F
from math import comb
def step(u,v,a,b,d):
    return [(a*s+b*t)/d for s,t in zip([F(0)]+u, v+[F(0)]*2)]
P = [[F(1)]]
K = [[F(1)]]
for j in range(48):
    P.append(step(P[j], P[j-1] if j else [], 2*j+1,-j,j+1))
    K.append(step(K[j], K[j-1] if j else [], 2*j-3,4-j,j+1))
cnt = 0
for d in range(1,25):
    b = [F(0)]*49
    for i in range(7):
        b[d+2*i] = F((-1)**i*comb(6,i))
    mu = [F(0)]*(d+9)
    for n in range(4,d+13):
        for i,y in enumerate(P[n-2][2:]):
            mu[i]+=(i+2)*(i+1)*y*(2*n-3)*b[n]/6
    for x in (1,-1):
        assert sum(y*x**j for j,y in enumerate(mu))==0
    moments = [sum(2*y/(j+i+1) for i,y in enumerate(mu) if (i+j)%2==0) for j in range(49)]
    for n,coeff in enumerate(K):
        assert sum(u*v for u,v in zip(coeff,moments))==b[n]
        cnt+=1
a=[sum((-1)**i*comb(6,i)*(k+2*i-2) for i in range(7) if k+2*i>=4) for k in range(-8,3,2)]
print(cnt, 'equalities, 48 endpoint checks;',a)
```
