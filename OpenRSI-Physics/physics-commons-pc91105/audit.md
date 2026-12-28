# Independent theory review of PC-91105

**Version note, 28 December 2026.** The checksum table below records the audited copy of `check.py` (2,706 bytes). The distributed copy (2,705 bytes) has SHA-256 `4288f6e6101047968520cd86fd77d5f0292f2e67bf12eca2fbfc7c48ab60206a`, as in [SHA256SUMS](SHA256SUMS). Both end in LF. The audited copy has one more LF at the end. The two versions reproduced the same twelve lower bounds and PASS line with CPython 3.14.11. This comparison covers the Python check only. See [the byte comparison](compare_versions.py).

**Verdict, 27 December 2026.** I find the spectral reduction, binary inequalities, analytic factorization and parameter coverage sound. The two positive weak-region tests and the certified comparison on the complement suffice to prove the assertion for all periods and to classify equality. I found no required analytic correction. This is a computer-assisted result. My review concerns the mathematical obligations passed to the numerical verifier. I reran the exact weak-region check and performed a separate interval calculation below. I leave the binary64 implementation audit and reproduction of the full C++ run to the separate verification report.

I compared the stored statement against the live [Physics Commons issue 9729](https://github.com/OpenRSI-Foundation/physics-commons/issues/9729), read both comments and the complete [pinned TeX manuscript of Zhang and Cui](https://github.com/DelicateNorman/harmonic-bath-patterns/blob/cf6ef0da28009a68caa57e9e6ec26cf977227e89/proof.tex), and reviewed the candidate proof alongside `verify.cpp`, `core.hpp`, `coarse.hpp` and `check.py`. The following reasoning uses the notation of the candidate proof.

## 1. Spectral reduction and the equality claim

A useful check on signs is to retain both mixed covariance equations before eliminating $R_*$. Stationarity gives $P_*=XQ_*+\gamma R_*=YQ_*-\gamma R_*$. The noise contraction in the velocity equation is $2\gamma\widehat T(k-l)$ with the conjugated second coordinate. This yields the stated $H$. Taking the diagonal of the inverse transform averages the response over one free ring mode. Reversing the sign of the wave number has no effect on that average. The limit needs only a Riemann sum for each of the finitely many frequencies of the fixed word, since $X,Y\ge\kappa>0$.

The constant mode is preserved. Writing $T=T_{\rm mid}+(T_H-T_C)s/2$ and multiplying the residual by the indicator $(1+s)/2$ leaves the factor $1/4$. In particular the possible nonzero mean of $s$ is included in Parseval. A constant word gives zero input. Alternation and pairing give the claimed pure values of $x=\cos q$.

Both local spin products are either zero or four, even if the period identifies some of the sites. Expanding them gives the moment combinations $1+2C_1+C_2$ and $1+C_1+C_2+C_3$. These are precisely twice the expectations of $x(1+x)$ and $x(1+x)(2x-1)$. Thus the comparison works for either sign of a **single fixed** coefficient $c$ at each physical point. Pointwise optimization of $c$ over frequencies would invalidate this step.

Strict comparison away from $x=-1,0$ forces all spectral weight onto these two values in any equality case. The shift sum $s_i+s_{i+2}$ cancels the paired modes, leaving only $2(-1)^i\widehat s(\pi)$. The binary alphabet forces this coefficient to be zero or of unit absolute value. The first case gives $s_{i+2}=-s_i$ and the second gives exact alternation. Any period incompatible with the corresponding recurrence is automatically excluded. This also handles the case when the two candidates tie.

## 2. The spectral factor and its branch

Take $q=\arccos x$ in $[0,\pi]$ by symmetry. With $X_\pm=X(\theta\pm q/2)$ one obtains

$$
X_++X_-=2DV,\qquad
(X_+-X_-)^2=8(a+b)^2(1-t^2)(\alpha+\beta t)^2 .
$$

This fixes both the factor of eight in $Q$ and the scale of $\lambda$. Since $1-vx-u c_q\ge1-z>0$, the discriminant defining $f^2$ is positive and selecting the larger root gives $f>d\ge0$. Also $C\ge 1-v-u/2>0$. The identity $\beta d=\alpha j$ holds including $p=1$ and $x=\pm1$. For $G>0$ the residual is strictly increasing in $G^2$ beyond $\max(P,Q)$, starting negative and tending to infinity. No division by $P-Q$ occurs.

Here is a direct check of the Fejér–Riesz factorization. Subtract $Z$ from the proposed sum of squares and divide formally by $1-t^2$. The quadratic and linear coefficients vanish by $G^2=Y^2+\beta^2$ and $GH_0=\alpha\beta-\lambda Yd$. For the constant term use

$$
H_0^2-\alpha^2=-r(Y+\lambda j)^2+\lambda^2d^2.
$$

The remainder is $(Y-\lambda f)^2-\lambda^2 C-r(Y+\lambda j)^2$. It vanishes by the larger-root equation. This calculation is a polynomial identity and also covers $t=\pm1$.

In ascending powers of $\xi$ the factor has coefficients

$$
\left(\frac{Y+G}4,\ \frac{H_0-\lambda d}2,\
\lambda f-\frac Y2,\ -\frac{H_0+\lambda d}2,\ \frac{Y-G}4\right).
$$

Positive modulus on the circle alone would not justify taking its constant coefficient in the logarithmic average. The proposed homotopy supplies the missing zero count. Scaling $\alpha,\beta$ together preserves their relation to $d,j$, and the positive root remains continuous. After both vanish one may reduce $z$ to zero. The lower bound $\lambda^2(1-z)>0$ persists along the homotopy. At the endpoint $G=Y=2\lambda$, $d=H_0=0$, $f=1$, so the polynomial is exactly $\lambda$. Loss of leading degree cannot change the zero count inside the disk without a boundary zero. This proves the required outer property.

Differentiating the log average is valid locally at each $\lambda>0$ by compactness of the circle and positivity. Since $G' = YY'/G$, one gets $h=\lambda Y'/G$. In the implicit differentiation the useful identity is $2WF+2(1-r)WF_r=T^2$, obtained using $(f+j)^2=C+R$. Together with $dr/dY=-2rw/Y$ this reproduces (4). In particular $x=1$ gives $P=Q=0$ and $h=1$. The response formulas used by divided differences contain $(1+x)$ and $P,Q$ directly, so derivatives at repeated nodes do not involve singular derivatives of $\sqrt P$ or $\sqrt Q$.

## 3. What the C++ tests have to certify

Every allowed spring and friction choice gives $0<p\le1$, $0<z<1$ and finite $\lambda>0$. The first chart uses $\lambda\le1$, the second uses $\lambda\ge1$. For the second chart divide (3) by $\lambda$ and write $s=\lambda^{-2}$. Then

$$
1-h=(1-\sqrt w)+\sqrt w\,\frac{rwT^2}{\Delta},
\qquad 1-\sqrt w=\frac{sQ}{\tau(1+\sqrt w)}.
$$

This gives the negative rescaled expression in `Data::value`. The changes of scale in both charts are increasing affine transformations at fixed physical parameters. The 16 initial $p$ intervals have the prescribed thresholds among their endpoints. At shared boundaries one may take every frequency from the same side. The alternative weak-region argument concerns the whole frequency cylinder, so it cannot change $c$ for a subset of the frequencies. The excluded faces $p=0$, $z=0,1$ and $s=0$ require no physical limit theorem. The face $p=1$ and both angular endpoints are included.

In the unsquared residual, positive $\tau-Q_0$ and a zero force $1-r>0$. In the squared residual a positive $1-r$ and a zero force $\tau-Q_0>0$ and the correct sign after taking square roots. Both deductions use $\ell F>0$ at physical points. The tube test with a positive derivative lower bound supplies a genuine sign bracket around the predictor separately for each physical tuple. Derivative formulas in the proof follow from $r'=-r/\tau$ at fixed parameters.

For the off-diagonal entries of the divided-difference matrices, changing just $\tau_{ij}$ by a unit changes $r_{ij}$ by $-r_i/\tau_j$ because the division solves $r\tau=P_0$. The product order $rR$ and $rj$ consequently places $R_j,j(x_j)$ on the right, exactly as in `jet`. The square-root operation contributes the reciprocal of the sum of the two diagonal roots. Substitution into each residual gives the two stated coefficients for the unknown entry. Lower superdiagonals stay unchanged, which permits the staged triangular solve. When using the squared equation for a mixture of diagonal branch tests, all true diagonal roots still satisfy that equation.

The face divisions in rules 3–6 have nonnegative divisors $1+x$ or $x^2$. For the negative branch $g_c=c(x-x^2-2x^3)$, so the rule 4 quotient is $L[0,0,x]+c(1+2x)$. For the interpolated reference $U=B+x^2(A-B)$ one has $U-A=(1-x^2)(B-A)$, giving rule 5. At a zero divisor the undivided inequality holds by evaluation. When the sign of $c$ is uncertain both tests are required. The formulas in `Job::pass` follow these conditions. The extra strict comparisons are sufficient even when different leaves use different references $U\ge\min(A,B)$.

For the additional estimates in `coarse.hpp` I checked the following potentially delicate cases.

- At the negative endpoint, $z=1$ gives $V\ge3p/4+(49/32)t^2$ in the specified corner. At $z=0$ the required $p/2+(4/5)t^2$ is at most $0.8625$. Interpolation is valid and the numerator bound gives the stated $K$.
- At the positive endpoint $V\ge(1-t^2)/2$ gives $\langle D_t\rangle\le2P+Q$. On $t\le0$, $V\ge1-z+zp\ge p$. For $p<1/4$ and $x\ge1/2$ the root $t_0$ has $|t_0|<0.1$, and the interval of radius $1/2$ stays inside the integration range. The density bound and the arctangent estimate give the stated lower bound with $0.31<1/\pi$.
- Raising $P,Q,f,j,C,R,\ell$ separately can only move the first-chart root upward on the physical branch. When lower auxiliary data reach $\ell=0$, the trivial bound $\max(P,Q)$ remains valid. The inverse response uses $T/F=1+(1-r)j/F$. All substitutions in its upper estimate have the correct inequality direction for nonnegative input data.

## 4. The weak cylinder and the bond proof

The first two bond types generate the correct comparison through distance two. At distance three, expanding the parity indicator gives $1-3\Pr(e_i=1)+4t_*+2\Pr(e_i=e_{i+2}=1)-4\Pr(111)$, while the reference has mean $1-\Pr(e_i=1)$. This gives the claimed signed difference. The remaining union bound and the positivity of each $K_n$ lead to the two sufficient strict inequalities. Positivity of the coefficients follows from the nonnegative finite-ring velocity variance with just one noisy site, then passage to the Riemann limit. If both penalties vanish, stationarity around the word makes $e_i=e_{i+2}$ everywhere and forbids successive ones. This excludes all other ties.

For the series in the weak cylinder the absolute Fourier norm of each $U$ equals one. The ratio bound is $z+2s$. The mixed coefficient at degree four is $z^2/2+3s$, coming from $-(U^2-U'^2)^2/4$ and $(U-U')^4/2$ respectively. A surviving diagonal frequency $n$ obeys $|n|\le d$ since a term of degree $d$ must supply frequency $n$ in both arguments and each factor supplies at most two. Thus the omitted weighted terms are bounded by $8\sum_{k\ge10}(k+1)(3/16)^k$. Terms without $s$ in this tail contain at least two powers of $z$. Retaining $s/S_0$ or $z^2/Z_0^2$ in the respective groups therefore gives a strict margin even as both parameters tend to zero. I ran `python -B check.py` under Python 3.14.11 and reproduced all four rows of the positive rational bounds.

## 5. Independent response check with a rigorous integration error

I chose $G^2>\max(P,Q)$ first and recovered $\lambda$ from (3). This avoids using the verifier's implicit root solver. The following test compares (4) with the original ring multiplier in unshifted angular coordinates. It includes $b=0$, $x=\pm1$, the coalescence $P=Q>0$ in both charts, the two coefficient thresholds, the weak region and both angular corners.

Set $M=\lambda^2(1+z)+(\sqrt P+\sqrt Q)^2$ and $\rho=1-\lambda^2(1-z)/M$. The integrand $A/Z$ with $A=\lambda^2V$ is bounded by one and $0\le1-Z/M\le\rho$. The first $n$ terms of $(A/M)\sum_{j\ge0}(1-Z/M)^j$ have trigonometric degree at most $4n-2$. Their continuous mean equals their mean on any equally spaced grid of size $N=4n$. The pointwise remainder is $(A/Z)(1-Z/M)^n\in[0,\rho^n]$, so the two means of the full integrand differ by at most $\rho^n$. Shifting the grid by $q/2$ leaves this bound unchanged.

With Python 3.14.11 and `python-flint` 0.9.0 all ten checks gave error bounds below $10^{-34}$ including quadrature and arithmetic errors. The code prints floating-point values for display only. These checks are supplementary to the proof over the continuum.

```python
from flint import arb as B, ctx
ctx.prec = 160
N = 16384
pi = B.pi()
cases = [
    (1, 1, 1, 2, -1, 1, 3),
    (1, 1, 1, 2, 1, 1, 1),
    (2, 3, 1, 2, -1, 2, 3),
    (2, 3, 1, 2, -1, 2, 8),
    (9, 16, 1, 8, 0, 1, 6),
    (11, 16, 1, 8, 0, 1, 160),
    (2, 5, 1, 2, 1, 40, 6),
    (1, 12, 1, 3, -15, 16, 3),
    (1, 6, 1, 4, 7, 8, 4),
    (7, 10, 9, 10, 2, 5, 9)]
for a,b,c,d,e,g,G2 in cases:
    p,z,x,G2 = B(a)/b,B(c)/d,B(e)/g,B(G2)
    u,v = p*z,(1-p)*z
    P,Q = p*p*(1-x),8*(1-p)**2*(1-x*x)
    S = 1-v*x
    f2 = (S+(S*S-u*u*(1+x)/2).sqrt())/2
    f = f2.sqrt()
    j = v*(1+x)/f
    r,w = P/G2,1-Q/G2
    W = (f2+2*v*x+r*(2*v+j*j)).sqrt()
    F = f+r*j+W
    l = (1-r)*(G2-Q).sqrt()/F
    gap = (1-r)*W*F+r*w*(f+j+W)**2
    h = l*F*F*W/(G2.sqrt()*gap)
    M = l*l*(1+z)+(P.sqrt()+Q.sqrt())**2
    tail = (1-l*l*(1-z)/M)**(N//4)
    q = x.acos()
    def X(k):
        return 1-u*k.cos()-v*(2*k).cos()
    total = B(0)
    for n in range(N):
        k = 2*pi*n/N
        A,Bb = X(k),X(k+q)
        total += l*l*(A+Bb)/(l*l*(A+Bb)+(A-Bb)*(A-Bb)/(z*z))
    error = abs(total/N-h)+tail
    print(float(l),float(h),float(error))
    assert error < B("1e-34")
    if l > 1:
        s = 1/(l*l)
        upper = -(Q/(1+w.sqrt())+P*w*w.sqrt()*(f+j+W)**2/gap)/(s*G2)
        assert abs(1+s*upper-h) < B("1e-34")
```

## 6. Related work and scope of the search

The [earlier note](https://github.com/DelicateNorman/harmonic-bath-patterns/blob/cf6ef0da28009a68caa57e9e6ec26cf977227e89/proof.tex) already supplies the covariance and bond reductions, an asymptotic weak-spring theorem and an all-period result on one parameter slice. I verified the cited passages of [Bonetto, Lebowitz and Lukkarinen](https://arxiv.org/pdf/math-ph/0307035) on stationary covariance and reservoir input, and [Kalantar, Agarwalla and Segal](https://arxiv.org/pdf/2103.00046) on multi-reservoir current. Those papers address different optimization settings. The candidate's all-parameter proof uses its own comparison and certificates.

I searched the Physics Commons repository for `PC-91105`, `PC-091105`, `harmonic-bath-patterns`, the combined terms `alternating` and `paired baths`, `harmonic chain` and `heat input`, and the quoted switch value `0.94328379892982492`. The only relevant hit was the original proposal. The two issue comments covered intake and acceptance of the question. Web and arXiv searches also covered alternating temperatures, harmonic chains with Langevin reservoirs, periodic bath arrangements, heat-flux maximization, binary spin correlations and competing interactions. I identified no earlier solution of the full stated optimization in the examined results. This is a scoped search and cannot establish global priority.

# Independent code review of PC-91105

**Finding.** I found no blocking error in the four reviewed files. The two verifiers cover the claimed parameter ranges under the floating-point assumptions in Section 5 of the proof. I independently reproduced the full serial verification and the rational table. An additional run with larger error allowances, exact subdivision-volume checks and undefined-behavior instrumentation also passed. This review is a code and mathematical audit, without a formal proof assistant or a verified compiler.

## Scope and fixed inputs

27 December 2026, approximately 05:53–05:58 UTC. I compared the files against [the original problem, issue 9729](https://github.com/OpenRSI-Foundation/physics-commons/issues/9729) and the accompanying proof. The requirement includes arbitrary finite periods, arbitrary hot fractions and all physical parameter choices, including zero second-neighbor stiffness. The audited files had these SHA-256 digests before and after the runs.

| File | SHA-256 |
|---|---|
| `verify.cpp` | `f97029e5f0db1a55716a5849141abe63d4160c4cd87e96ef2bc7ea5cffc7032c` |
| `core.hpp` | `7a5ac68bc4d2186728f57e402b390ecd4342db93993f1320bbdb9a7de0cdb44b` |
| `coarse.hpp` | `b53b9814fcbd475086fe2b9f4235514c4bfdf73a54d09113748d250bf5c69ebf` |
| `check.py` | `f87f54b4b61227834d33bae500ea92bf184350ff25f6415c46351242263dc739` |

The comparison is over the continuous frequency variable. The two spin-product inequalities in Section 2, together with the single choice of the coefficient for the whole frequency interval at any fixed physical point, are important here. Allowing the coefficient to vary between leaves in frequency would not justify averaging. The code only varies the comparison benchmark in that way. That benchmark is either a candidate value or their convex combination. On a threshold shared by adjacent closed boxes, either side supplies its own full frequency verification. The weak cylinder has an independent proof.

## Exhaustion and reproduction

I compiled a copy on x86-64 with GCC 13.3.0, disabling OpenMP to exercise a different scheduling choice.

```sh
g++ -std=c++17 -O2 -fno-fast-math -ffp-contract=off -fno-math-errno \
    -Wall -Wextra -Wpedantic -Wuninitialized -Wshadow -Wconversion verify.cpp -o ref
./ref
python -B check.py
```

The compiler reported the ignored OpenMP pragma and a local variable named `ok` shadowing the region status. The latter controls only the attempted setup of one box. Failure there triggers subdivision. The separate region flag records exhaustion or a threshold error, and a failed region propagates to the exit status. The serial C++ process exited zero with all 32 regions closed, maximum depth 31, 915,338 attempted tests and 460,481 leaves. The counts by rule were

```text
0      1       2      3      4      5      6
248    235833  25810  96435  33265  42794  26096
```

In `verify.cpp`, lines 61–84 and 86–106, each chart starts with sixteen dyadic slabs. Each split retains both children. The parent has been passed by value and the first recursive call cannot mutate the local box for the second call. The smallest possible half-width in the accepted depth range is at least 2^(-50), and the coordinates have magnitude at most one. Even the split just before a depth-cap error fits exactly in binary64. Thus comparison with the thresholds and the weak cylinder boundaries uses exact endpoints. The heuristic dimension scores do not discharge boxes. Both count and depth exhaustion cause failure.

For a separate stress run I changed the **copy only**, from relative inflation 1e-14 to 8e-14 and absolute floor 1e-100 to 1e-80. The copy checked that the x86 MXCSR flags for flush-to-zero and denormals-are-zero were off in each worker. At every leaf of depth d it required the product of the four half-widths to equal 2^(-7-d) and credited integer weight 2^(45-d) to that slab. Every slab accumulated exactly 2^45. The interval split argument above also excludes overlaps except at faces. Rule 0 appeared only in slabs 25 and 26. Its total volumes within those slabs accounted respectively for 83/128 and 25/512 of their intersections with the weak cylinder. Other rules can already certify boxes meeting that cylinder. Thus a larger Python coverage than the delegated subset is expected.

The stress build used `-O3 -fno-fast-math -ffp-contract=off -fno-math-errno -fopenmp -fsanitize=undefined -fno-sanitize-recover=undefined` with two OpenMP threads. It exited zero with the same test, depth and leaf counts. These tests are safeguards against implementation mistakes. The error analysis below remains necessary for a proof.

## Floating-point enclosures

I checked the operations in `core.hpp`, lines 13–60, using unit roundoff u = 2^(-53). For the stated compilation model the stored E exceeds 89u and the stored 1+E equals 1+90u. Exact rational evaluation gives (1-u)^(-40)-1 < 41u. Several details matter.

- The four coefficient magnitudes and the previous error are combined by nonnegative additions. The inflation in `w()` more than covers those roundings. The endpoint expressions have a further allowance proportional to the absolute center, so cancellation in either signed endpoint does not cost the enclosure.
- Addition can charge roundoff relative to the **computed** sums using u/(1-u) away from underflow. In multiplication a slope is a sum of two products. Their absolute roundoff, together with center rounding, is bounded by 4u times the product of the two magnitude bounds. The independent first-order errors and all second-order products are charged separately.
- For a positive center a, a certified lower bound l and total input radius r, the reciprocal remainder is bounded by r²/(a² l). The square-root remainder is bounded by r²/[2 sqrt(a) (sqrt(a)+sqrt(l))²]. Both formulas also charge the old unstructured error through the first derivative. Positivity of the lower bound gives r<a, so the sums of the new exact slope magnitudes are at most 1/a and sqrt(a)/2 respectively. The extra E times the new center magnitude covers the rounded centers and slopes. The positive expressions computing the remainders have ample room within the 40-factor allowance even counting repeated factors from squaring.
- The positive lower guard of 1e-30 and magnitude guard of 1e30 bound all amplifications within one arithmetic operation. For example, the reciprocal remainder has only three inverse factors multiplying a squared radius. Even allowing amplification by 1e150 on a subnormal absolute error 2^(-1074), the result is below 1e-170. The 1e-100 floor leaves substantial room for these terms.
- Invalid affine operands propagate to unbounded endpoints. Positive tests cannot be discharged by such endpoints. In the fallback code, replacing a failed lower estimate of an analytically nonnegative datum by zero is conservative. The floating trial bisections merely propose candidates. Their accepted bounds require enclosure checks.

Fast math, reassociation, contraction, unverified elementary operations or a nonstandard rounding environment would require a fresh justification. The build options and run-time assumptions are part of this result.

## Root and comparison logic

The two residual tests in `core.hpp`, lines 97–132, certify an entire tube. At its affine predictor the residual magnitude is bounded by the computed upper estimate. The derivative is enclosed on the larger tube and the strict product comparison gives opposite signs across the tube for each parameter. The unsquared test requires a positive square-root argument. The squared test requires 1-r positive. At an actual zero on the physical domain the other required sign then follows from the equation with positive right-hand side. This excludes an extraneous branch. The predictor quality and which trial tube succeeds affect running time only.

The upper triangular divisions solve for a right quotient, and the square roots solve the increasing superdiagonals. The coefficient of a fresh implicit entry in r is minus the left diagonal r divided by the right diagonal root. In F this is multiplied by the right diagonal j plus the right diagonal R divided by the sum of the two diagonal W values. This order agrees with the products in the code. Substituting in each residual gives the two divisors used in lines 203–205. The repeated-node identities therefore invoke derivatives directly, including at x=0 and x=-1. The comparisons in `verify.cpp`, lines 26–52, implement the six rules of Section 5. In particular the negative-coefficient second divided-difference correction is D2+c(1+2x). An uncertain coefficient sign requires both comparisons.

For `coarse.hpp` I checked the factors of two in the endpoint bounds, including the half-circle restriction and the density bound in the short interval about the zero of the numerator. The binary64 literal 0.31 is just below the rational 31/100. Doubling the maximum in the negative endpoint estimate is an exact power-of-two scaling at the magnitudes in use. For the monotonicity bound, raising any of the auxiliary data raises the admissible lower endpoint of the root or decreases its residual at fixed root parameter. The two bisections are followed by sign validation or a conservative fallback. The final estimate uses an upper bound for the reciprocal response, with positive denominators checked through the affine operations.

## Exact weak-region calculation

CPython 3.14.11 reproduced all twelve lower bounds in the manuscript. I checked the geometric ratio z+2s, the respective weights 1, -3 and 1, 2-n, and the factor 2/s in the normalized series. The lowest diagonal contribution at index 3 needs two factors of each angular variable. At degree four the relevant coefficient is z²/2+3s multiplying the difference of the squared third and twice the squared fourth Fourier coefficients of U². Terms of larger degree without s have at least three powers of z. Terms containing s can be charged after removing one s. Degree greater than 20 implies j+k at least 10, so the stated geometric tail with linear weight covers the omitted terms. Charging the full tail separately to both lower coefficients is conservative. The divisions producing the interval bounds in `check.py` act on fractions, and the printed floors are taken after exact evaluation.

I also recomputed an independent bound by counting signed walks. For degree d with r unit steps and d-r double steps, the multiplicity at displacement n is

$$
\binom{d}{r}\sum_{k=-(d-r)}^{d-r} B(d-r,k) B(r,n-2k),
\qquad B(a,b)=\binom a{(a+b)/2},
$$

where an invalid binomial index gives zero. The Fourier term is the multiplicity times $p^r(1-p)^{d-r}/2^d$. For each pair of series powers I grouped both angular walks by their **total** number of unit steps before bounding each signed monomial on the p interval. This uses different cancellation from the interval recurrence in `check.py`. With the same degree cutoff and tail bound, the alternative lower bounds, floored in units of 1e-6, were

| Slab | First functional | Second, z² coefficient | Second, s coefficient |
|---|---:|---:|---:|
|18|148151|3835|21685|
|19|165821|4097|23171|
|20|184448|4140|23429|
|21|204014|3995|22640|

All are positive. The independent recalculation and stress build are supplementary checks. The fixed files above suffice for reproducing the proof's own numerical certificates.

## Response to review

The revised proof specifies the frequency representative, normalization of the squared difference, factorization residual and floating-point conditions. Both parts of the verification were run again. The additional angular and stress tests are supplementary. The reviewed proof.md is included under the name solution.md.
