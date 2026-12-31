# PC-91609 independent review

I compared [the proposed proof](proof.md), SHA-256 `230ED828EA02F2418068EAFD52B8166FAB16FAC2B0779AFA015808F883028E30`, with [issue 15812](https://github.com/OpenRSI-Foundation/physics-commons/issues/15812) and [Zhang and Cui's fixed proof](https://github.com/DelicateNorman/single-mask-resolution/blob/9cd4e41a24df22b436d5e3ced9897aadac59fc22/proof.md), especially §§2–4. I found no unresolved gap in the equality of the two limsups or in the stronger convergence claim in §5. The construction uses the fixed-size score formula before the array-size limit, as the local information criterion requires.

## Simultaneous Fourier step

* The reality reduction preserves each total budget by averaging the two original budgets at opposite frequencies, including at zero. At a shared zero the two real derivatives recover the full squared modulus of the complex derivative. Simple zeros of a real row suffice.
* The unique prime need only divide its own integer. Even when $p_s^2$ divides $k_s$, the gcd with the lcm of the other integers divides $k_s/p_s$. Thus a simultaneous $\lambda_s$ exists. For the auxiliary prime $P_s$, writing $A=k_iq_s$ and $b=b_{is}$ gives $4Ab=1$ modulo $P_s$. Completing the square gives $A(x-2b\nu)^2=Ax^2-\nu x+b\nu^2$. After removing the transform of the base chirp, a mode $a$ therefore gives $e_{P_s}(2b\nu a-ba^2)$. The sign and factor of four agree with (4). The CRT permutes the dual grid, and the additional permutation by $2b$ may depend on the column because the error criterion averages over the entire output.
* For fixed smaller primes and frequencies, each input is piecewise constant on a finite grid. Comparing to a fixed trigonometric polynomial, its discrete mean squared error converges by Riemann integrability. The triangle inequality bounds the difference in output root-mean-square deviations by that input norm. This requires no quadrature rate uniform in the original frequencies. The auxiliary primes can be taken as large as needed after those choices.
* On a slice, changing the coordinate within a single block leaves the label fixed. All other angle terms then contribute one constant phase on that block, even though the same angle is used for all columns. For a retained Fourier point at distance $\delta>0$ from all circular weight boundaries, exactly one positive-weight block has a stationary point. Other increments avoid every integer by a fixed margin for large primes. On the selected block the central mesh is $\sqrt{w_j/m_0}$, and outside the central range the monotone reciprocal-increment estimate costs $O(1/C)$ after normalization. The complete Fresnel integral has modulus one. This also covers a single nonempty weight interval of length one with the seam excluded. The limit inferior of the mean modulus and Parseval give the desired mean-square result without a pointwise bound in the discarded strips.

## Enlargements, rounding and stability

* A prime over the threshold cannot divide $M$ since the selected frequencies have residues $\pm r$ with $r\ne0$. A shared such prime would divide $hM$ for $0<|h|\le2N$. Distinct groups have disjoint positive frequencies. The discarded smooth integers are $o(M)$ for each fixed threshold, permitting a slowly increasing threshold. The weight arrays are fixed up to the stated ordering.
* Each positive frequency gets its own complete $L$-channel block. Its coefficient contains $Z_i(k_iL+b)$, which is periodic in the entire argument. Averaging over a consecutive interval of growing length works for any starting point at fixed $M$. Conjugate rounding, including at zero coefficients, retains a real function.
* For one copied simple zero, in each class modulo $M$ the squared envelope sums to one since its $L$ exponential coefficients are $1/L$ and have distinct residues. The cosine square contributes $M/2$ over the classes. In particular $C_a^2 M/(2q)=2J/(M m_r)$, verifying the normalization in (10). The tail of the squared envelope on spacing $2\pi/M$ is $O(M/R)$. The windows around retained samples are disjoint after $L$ is large at fixed $M,R$, even if the chosen copy centers are extremely close.
* For a direct bound on rounding, write $d$ for any upper bound on degree divided by $q$. On $[-\kappa,\kappa]$ one has $\sup |v|^2\le\kappa^{-1}\int |v|^2+4\kappa\int |v'|^2$ by integrating the fundamental theorem of calculus. Applying this to the rescaled error and its derivative, summing over windows and using Parseval bounds the left side of (12) for the rounding component by
\[
 4\pi\big[(1+d^2)/\kappa+4\kappa(d^2+d^4)\big]\|E\|_2^2 .
\]
Other copies contribute vanishing scaled local norms since $L$ tends to infinity first. The squared slopes lost to the error threshold, divided by $q$, cost at most a constant times $\eta^{-8}\sum\epsilon_*^2/q$. On the remaining intervals the endpoint magnitudes before perturbation are at least $(1-O(\eta))\eta^3 C_a$, exceeding $\eta^4 C_a$. The real signs therefore persist, and the derivative estimate holds throughout the interval containing the new zero. This avoids assuming that complex zeros are stable under arbitrary rounding.
* With arbitrary odd target size, the added channels have total power below $2/L$. The original channels have an additional squared norm error $O(1/L^2)$. One may take $d=3D/2$ uniformly in the preceding estimate. The order of the limits permits taking the lower limit over all target sizes first.

## Independent finite tests

The integer test below includes shared factors and two squared private primes. For (10) I used the rows $1/\sqrt3+\cos v$ and $\sin v/\sqrt3$, having scores $4/3$ and $2/3$. The test isolates the envelope identity with arbitrary labels, without assuming near-flatness of those finite examples. I obtained 142485 exact phase congruences and slope sums $1.8798630563336072$ and $1.8798630563336447$. The latter is a floating-point consistency check.

<details>
<summary>Standard-library Python, run without optimization</summary>

~~~python
from math import acos, cos, sin, pi, sqrt, lcm, isqrt

K, p, P = [18, 50, 14], [3, 5, 7], [3163, 3167, 3169]
H = lcm(*K)
checks = 0
for s, R in enumerate(P):
    assert R > H and all(R % a for a in range(2, isqrt(R)+1))
    lam = next(x for x in range(H) if all(
        x % k == (k//p[i] if i == s else 0) for i,k in enumerate(K)))
    c = (-lam * R - 1) % H + 1
    q = pow(4*c, -1, R)
    for k in K:
        b, rem = divmod(c+lam*R, k)
        assert not rem and (4*k*q*b) % R == 1
        for v in range(R):
            for x in [0, 1, R-1, R//3, R//2]:
                assert (k*q*((x-2*b*v)**2-x*x)+v*x-b*v*v) % R == 0
                checks += 1
print("Chirp phase congruences", checks)

M, L, J = 17, 33, 2
t = acos(-1/sqrt(3))
zeros = [(t,2*pi-t),(0,pi)]
der = [lambda z: -sin(z), lambda z: cos(z)/sqrt(3)]
score = [4/3,2/3]
lhs, rhs = 0., 0.
for r in range(1,(M+1)//2):
    m = 5 + 2*(r%3)
    for l in range(m):
        j, angle = (r+l)%2, (1+r+3*l)/13
        rhs += 2*J*score[j]/(M*m)
        C = 2*sqrt(J*L/(M*m))
        for z in zeros[j]:
            for h in range(M*L):
                u = (z + 2*pi*h)/M - angle
                env = sum(cos(b*u/L) for b in range(-L//2+1,L//2+1))/L
                lhs += (C*env*cos(r*(u+angle))*der[j](z))**2/(M*L)
print("Slope sums", lhs, rhs)
assert abs(lhs-rhs) < 1e-11
~~~

</details>

