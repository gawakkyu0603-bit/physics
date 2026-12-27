The reviewed proof.md is distributed as solution.md with the same SHA-256.

# Independent audit of PC-91124

2026-12-27, 07:34–07:37 UTC. Scope is [Issue 9731](https://github.com/OpenRSI-Foundation/physics-commons/issues/9731), the [pinned proposal](https://github.com/DelicateNorman/axion-magnet-edge/blob/afc068073f0e0ff7e82eb42cfd788183aa5c93cc/proof.tex) and the following local files.

| File | SHA-256 |
| --- | --- |
| `proof.md` | `3B62CC3D43AA0151485F4D5793C2D472D57AC414AAC1700B4F026C7B2B702F09` |
| `check.py` | `0804D5ADB9D72EF2CE78CF475955CD49AF4D590826C91E34AFB2894A41DC2DC7` |

**Verdict.** No mandatory mathematical correction found. The conclusion gives a single smooth real field at each sufficiently large real length with the required continuous floor, $O(L^{-1/2})$ peak and $O(L^{-1})$ energy excess. The existence of a common constant follows by taking the larger implied constant. The proposal's page 3 constructs controls with the required power and energy without a uniform peak bound. Page 6 explicitly raises phase freedom. The present argument estimates the field after prescribing the complex amplitude, which addresses that missing bound. I did not audit optimality of the coefficient of $L^{-1}$, which is outside this question.

## 1. Frequency cutoff and edge floor

On the positive band $\phi'$ ranges from $3/8$ to $5/8$, leaving fixed clearance from both ends of the multiplier plateau after reversing the sign. In the convolution the tangent factor is $e^{i\phi'(k)y}$ with multiplier $\psi(-\phi'(k))$. The cutoff derivative is supported where one summand of $W$ is at least $1/2$. The rational weight obeys $1+x^2\le2(1+(x-t)^2)(1+t^2)$, giving the required translate bound. The phase remainder is at most $y^2/(8L)$. These estimates are uniform with $L$ large after $M,R$ have been chosen. This order of choices lets the positive margin absorb both the convolution error and the reflected tail.

Reflection with conjugation preserves the Fourier half-line exactly. Support separation controls the tails on either side, while the finite interval and the integral of $W$ give the $L^1$ bound in (1). The margin is pointwise, including the four endpoints. The upper bound $9/10$ leaves a fixed positive gap in $1-|b|^2$.

## 2. Inverse construction and energy

I checked the projections and the two symmetries using the stated Fourier convention.

* The compressed row operator $g\mapsto P_-(gJ)$ is self-adjoint on the negative Hardy space and its quadratic form is $\int gJg^*$. The determinant is one and the trace is $d+1$, uniformly bounded, so the inverse bound holds on the full space of rows. Applying $P_-$ to an inhomogeneous jump first bounds the minus error, then the full jump bounds the plus error. Smoothness in $z$ follows by ordinary differentiation of a bounded inverse. All polynomial moments of $J-I$ are bounded and square integrable for fixed $L$ because the off-diagonal factor contains $b$ and $|a|$ is bounded below.
* Reflection and conjugation together preserve the Hardy signs. Conjugation alone exchanges them and $S\bar J S^{-1}=J^{-1}$. Consequently $f=-S\bar f S^{-1}$ and $\int f$ is real, giving equal off-diagonal integrals. The recovered commutator is $uS$, with $u=(2\pi)^{-1}\int f_{21}$ real.
* The distributional derivative of the positive Fourier cutoff contributes $+i\widehat f(0)/(2\pi)$ after multiplication by $k$. The negative projection has the opposite cutoff derivative and carries the extra minus sign from $m_--I=-P_-f$. Thus the two constant terms agree. In $\partial_zm_\pm-ik[D,m_\pm]-Um_\pm$ they cancel exactly. Differentiating the jump leaves a homogeneous jump since $J_z=ik[D,J]$. The coercive estimate gives zero. No uniform bounds on $z$ derivatives as $L$ grows are needed here.
* At $z=0$ the lower-left entry of $m_-J$ is $-bd+q/\bar a=0$ and the lower-right entry is $1/\bar a-b\bar q=a$. At $z=L$ the top-left entry is $d-|q|^2=1$. The remaining entries give the displayed matrices directly. The shifted support places $e^{ikL}b/a$ in the positive space. The original first-order system is recovered with $Y=i\Gamma$, so $A'=-uY$ and $Y'=uA+ikY$. Compact-frequency $L^2$ uniqueness followed by continuity suffices for the floor on every real frequency.
* Since $\ell$ is Schwartz, positive projection gives $a=1-(2\pi ik)^{-1}\int\ell+O(k^{-2})$ at real infinity. The first integration by parts in the physical system bounds $Y$ by $O(1/k)$, which bounds $Y'$ uniformly and justifies the second integration by parts. The oscillatory contribution from $u(0)$ costs $O(k^{-2})$ in $A(L)$. Comparing $A(L)=1+E/(ik)+O(k^{-2})$ with $a$ gives (5) with the stated sign. The two bands have total length two, giving exactly $\log(2)/\pi$ in the ideal data.

## 3. Adversarial checks of the peak bound

The scalar conjugation is necessary because the order of factors changes on $F$. For real $h$, $\delta_+/\delta_-=e^h$ and $|\delta_+\delta_-|=1$. The transformed jump has determinant one and trace $d+1$ on both pieces. Thus (4) holds with a common constant, even for endpoints of $F$ approaching one another. The change of an off-diagonal integral is a product of two $L^2$ factors in the same Hardy space and integrates to zero by the bilinear Fourier pairing. All jump differences are integrable by $V-I\in L^1\cap L^2$ and $n_--I\in L^2$.

For the trial pair in Section 3, writing $I-P_-w_-=I-w_-+P_+w_-$ and using nilpotence gives exactly the claimed jump defect. The trial corrections are off-diagonal, so coercivity bounds the diagonal discrepancies by $O(\eta)$. The identity $n_+-n_-=n_-w_-+n_+w_+$ pairs each such discrepancy only with the projection of the opposite sign. This proves the crucial $O(\eta^2)$, even if $|q|$ exceeds one. A bound by $O(\eta)$ alone would lose a factor $L^{1/4}$.

The comparison of true and ideal data uses the uniform bound on the real parts of the projected logarithms. Their imaginary parts may be unbounded without changing the exponential Lipschitz constant. In the $L^1$ estimate the changes of these factors are paired with $b_0$ in $L^2$, so no Hilbert transform bound on $L^1$ is needed.

On each ideal interval the phase derivative has the required sign. The endpoint logarithms produce only simple reciprocal distances in the differentiated amplitude. In (10), the first region gives at most $2\log(T/\sqrt L)/T$, the second at most $2/T$, and the third at most $2/T$ by Cauchy–Schwarz. These bounds do not involve the distance from an endpoint to the stationary point. The omitted neighborhoods have total length $O(L^{-1/2})$. The squared integration-by-parts estimate costs $O(L^{-1/2})$ over the wrong half-line since $\int_1^\infty(1+\log v)^2v^{-2}\,dv=5$. The resulting projection norm $O(L^{-1/4})$ enters (7) squared. All estimates are pointwise in $z$ and uniform in its range, so no differentiability of the moving set $F$ is required.

## 4. Numerical diagnostics

I reran `python -B check.py`. The endpoint, conjugation and factor-order checks passed. For the four discrete examples the largest reported forward discrepancy was $4.64\cdot10^{-13}$. The discrete simulation is only a diagnostic.

I also checked the continuous inverse formula against a separate sign-changing test field. On eight unit cells the respective amplitudes were $(0,0.25,-0.15,0.52,0.34,-0.14,0,0)$. For cell $j$ starting at $z=j$ with amplitude $c$ I used $R=\sqrt{c^2+k^2/4}$ and the exact interaction-representation update
$$
 (a,b)\mapsto(Ma-\bar N b,Na+\bar M b),\qquad
 M=e^{ik/2}\left(\cos R-\frac{ik}{2}\frac{\sin R}{R}\right),
 \quad N=e^{-ik(j+1/2)} c\,\frac{\sin R}{R}.
$$
Starting from $(1,0)$, I retained $b$ and reconstructed the outer factor from $\log(1-|b|^2)$. On the FFT grid of angular spacing $2\pi/64$ I gave the zero and Nyquist multipliers weight $1/2$. At each of the eight cell midpoints I iterated the second row equation $g\gets g-0.45(g+P_-[(e_2^t+g)(J-I)])$ from zero and used the recovered off-diagonal integral for $u$. The maximum absolute midpoint errors were as follows.

| Fourier samples | Maximum error |
| ---: | ---: |
| 2,048 | 0.005706 or less |
| 4,096 | 0.002850 or less |
| 8,192 | 0.001424 or less |
| 16,384 | 0.000712 or less |

This rough pulse is a test of signs and normalization. The analytic argument above supplies the uniform statement for the designed smooth amplitudes.
