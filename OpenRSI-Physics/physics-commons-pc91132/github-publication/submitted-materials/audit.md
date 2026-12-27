# Independent mathematical review of the continuum counterexample

Reviewed 2026-12-27 UTC against [PC-91132, issue 9370](https://github.com/OpenRSI-Foundation/physics-commons/issues/9370), including the corrected $4\pi$ Hartree and factor-two multiplier conventions.

    accepted/pc91132.json  AF3129386D4B3983C561123A66F999676088593EE08FB53165B770BCA8EAC1A5
    dy132/proof.md         D3C1854AE41F7719A6E85D58CBFDF5EFE5AC3D1C9A2BF487F4BB2E23EA54F831
    dy132/check.py         4049787D76623993A327C29A6970C3D588C83047D5F4260D2A11E59A8C2B46B7

**Assessment.** I found no mathematical obstruction to alternative (B) as proved. The argument provides an entire interval of failing positive step sizes for one fixed tuple. The construction specifies the smooth multiplication potential via a unique local inverse. It does not give numerical coefficients of the potential or a numerical lower bound on the allowable step threshold. Those numbers are not needed for the existential statement. The following are the main points I tried to falsify.

## Reduction and constraints

Both half-period signs are preserved by the stated linear resolvent and by all three potential terms. The two signs force every mixed Gram and Hamiltonian pairing to vanish. The exact polar map therefore divides by two separate positive norms. The low real sine and cosine are an orthonormal pair in normalized mean. The remaining frequencies of the first class have odd first and even second frequency and squared length at least 5. The second class has the exchanged conditions.

The three-torus density is $\Omega^{-1}\rho$ and the nonconstant reduced Coulomb multiplier is $4\pi n^{-2} K_0^{-1}$. Including division of the energy by $n^2$ gives the Hartree coefficient $2\pi\delta^2/\Omega$. The exchange coefficient uses $f=1$ and contributes gradient $-(8/3)c_{\rm x}\delta\Omega^{-1/3}\rho^{1/3}U_i$. These agree with (1). The scaled multiplier in §5 equals $2\Lambda_{ii}/n^2$ in the original convention. In particular $L$ is precisely the stated Lyapunov function divided by $n^2$.

Only the high section requires an inverse Hessian. The high kinetic form bounds the squared $H^1$ norm below by a positive constant because $(k^2-1)/(k^2+1)\ge 2/3$ at squared frequency $k^2\ge5$. The derivative of the exchange vector field is continuous and grows as $|U|^{2/3}$. For example the derivative difference is controlled by $C|U-\widetilde U|^{2/3}$ pointwise, so the $H^1$ to $L^2$ estimates follow by finite-exponent embeddings in the reduced dimension. The small perturbation, uniform chart derivatives, high section and stationarity formula (3) follow. No global nondegeneracy of a limiting critical point is needed.

## Following the common zero

The equations $U_i(0)=0$ have exactly the local arcsine solution of §2. They pin all the other common zeros by half-period symmetry. For the complex extension take bilinear squares throughout, including in the normalization. If the high part has norm at most $\epsilon$, the aligned difference from the unperturbed profile is $O(\epsilon r)$ near each fixed zero since both vanish there. The squared complex density stays in the right half-plane with real part at least $c r^2$. At a fixed distance from the finitely many zeros this follows by ordinary uniform smallness. This gives a single branch of the cube root on the punctured set and uniform angular bounds after division by $r^2$. The exchange vector and its first derivative are bounded by $C r^{5/3}$ and $C r^{2/3}$. Pointwise analytic dependence together with the resulting uniform Hölder bounds yields norm-convergent Taylor series using the Cauchy estimates on values and Hölder quotients. The gradient projection is a bounded linear map between the spaces involved. The derivative of the pinned equation at zero potential and $\delta=0$ is exactly $K-1$ on high modes, since the entire perturbing term vanishes there.

I checked the regularity improvement without assuming differentiability of the cube root at zero. The exchange vector has second spatial derivatives bounded by $C r^{-1/3}$ off the zero by two differentiations. For pairs at distance $d$ with nearest radius at least $2d$, the gradient difference is $O(d\,d^{-1/3})$. For closer pairs both radii are $O(d)$, giving the same $2/3$ exponent. Global Schauder estimates give $U\in C^{3,2/3}$. On enlarged fixed annuli in $Y$, both $U(rY)/r$ and the rescaled Hartree field start with uniform $C^{2,1/2}$ bounds. The rescaled right side for $U/r$ has a factor $r$ and the Hartree equation a factor $r^2$, so the interior estimates can be iterated three times with nested annuli. The smooth coefficient $v$ has more derivatives than the eight used. Subtracting affine parts of $U$ and the Hartree field leaves sup norm $O(r^2)$ and rescaled forcing $O(r^2)$ through $C^{6,1/2}$. Products then have that same remainder for their affine expansions. The exchange vector contributes $O(r^{5/3})$ through that norm with zero affine part. Subtracting the cubic Taylor polynomial of $U$ therefore leaves a rescaled right side $O(r^{11/3})$ after multiplication by $r^2$. The sup remainder has this same bound from $C^{3,2/3}$. This establishes all eight derivative estimates used in §2.

The additional linear vanishing in the density product raises $11/3$ to $14/3$. The area contributes another two powers. Annuli larger than $|m|^{-1}$ contribute a convergent geometric sum after eight integrations by parts, since $8>20/3$. Smaller annuli sum directly. The finitely many cut-off polynomials contribute rapidly decreasing transforms. Thus (5) holds uniformly in the complex parameter ball. In particular, by one-variable Cauchy estimates in $\delta$, the remainder after the linear response is bounded by $C\delta^2(1+|m|)^{-20/3}$ simultaneously for all indices. Separate Taylor remainders without this uniform weight would have been insufficient.

The map $b\mapsto b+\alpha(v_b,\delta)$ has a periodic correction small in $C^1$ for $V$ small in $C^{12}$, by bounded parameter derivatives on a smaller ball and one differentiation of translation. This gives a global diffeomorphism on the phase torus. Equation (6) evaluates a fixed-phase derivative at the resulting phase. Differentiating the moving alignment itself would give an additional term, but that is a different derivative from the one used.

## Multiplier signs and size

Let $\kappa=(8/3)c_{\rm x}\Omega^{-1/3}$. At $\delta=0$ the derivative of the Hartree coefficient is zero. The perturbation only involves $\kappa(K-1)^{-1}\Pi_i(R^{1/3}E_i)$. The two coefficients of $E_i$ at $\pm e_i$ are $\pm1/(i\sqrt2)$. In $2E_i\partial_\delta w_i$ these give precisely $\kappa/4$ times the $i$th pair of summands of (8). The excluded frequencies $M=0,1$ already have nonzero coefficients. For every other index the denominators $4(M\pm m_i)$ are nonzero and both shifted frequencies are in the high space.

For $m_i>0$, the two neighbors and the central nonzero coefficient of $R^a$ are negative in the Bessel formula and ordered by the decreasing Bessel factors, so $|\Delta_i r_m|\le D_i$. For $m_i=0$ no such estimate is needed. Multiplication of the Fourier coefficients in $R\partial_iR^a=aR^a\partial_i R$ gives
$$
4m_i r_m-\sum_j[(m_i-\mathbf1_{i=j})r_{m-e_j}
 +(m_i+\mathbf1_{i=j})r_{m+e_j}]=aD_i.
$$
This is the difference identity in §3, with the sign of the $D_i$ term as claimed. Subtracting $-\Delta_i r_m/M$ from the $i$th summand leaves
$$
\frac{m_i D_i-(m_i^2/M)\Delta_i r_m}{M^2-m_i^2}\ge0 .
$$
For $t\in[M,2M]$ the uniform angular Gaussian limit gives a product of the two scaled Bessel functions bounded below by $c/M$. Including the interval length, the weight $t^{-2-a}$ and the recurrence factor $M$ gives $cM^{-1-a}$. The extra $M^{-2}$ in the bound on $S_m$ yields exactly $M^{-10/3}$, matching the uniform Taylor remainder. This avoids any appeal to a finite grid to control large modes.

## Smooth realization

I checked the inverse theorem hypotheses against the statement of Hamilton's theorem in [Haller and Teichmann, Theorem 1, p. 2](https://people.math.ethz.ch/~jteichma/nashmoser310702.pdf), with the composition and inversion framework cited in [Hamilton](https://doi.org/10.1090/S0273-0979-1982-15004-2). The latter journal PDF could not be retrieved directly during this check. The required hypothesis is smooth tame dependence of the inverse of the derivative on both the base point and the prescribed vector throughout a common open neighborhood.

Translation into the Banach input $C^{10,1/2}$ costs at most eleven powers of the frequency. The Fourier grade $|V|_{11}$ can for example be made small by a $C^{14}$ restriction. This is a separate smallness condition from the $C^{12}$ condition used to parameterize phases, and is allowed by the additional finite norm restriction of §4. Taylor coefficients of an analytic Banach map have at most geometric growth, also after polarization. Polynomial factors in degree from fixed Fourier grades and fixed numbers of derivatives leave a summable series on one smaller neighborhood. Applying this estimate to the normalized density coefficients costs no additional frequency powers in the index $m$ by (5) and (7). In particular taking the supremum over $m$ before summing over diagonal offsets is justified by the Banach-valued estimate.

For the matrix inverse, a product entry is majorized by the convolution of the diagonal suprema. At any one grade the output weight is bounded by a polynomial in the product length times the sum of the individual weights. Only one factor in each product needs a high norm. Differentiation inserts finitely many increments, giving polynomially many terms for fixed derivative order. The remaining factors have geometric decay from $[Q]_0<1/2$. This proves the claimed estimates for all derivatives locally in the increments as required for smooth tameness. The matrix norm is used for bounds only. The inverse theorem is applied to smooth scalar functions, so no extra tameness hypothesis on an auxiliary sequence space is required. In particular no new translation losses accumulate with the number of matrix factors. Inversion of the diagonal multiplier uses a fixed loss at most seven, and real symmetry is preserved. This establishes the necessary open-neighborhood result.

## Fixed discrete steps and trapping

From the actual update,
$$
(1+hK)d_i=(1-b_i)U_i-h(KU_i+G_i).
$$
Testing on $U_i$ and then on $d_i$ gives the two identities for $R_i$ and $h\langle g_i,d_i\rangle$ used in §5. The inverse chart bounds on the tangent spaces are uniform since both low lengths stay away from zero. In the phase coordinate the derivative of the low frame has norm $l_i$, with the radial normalization derivative orthogonal to it. Thus the comparison with the dual norm of $g$ has no missing gauge term. From $|R|\le C\|d\|_h$ and $h\|g\|_{H^{-1}}\le C\|d\|_h$ one actually obtains control of $h\eta^2+|R|^2/h$ by $C\|d\|_h^2/h$, which is sufficient for (12).

The potential Taylor remainder after multiplying by $h$ uses $\sqrt h\|v\|_{H^1}\le C\|d\|_h$ together with $\|v\|_2\le C\|d\|_h$. The kinetic remainder has leading factor $1/2$. The positive leading $|R|^2$ produced by the gradient pairing cancels in the change of the squared residual. The radial terms of the gradient have bounded multipliers and gain $h$. Thus the coefficient of $\|d\|_h^2$ in the scaled descent estimate tends to $-1/2$. Projecting the update on the low frame yields the first coordinate with factor $1+h(b_i-1)$, and the transverse component is exactly $-h\langle E_i',G_i\rangle$. The arctangent error divided by $h$ is bounded by $Ch^2|q_i|^3$. Consequently the phase estimate has no uniform additive error that could overwhelm the exponentially small driving term.

There is no dependency cycle in the constants. The chart, descent constants and fixed sector gradient bounds are uniform before $B$ is chosen. Then one fixes $n$, the potential through the local inverse at one sufficiently small amplitude, and the initial section, all independently of the step. In particular for $s_0=1/64$, requiring
$$
 h(1+\sum_i\lambda_i(U^0)^2)<
 \min\{B^2 Q(s_0)^2,\ A(e^{-32}-e^{-64})\}
$$
ensures both initialization conditions. The right side is strictly positive for the fixed tuple. One can decrease the threshold further to meet each previous smallness bound. The argument supplies every sufficiently small fixed positive $h$, hence also every sufficiently small fixed $\gamma=h/n^2$.

In the two boundary regions of the lifted sector the first component of the gradient divided by $Q$ has the indicated strict signs, with absolute value greater than one. The factor $4/(ss^+)$ in the angle increment then dominates the bounded transverse contribution. The bound on the absolute increment prevents jumping across the whole sector. The comparison with $L^0$ prevents exit through $s=s_*$, using the already established one-step containment in the domain where the prescribed formula applies. The inequalities remain effective as $s\downarrow0$ because the excess is re-estimated relative to $Q(s^+)^2$ at each step. For fixed step, descent forces the residual and high deviation to zero, and the absence of stationary phases away from $s=0$ forces $s\to0$. An unbounded lifted angle with increments tending to zero crosses sequences of levels of both required residues. The compressed projectors therefore admit distinct cluster values, a stronger conclusion than failure of strong frame convergence.

## Numerical cross-check and scope

Replaying the supplied script gave 89 comparisons on each of the three meshes. The largest discrepancy was $8.33\cdot10^{-17}$ and the smallest scaled response on side 1024 was about 1.08954485895243. As a separate diagnostic I evaluated the Bessel integrals directly by quadrature with $t=M e^z$ for each coefficient's own $M$, $-50<z<35$, using scaled Bessel functions and their six correction large-argument expansion above $10^7$. For indices $(1,1),(2,0),(4,4),(30,25),(60,0)$ the resulting $M^{10/3} S_m$ were about $1.8155350,4.8836234,1.0895449,1.0968627,1.0988475$, all above the recurrence bound. These are floating-point diagnostics. The infinite-mode argument and the trapped trajectory are analytic.

For clarity concerning the issue's request for an explicit tuple, one can take amplitudes $A=2^{-j}$ for any sufficiently large $j$ after fixing any sufficiently large integer $n$. The inverse branch through $V=0$ is unique as a germ. Equivalently its restriction to the prescribed energy ray is the unique small path from zero with derivative given by the inverse in §4 applied to the fixed target shape, by differentiating the realized energy. This describes the potential independently of the orbit. No closed-form Fourier coefficients are claimed.

## Revision check

I also checked the revised proof with SHA-256 `A13581EB315B4144649A1835462DF21CD415DAA18FC040C2D58F111B655ECD02` on 2026-12-27 UTC. It now gives the $C^{14}$ neighborhood choice, the family $A=2^{-j}$ and an explicit sufficient bound for both starting inequalities. These agree with the checks above and do not change the conclusion.
