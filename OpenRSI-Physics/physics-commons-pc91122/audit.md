The manuscript proof.md is distributed as solution.md with its reviewed hash.

# Independent review of the two-transit upper bound

Reviewed 2026-12-27 UTC. Final proof.md SHA-256
FD1D8050C3AD1A808ACC71C0B6BE9FB6C1E18624D5E2569D4E4EB968D546B998.
Reversing the Section 4 clarification about bounded weak second derivatives in memory recovered the exact first reviewed version, SHA-256
27C93BE7E581DC6489752BDE4242F276149F7F79F5E42D690E20E61953BC6890.
I compared it with [PC-91122](https://github.com/OpenRSI-Foundation/physics-commons/issues/9666) and [Zhang and Cui's pinned source](https://github.com/DelicateNorman/transit-radius-gap/blob/0aa90675bddf3d53beee9211138f6ef6bcb91a8f/proof.tex), especially pages 3–7. My review covers the proposed upper bound, treating the earlier lower constructions as separate results. I find no obstruction to the proof. The point where a Lipschitz density is differentiated twice after integration requires bounded **weak** second derivatives, equivalently a Lipschitz first derivative, which suffices for the difference estimate.

## Limit of two reconstructions

The contact localization from the pinned note uses the one-sided power $3/2$ modulo quadratics on a window of width $\sqrt\epsilon$. It controls a time displacement on the scale $\epsilon^{3/4}$, while the coefficient uncertainty is of order $\epsilon^{1/4}$. The prior two-radius estimate forces $s\to0$ along the putative bad sequence. No stronger timing control is needed.

Changing variables to the perturbed depth in each test removes any need for two pointwise derivatives of the profiles. The omitted interval at the left endpoint has integral $O((A'(0)_+)^{5/2})$, with two continuous parameter derivatives by the depth bounds. The right endpoint stays separated from both moving singularities on each fixed test interval. The outer square root isolates $E$, the inner square root then isolates $T_1$, and the outer $3/2$ power detects the remaining $G$. Existence of three tests follows by finite-dimensional duality, and their supports fit a common strict interval. The tested change in radius at fixed perturbation is $O(sh)$ since the tested function vanishes for zero perturbation. After cancellation of the common primitive, inversion of the limiting matrix gives $O(sh+\epsilon)=O(sh)$ for the difference of the two perturbations. Thus $|d_2|/h\to1$ even if the larger displacement originally occurred in event one. This explains why an unknown shift of order $\epsilon^{3/4}$ in each event does not enter divided by $s$.

In the inverse formula, integration by parts costs no boundary term at zero because both transport multipliers vanish there. The extra Abel convolution of a kernel $\sqrt{A-x}$ times a smooth factor has kernel $(A-x)$ times a smooth factor. Two derivatives recover a diagonal multiplier and a smooth integral. This also works for the fixed-depth parameter derivative on any strict subtriangle.

## Separation at inner contact

For the lower endpoint, the fixed-$u$ radius derivative of $d$ is $O(u)$. Hence a residual density $O(\sqrt x)$ contributes at most $O(u\log(2/u))$ after one $u$ derivative and subtraction of the endpoint value. On $x<u$ this follows by size and on $x>u$ by integrating $Cu/x$. This applies also to $H-p$ before proving limb smoothness. The resulting leading match gives $b=(C_i'/C_i-p)/\rho$. Substitution into the outer constant equation makes the transport coefficient $(b/4)A+O(A^2)$. Dividing the Volterra equation by $A$ leaves a continuous right hand side for $f'$ at zero. Absolute continuity of $f$ and iteration then give the smooth limb jet.

The upper endpoint needs separate care. On $a\le x\le A\le2k$, the diagonal of the amplitude is $2\sqrt{2k(1-A)/(1+k-A)}$. Its logarithmic derivative at fixed $A$ is exactly $r(A)$. Consequently the upper part of $(\dot V-rV)H$ is a smooth integral operator applied to the upper part of $VH$, with zero multiplication term. One may first compose the operators for $A<2k$, then use the smooth extension of the resulting kernel. The input is Lipschitz near $2k$ by $VH=G$ and the lower piece estimates. This reasoning does not require control of $H$ at the terminal point. The other upper terms reduce by one integration by parts to bounded densities against a square-root kernel plus smooth terms.

After a half integral the total upper contribution therefore has a Lipschitz first derivative locally. Subtracting an affine function preserves this property near the right endpoint. If a coefficient $a_2d^{3/2}$ remained, the backward difference kernel on $v\ge4h$ would contribute $(3/4)a_2h^2\log(1/h)$ to leading order. The range $v<4h$ contributes $O(h^2)$ by dilation, including at both shifted kernel singularities. An $o(d^{3/2})$ remainder is negligible by bounding its ratio to $d^{3/2}$ on a small fixed interval, then shrinking that interval. This test needs no derivative estimates on that remainder.

## Independent coefficient calculation

As a sign check, extend the smooth limb jet to negative depth and subtract the missing segment $-d\le x\le0$ as in the geometry on page 13 of the pinned note. The mean $x$ with weight $\sqrt{x+d}$ there is $-2d/5$, giving the positive linear-profile contribution $C_i(4\rho/5)F_1u^{5/2}$. The mean with weight $\sqrt{A-x}$ at the outer contact is $2A/5$. Expanding the uniform chord derivative gives both constant-profile corrections in the draft.

Set $n=2/[k(1-k)]$, $D_*=n-p$ and $a=3(1-k)/[k(1+k)^2]$. The outer slope in $H$ is $a+3pF_1/2$, so the second outer condition simplifies to
$$
 a'+ca+bM_o/N_o+(b/4)F_1=0.
$$
This gives exactly (5). For the inner condition use $r_*=-u_1/2$, $C_i''/C_i=n(n+u_1)$ and
$$
 Y/C_i=D_*M+M'+N(3D_*F_1/2-a).
$$
The terms proportional to $M$ cancel because $b\rho=D_*$. The remaining normalized coefficient is
$$
 -n(D_*+c)-3nu_1+2pu_1+\frac{5M'}{2\rho}-2a-\frac{3b}{2}+D_*F_1
 =\frac{4(-1+7k-4k^2)}{k(1-k)^2(1+k)^2}+\frac{4F_1}{1-k^2}.
$$
Substitution of (5) gives the displayed positive rational function in Section 5. Its numerator divided by two is $15k^4+24k(1-k)+(1-8k^3)$, positive throughout the closed allowed interval.

As a separate arithmetic check I evaluated the simplified outer equation and inner coefficient with Python exact fractions at $k=i/1000$ for all integers $100\le i\le200$, using $a'=-a(1/(1-k)+1/k+2/(1+k))$ and $M'=12(1+k)/(5(1-k)^3)$. All 101 checks agreed. These evaluations supplement the algebra above. I inspected the symbolic checker separately without relying on its execution.
