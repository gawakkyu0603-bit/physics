# Independent technical review of PC-91571

I found no gap in the two claimed finite-length regimes. The statement concerns sufficiently small and sufficiently large positive thermal lengths, with uniqueness modulo reflection and null sets in each regime. The compact intermediate range of [issue 15733](https://github.com/OpenRSI-Foundation/physics-commons/issues/15733) is still open in this argument. I checked the manuscript with SHA-256 prefix a9126fa862900e9a and its numerical checker with prefix 1099986352ad36ff.

The [published mechanics paper](https://journals.aps.org/prresearch/abstract/10.1103/56f8-8gsx) motivates the patterned-curvature model. At the fixed Zhang–Cui revision, [the arch calculation](https://github.com/DelicateNorman/diffusive-arch-actuation/blob/fc35617b1c6598834aa960b95734f4aad4e425a4/proof.md) gives the spectral objective and the one-parameter local Hessian, [the local argument](https://github.com/DelicateNorman/diffusive-arch-actuation/blob/fc35617b1c6598834aa960b95734f4aad4e425a4/local.md) gives the three switches and quantitative centering estimate, and [the thermal analysis](https://github.com/DelicateNorman/diffusive-arch-actuation/blob/fc35617b1c6598834aa960b95734f4aad4e425a4/thermal.md) gives existence and sharp limiting moments. The last source explicitly allows the possibility of further improvements at finite thermal length. The present manuscript excludes them in both stated ranges.

## Small thermal length

For a weakly convergent sequence $m_j\rightharpoonup m$, testing against fixed $h$ gives
$\langle H_{\ell_j}m_j,h\rangle=\langle m_j,H_{\ell_j}h\rangle\to\langle m,h\rangle$
by uniform boundedness of the masks and strong convergence on $h$. Compactness of $K$ then gives strong convergence of the score in $C^1$ before the final thermal operation. In the adjusted trial the central balance derivative tends to $-C(1/2)=1$. Consequently the weak limit attains the relaxed local optimum. The prior binarity results apply to both limit and approximants, so convergence of the masses supplies convergence of squared norms.

An unbounded multiplier would force the indicator of one sign of the cosine away from its null zero set. This violates local balance. For a bounded convergent subsequence the central jump forces the limiting multiplier to vanish by oddness of $Km_*$. Compact interior $C^1$ convergence controls the simple switches. At a clamp, where the new switching function itself vanishes, the positive or negative forcing and the inner boundary value give the required one-sided sign by the maximum principle. This rules out additional switches in a shrinking boundary layer.

The cut Hessian uses the kernel itself at coincident cuts, so a derivative singularity on the kernel diagonal causes no difficulty. The centering inequality holds in an open neighborhood where the window and leading-mode tests persist. Together with $I''(ka_*)<0$ it gives negative definiteness on the two-dimensional constraint surface. Uniform $C^2$ convergence then implies uniqueness because all oriented global optimizers lie in a common small convex coordinate neighborhood. For the value correction the quadratic error is bounded using the $L^1$ size of $H_\ell m-m$. The linear endpoint loss comes only from the lit clamp. The $O(\ell)$ adjustment of the central cut incurs $o(\ell)$ in the local objective since its derivative vanishes at the limit. This gives the stated sign and factor two.

## Large thermal length

The exact pairing is $H_\ell r_\nu=-\sqrt2\,\epsilon P_{\nu,\epsilon}/k^2$. Inserting it twice gives the objective coefficient $b^2\epsilon^8/(2k^4)$. Uniform summability follows from the bound by $g+O(\epsilon d)$ and the prior first and second moment bounds. The endpoint derivative of $G_0 L_{0,p}$ is $(2+p)/6$ at zero, which gives the stated $q_\nu$ in the scaled expansion.

In the limiting comparison each summand has a nonnegative deficit and strictly positive weight. Equality of sums forces equality in each summand. For a plus mode the negative branch is strictly below the upper bound. The positive branch forces $x=X$. Since $X^{3/2}+Y^{3/2}=X+Y$, both endpoint mass lower bounds saturate and no residual measure survives.

For the left rescaling, the first-moment tail above $R$ is bounded by
$\int_{R\epsilon}^{1/2}t^2m(t)\,dt/(R\epsilon^3)=O(1/R)$.
The closed-neighborhood limsup inequality for the original measures gives the second-moment upper bound in the correct direction. Taking $R$ to infinity and comparing with the unique minimizing indicator gives the local weak-star limit. Testing on the two sides of the cut upgrades this to local $L^1$. The right endpoint is identical after reflection.

The jump at $a$ prevents an unbounded multiplier since $k^2a>1$. The limiting left quadratic gives $\mu-S=(S-Q)/(k^2a-1)>0$. The bulk estimate then dominates the $O(\epsilon d)$ error for $d\ge R\epsilon$. In both endpoint regions the quadratic has a positive derivative at zero and negative derivative at the positive root. Exact vanishing at the clamp and uniform derivative convergence exclude smaller extra intervals. Finally the limiting balance derivative $a(k^2a-1)$ is nonzero. Differentiating the reduced objective in the earlier thermal proof gives
$$
 16(1+z)^3(1-z) H(z)D(z)/(1+3z)^5 .
$$
At the unique interior root of $D$, all factors apart from $D$ are positive and $D'\le-3$. The width coordinate is regular there, so the stated strict local concavity persists.

## Cross-checks

I reran the supplied script and separately summed the centered trigonometric modes indexed by $3\le j\le50000$ at $a=0.3499993025$. With cut vector $z=(1/2-a,1/2,1/2+a)$, signs $d=(1,-1,1)$ and $q_\nu=\int m_a r_\nu$ in this paragraph only, my cut Hessian check used
$$
 2\sum_\nu B_\nu\left[
   \left(\sum_i d_i u_i r_\nu(z_i)\right)
   \left(\sum_i d_i v_i r_\nu(z_i)\right)
   +q_\nu\sum_i d_i u_i v_i r_\nu'(z_i)
 \right]
$$
for tangent vectors $(-1,0,1)$ and $(1,2\cos(ka),1)$. At the exact maximizer the unrestricted cut gradient vanishes, justifying this restriction. The truncated diagonal entries were approximately $-0.517888$ and $-0.880033$, with mixed entry below $10^{-14}$ in absolute value. The independently computed endpoint slope was $-0.02997720352$. I also checked the strong reduced derivative against direct rational differentiation at $z=i/100$, $1\le i<100$, using sample moment coefficients $(M,L,N,E)=(31,4,1,8)/1000$ in the thermal notation. All 99 checks agreed. These tests supplement the analytic argument.
