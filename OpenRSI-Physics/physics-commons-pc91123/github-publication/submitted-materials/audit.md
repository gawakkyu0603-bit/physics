The reviewed proof.md is distributed as solution.md with the same SHA-256.

# Independent review of the inclination-density formula

Reviewed 2026-12-27 UTC against [Issue 9718](https://github.com/OpenRSI-Foundation/physics-commons/issues/9718) and the [pinned TeX source](https://github.com/DelicateNorman/evection-inclination/blob/975e1df8877465962737799252e6a1d8c8ef7625/proof.tex), particularly pages 2–5. Files reviewed were proof.md (SHA-256 5200137AE580458FD9A72467E57877FF9FA4977BBAA60F26B8B33772C1AEFF0B) and check.py (94F4D898193C18BE89AF642E92F3F5EDDA334C69329F6772B654FE01A515934E). I find no necessary correction to the proof of strict decrease for all $a>0$.

## Transfers and signs

The larger root satisfies $R+R^{-1}=2+D/(2a)$ and $R>1$, so the sign of $\theta'$ is negative. The stated time rescaling and normalization of $w$ reproduce the tilt matrix. The half-turn coefficient is periodic because it depends only on $\cos^2\theta$ and $R$. Starting the integration at the specified midpoint preserves the half-turn trace by conjugacy. The finite-gap estimates may depend on each fixed $a$ since the density limit is pointwise in $a$. In particular $\sqrt D\,ds\le |d\theta|$ gives the required uniform tail control as $\delta\downarrow0$ at fixed $a$. The difference after subtracting the singular length integrand is integrably bounded by the Taylor error estimates for $\sin^2\theta$ and the second square root. The two-sided trace threshold gives the stated logarithmic fraction with the zero-amplitude case included.

For a direct check of the gauge, the limiting equations imply
$$
 R'=-Rch/\sigma,\qquad
 c'=\sigma h(R-R^{-1})/2,\qquad
 h'=-\sigma c(R-R^{-1})/2 .
$$
With $\kappa/\Omega=\sigma/2$ these give all four entries of (6). The horizontal transfer at height $i\pi$ therefore tends to the negative of that at height zero, up to a vanishing error. The counterclockwise path multiplies the bottom transfer on the left successively by the right upward transfer, inverse top transfer and inverse left upward transfer. The trace is consequently the negative of $\operatorname{tr}(D_*^{-1}S^{-1}D_*S)$ in the limit. Before the negative sign the trace is $2|\alpha|^2-2\cosh(2\pi\kappa)|\beta|^2$. For $M$ with entries $m_{ij}$, the off-diagonal entries of $S$ are $2m_{11}m_{12}$ and $2m_{21}m_{22}$ and the diagonal entries coincide, so $|\beta|=|r|$. This verifies (7).

The two poles lie strictly inside for each finite $a>0$. The joining paths can be taken on the segment between them after a change of base point. The coordinate $u$ is holomorphic with nonzero derivative there and at each pole, hence preserves loop orientation. Direct substitution gives $du/dt=\sqrt g$, $Q'=Y/p_0$ and $Y'=-b_0Q$.

## Local solutions and global bounds

The indicial polynomials are $\lambda(\lambda-3)$ and $(\lambda+1/2)^2$. At zero the absence of a linear term in $Q_R$ leaves $-c_*/(4\sigma)$ as the residue coefficient of $Y_R'$ at order $1/u$. The corresponding logarithm multiplies the solution with $Y_L(0)=1$. At the right endpoint the derivative of $Q_L/Q_R$ has leading term $c_*/(\sigma v)$ in the $u$ variable, so the logarithm in this ratio has a negative coefficient. The sign change of $Q_R$ upon continuation then makes the lower-left entry of $T_1$ positive imaginary when $c_*>0$. The product of the two off-diagonal coefficients is $+\pi^2c_*^2/\sigma^2$. This matches the sign in (7).

For the residual after conjugating by $H$, the numerator over $4u\sqrt g$ reduces to $(1-u)g'+u(g-2a)=(1-u)^3$. The triangle bound in (2) uses $x(1-y)\le y(1-x)$, and the resulting operator norm is at most $1/8$. The pointwise alternating-series comparison is applicable because the integration domains are nested and the input functions used in it are nonnegative and nonincreasing. In particular it applies to $-\dot K\psi$ even without a monotonicity assumption on $\psi$. The derivative kernel is bounded in magnitude by twice the same triangle majorant. Integrating absolute errors over the entire triangle bounds the operator-norm error, so differentiation and the strong-precession limit both follow by domination. Finally $\dot\psi(0)/\psi(0)\le 2/7$ proves the strict global derivative sign. These steps need neither separation of the poles uniformly in $a$ nor a large-strength asymptotic sign assumption.

## Cross-checks

At unit strength I independently obtained the polynomial coefficients by substituting $\sqrt{1-u}\,Q$ and clearing the denominator with $4u(1-u)g$. Reversing the coordinate negates the first derivative coefficient. The midpoint Wronskian gives $(l'r+lr')/\sqrt2$ in the script's notation. The coefficient majorants and derivative tail are sufficient. Running check.py produced $0.099915372160268665<P(1)<0.099915372160268666$.

I also compared three floating-point calculations using SciPy 1.17.1 DOP853 with relative tolerance $2\cdot10^{-12}$ and absolute tolerance $10^{-14}$. I integrated (4) along each straight edge of the counterclockwise rectangles of half-widths $0.9$ and $1.3$ and height $\pi$, composing from the identity. Separately I integrated (4) on $[0,35]$ and took the column product. Finally I used $v=1-u$ and integrated $d\psi/dv=-N/m$, $dN/dv=n\psi$ from $v=10^{-9}$ to $1-10^{-9}$ starting with $(1,0)$, then set $c_*=\sqrt e\,\psi$ at that cutoff.

| $a$ | Approximate $c_*$ | Trace from the connection | Larger absolute trace discrepancy |
| ---: | ---: | ---: | ---: |
| 0.012 | 1.6155406082 | 1071.30774074 | 1.60e-9 |
| 0.125 | 1.6325644070 | 103.22050561 | 5.47e-11 |
| 0.5 | 1.6426294937 | 24.63047900 | 8.14e-12 |
| 1 | 1.6453883271 | 11.36000355 | 1.24e-11 |
| 2 | 1.6469719311 | 4.69286630 | 1.85e-11 |
| 4 | 1.6478242318 | 1.34989757 | 1.80e-11 |
| 8 | 1.6482669325 | -0.32415112 | 1.57e-10 |

The absolute discrepancy between the real-axis column product and (9) was below $1.3\cdot10^{-12}$ at these seven points. The floating-point comparisons are diagnostics only. The monotonicity argument is analytic and applies to the stipulated limiting model.
