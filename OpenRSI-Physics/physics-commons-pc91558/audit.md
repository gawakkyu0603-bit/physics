# Independent technical review of PC-91558

**Finding.** I found no remaining gap in the manuscript with SHA-256 prefix D7406B2ECB6F. The mechanical argument gives an $O(\eta^{-1})$ cap as $\eta\downarrow0$ under positive reactions along a continuous branch from the specified first contact. Irrationality is used for the strict comparison with the onset growth factor. The arithmetic status of the rotation number remains outside the result.

I compared [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14429) with [Zhang and Cui's pinned manuscript](https://github.com/DelicateNorman/elastica-contact-choices/blob/8c0013e55400550eabe464cff4ee05ef36588771/proof.md), especially Sections 2–4, 7–17 and 19. Their bounded-run continuation and right limit allow equality at a fixed overload. Their strict decrease upon deleting a permitted length is the relevant counting input. I found no separate solution in the proposal discussion or the repository issue searches by identifier and topic.

## Uniformity and the tilted reaction

The event decomposition avoids a bound on total arclength error independent of $N$. Each arc has a unique nearby terminal time by transversality. The turn inside an overlap is harmless because the section at its end has nonzero curvature. In a sufficiently small closed parameter box, the travel times stay in the interiors of their respective time windows and remain positive. At a possible first exit these facts continue the virtual events as well. This applies to each finite word with the same parameter box. The initial angle cannot switch lifts in this box.

The maximum-reaction estimate and the angular estimate give $\delta\le C_0|t|+C_1\delta^2$. After absorption, a strictly negative $t$ would make the upper bound for the maximum reaction negative, and $t=0$ would force every reaction to vanish. Summing the $2N-1$ time estimates costs $O(Nt)$, which cancels upon division by $N$. Thus (4) and the first-exit argument work even if the chosen long run occupies a vanishing fraction of the rod.

A preliminary horizontal calculation missed a quadratic correction. The final manuscript includes it. I checked the tilt independently from the moment integral $\mathcal M=z+x n_y-y n_x$. At a retained contact $i$, the adjacent contribution to the curvature at $A_i$ is
$$
 f_{i-1}\big[(x_{i-1}-x_i)\sin\beta_{i-1}+(y_i-y_{i-1})\cos\beta_{i-1}\big]
$$
in addition to $-y_i$. At $B_i$ replace $i-1$ by $i+1$, omitting absent terms. At onset $y_i=-\sigma_i w$, so $(z_A^2-z_B^2)/2$ is $-2w^2(f_{i-1}-f_{i+1})$ to first order. The energy integral gives $-2\sigma_i\beta_i$ to this order, confirming (5). The endpoint horizontal shifts add $\beta_i^2/w$. Rotating the force adds its vertical component times the onset vertical advance on each arc. The two overlap advances have opposite signs, giving (6) and (7). Replacing the second neighbors by the first-order recurrence is justified only at retained neighbors. The adjacent multiplier vanishes exactly at each missing neighbor.

## Independent coefficient enclosure

I reproduced the output of the supplied checker, SHA-256 prefix B0ACE0134385. I also derived the shift directly from the fundamental harmonic of (7). Its contribution to $q$ is
$$
 4\kappa^2\mu w^3(1-\cos(2\phi))/C .
$$
This agrees with the last term in (10). The uncorrected term has the opposite sign.

Run `python -I -B independent.py` for my separate check using integer bounds on a grid of spacing $10^{-32}$. Only the final diagnostic display uses floating point. The script uses Machin's identity with alternating remainders and 140 terms of the complete elliptic series. The ratios in the first-kind series are below the elliptic parameter, and the absolute tail for the second kind is smaller. The hypergeometric differential equation gives $(1-e^2)T''=2eT'+T/4$.

For $H=Z/2$ the substitution $x=\sqrt2\sin(u/2)$ gives
$$
 H(e)=\int_0^1\frac{1-x^2}{\sqrt{1-x^2/2}\sqrt{1+e-x^2}}\,dx.
$$
For derivatives of order $r=0,1,2$, the second exponent becomes $-1/2-r$ with prefactor $(-1)^r(1/2)_r$. After extracting the power of $1+e$, the two binomial series have positive coefficients and successive ratios $(2j+1)/(4j+4)$ and $(2k+2r+1)/((2k+2)(1+e))$. Their tails from index 140 are bounded by two and four times their respective first omitted terms. The integrated monomial factor is $2/[(2j+2k+1)(2j+2k+3)]$. This yields strict bounds
$$
 \begin{aligned}
 -0.148803 &< q_{\rm horizontal} < -0.148802,\\
 1.305345 &< q_{\rm tilt} < 1.305346,\\
 1.156543 &< q < 1.156544,\\
 -1.140843 &< \omega < -1.140842 .
 \end{aligned}
$$

## Propagation and counting

The centered quadratic terms have harmonics $0,\pm2$. After demodulation they give only $-3,-1,1$. The denominators are bounded away from zero because $2\pi/3<\phi<\pi$. The difference estimate for $d_j$ controls each coefficient's total variation by $O(nt)$. Summation by parts therefore costs $O(t+nt^2)$ including the accumulated remainders, uniformly from the first to the last reaction. Using the pair $(y_0,y_1)$ fixes the cosine amplitude without dividing by $\sin(n\phi)$.

The chosen $c_n\in[\pi,3\pi)$ exists for every $n$. Violation of (14) forces the target energy to be attained, uniformly even for varying $\eta$. The phase error at the endpoint is $O(nt_n^2)=O(1/n)$, so the bounded sine coefficient cannot cancel the limiting $2\mu$. This proves the run cap. Under irrationality the onset rotation supplies arbitrarily long permitted lengths. Deleting just one length beyond the cap gives strict loss by positivity of the compact kernel at the onset radius and norm continuity there. No second positive-load Jacobian or stability test is needed.
