# Technical record for PC-91123

All times UTC on 2026-12-27. This is a milestone record. The proof and the diagnostic computation are separate.

* **07:26–07:27.** Checked [Issue 9718](https://github.com/OpenRSI-Foundation/physics-commons/issues/9718), its comments and the [pinned paper source of Zhang and Cui](https://github.com/DelicateNorman/evection-inclination/blob/975e1df8877465962737799252e6a1d8c8ef7625/proof.tex). The density formula, branch transformation, small-strength limit, exponential upper estimate and unit-strength benchmark are already in that source. The scope here is the limiting ODE in the question.
* **07:27–07:28.** Verified that translation by $i\pi$ exchanges the real-axis coefficient with its dual. The real duality has opposite signs at the two ends. Thus the trace around the enclosed pair of singularities is $-2+4r^2\sinh^2(\pi\kappa)$. The coordinate $u=(1-\cos t/d)/2$ along $s=it$ gives a scalar regular-singular equation with exponents $0,3$ on the left and $-1/2,-1/2$ on the right.
* **07:28–07:29.** Matched the two logarithmic coefficients using the constant determinant in the weighted derivative variables $(Q,p_0Q')$. Both reduce to the value at zero of the right regular solution after its normalization at one. An initial positive-system calculation and a finite-step check suggested the formula had the right normalization. The finite-step check alone gave no rigorous error control.
* **07:29–07:31.** Factored out $e^{(1-u)/2}/\sqrt{1-u}$. The resulting integral operator has kernel bounded by $1/4$ on a triangle of area $1/2$. Alternating Neumann bounds on decreasing nonnegative right sides control both the solution and its logarithmic derivative. This proves strict decrease and also fixes the strong-precession prefactor. The proof does not use sampled data.
* **07:29–07:33.** Compared the scope against the related literature. [Martínez and Samà](https://www.maia.ub.es/dsg/2007/0718martinez.pdf) analyze a different singular-limit Hill family. The two papers of [Bhaskar, Li and Lin on evection](https://arxiv.org/abs/2204.07282) and [precession-induced resonances](https://arxiv.org/abs/2303.12539) concern compact-binary dynamics. The [Klein and Hamilton preprint](https://borowiecki.dev/pdf/2606.19456#page=1) discusses angular-momentum changes in hierarchical triples. Its arXiv page was unavailable in this check, so I used the indexed copy for scope. None of those physical derivations enters the proof here. Repository searches for `evection` and `91123` in [Physics Commons](https://github.com/OpenRSI-Foundation/physics-commons) each returned only Issue 9718 at the time checked. Web searches for the instability-window title, inclination density and monodromy-based scattering did not identify a solution of this exact question. This is a limited search, not a priority guarantee.
* **07:32–07:33.** Saved `proof.md` and ran `python -B check.py`. The latter uses integers and rational numbers only. It verifies the new connection formula at unit strength by a separate two-ended series calculation. It reproduces the benchmark on page 8 of the pinned proposal with tighter certified intervals.

## Reproducing the unit-strength arithmetic

For $a=1$ write $\phi=\sqrt{1-u}\,Q$. Substitution into (8) gives the equation
$$
 4u(1-u)g\phi''+
 [2u(1-u)g'-4ug-8(1-u)g]\phi'
 -[3u(1-u)+2(4-u-u^2)]\phi=0,\qquad g=2+u-u^2 .
$$
Use coordinate $x=u$ at the left end and $x=1-u$ at the right end. Compute $l=3\sqrt2\,\phi_L$ starting at $x^3$ and $r_0=\phi_R$ starting at one, respectively. The exponents used are the analytic ones. At the midpoint the determinant in Section 3 yields
$$
 |r(1)|=\frac{\pi}{4\sinh\pi}
 \big(l'(1/2)r_0(1/2)+l(1/2)r_0'(1/2)\big)
$$
with both derivatives in their own coordinates.

The three-term lag recurrence in `check.py` bounds future coefficients geometrically, so it also bounds both midpoint derivative tails. The elementary bounds use $\pi=16\arctan(1/5)-4\arctan(1/239)$, alternating arctangent series and the decreasing tail ratios of the hyperbolic sine series. Output reproduced with Python's standard library:

```text
0.158248175382253268 < |r(1)| < 0.158248175382253269
0.099915372160268665 < P(1) < 0.099915372160268666
```

The program checks one point. The all-strength result follows from the analytic identities and inequalities in `proof.md`.
