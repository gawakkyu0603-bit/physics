# PC-91102 development and verification record

27 December 2026. Times below are approximate, JST. This selected record distinguishes the analytic proof from the floating-point diagnostics.

## Development

- **14:59.** Compared the saved proposal to live [issue 9701](https://github.com/OpenRSI-Foundation/physics-commons/issues/9701) and read its two comments. Read all 17 sections of the [fixed manuscript of Zhang and Cui](https://github.com/DelicateNorman/critical-dipole/blob/15223f65d5f77796b17f4e9f61821c28742d1f21/proof.md). The earlier note proves a sharp leading scale, including a lower bound allowing imperfect moments, and constructs rules using a growing band of unprescribed frequencies. Its finite designs and upper obstruction are not inputs to the new existence argument.
- **15:00–15:02.** Examined the exact inverse of the two Fourier copies when only a constant number of modes are free. The width multiplier has a jump at the frequency seam. In a weighted norm the direct bound is poor. Centering the cumulative discrepancy at half-integers identifies the limiting multiplier as $-i\,\mathrm{sgn}(\xi)/\pi$. An even grid allows an arbitrary total count by using the opposite site. Moving the grid size below $\Lambda$ by a bounded amount makes the discrepancy near zero a negative cubic. Smoothing its truncation produces a positive fourth-order remainder after removing the constant and quadratic parts of the transform.
- **15:02–15:04.** Wrote the proof with $R=M^{2/5}$. The scale requirements are $R^3/M\gg\log M$ to absorb remote rounding and $R^2/M=o(1)$ for the sine expansion. The inverse estimate uses spatial derivatives of the kernel rather than a bound on the full frequency jump. The same constant and first harmonic also restore the exact squared width of the sole wire at each of the first two nonempty grid sites.
- **15:04–15:06.** Checked literature and wrote the independent finite diagnostics below. A separate adversarial reading of the proof reported no fatal issue in the first pass and suggested explicitly spelling out the low-copy identity at negative signed frequencies. I added that identity and separated the notation for the lower box constant from the first site's count.

## Prior-work search

GitHub issue searches within Physics Commons used `PC-91102`, `PC-091102`, `critical-dipole`, and the combinations `dipole` with `equal currents` or `quadrature`. I examined the linked [solenoid problem, issue 3239](https://github.com/OpenRSI-Foundation/physics-commons/issues/3239). It fixes random positions and changes the currents. The present controls are the filament angles with fixed equal currents.

Web and arXiv searches used the problem number, equal-current dipole harmonics, equal-weight circle quadrature, trigonometric weights with zeros, Chebyshev-type quadrature, Jacobi weights and sharp asymptotic node counts. [Gilboa and Peled, Theorem 1.2](https://arxiv.org/pdf/1507.01505#page=4) estimates the required counts up to weight-dependent factors. The least local mass of the weight $1-\cos\theta$ at scale $1/n$ has order $n^{-3}$. [Kuijlaars, Theorem 2](https://doi.org/10.1016/0019-3577%2896%2981757-5) assumes a positive analytic density on the circle, which excludes this zero. I checked the theorem statements. [Li, Wang and Zhu](https://arxiv.org/abs/2411.16068) provide magnet-design context. Only their abstract was available in this search. No competing resolution of the bounded-prefactor question appeared in the results I examined. These searches do not establish global priority.

## Finite diagnostics

Run `python -B check.py` with NumPy and assertions enabled. The local run used Python 3.14.11 and NumPy 2.4.2. The cumulative counts are constructed from the direct grid sums, and the Fourier inversion uses the positive sign via NumPy's inverse transform. At sites $|j|\ge2$ the printed columns after $M,N$ give the minimum and maximum of the corrected smooth squared widths divided by $\sigma V_j$, the maximum absolute rounding change in those units, and the minimum of $(s_j-d_j^2/c_j)/(\sigma V_j)$ after rounding at the linear stage.

```text
    M            N     base min/max   rounding    margin
  128       111302 0.120892 0.488321 0.018506 0.034092
      direct moment check, degree 126, max error 4.515e-15
  256       870021 0.119710 0.494165 0.017873 0.062478
      direct moment check, degree 254, max error 6.297e-15
  512      6879544 0.119235 0.501929 0.019065 0.080427
      direct moment check, degree 510, max error 8.040e-15
 1024     54715749 0.119124 0.506259 0.018600 0.092204
      direct moment check, degree 1022, max error 1.959e-14
 2048    436447332 0.119209 0.511091 0.008572 0.099078
 4096   3486471515 0.117252 0.514365 0.009206 0.103863
 8192  27871358518 0.115252 0.517713 0.009686 0.106367
```

For the first four rows the script also performs 40 iterations with the displacement series cut after power 24. It then evaluates every requested moment directly from the displaced angles and multiplicities with complex exponentials. The reported errors refer to these approximate moments. Neither convergence of the iteration nor exactness at these particular finite sizes follows from the test. The proof uses an infinite convergent series and Brouwer's fixed point theorem for all sufficiently large sizes.
