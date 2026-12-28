# PC-91127 technical record

27 December 2026, UTC. The target is the normalized leading nonanalytic branch defined in [Issue 9794](https://github.com/OpenRSI-Foundation/physics-commons/issues/9794). No statement on the accuracy of the full four-point correlator is used.

| Time | Work performed |
|---|---|
| 07:08 | Read the statement, [Zhang and Cui's fixed source](https://github.com/DelicateNorman/collider-moments/blob/78f9b09d98670250da00a6ae1eddb91ffccba473/proof.md) and its [guide](https://github.com/DelicateNorman/collider-moments/blob/78f9b09d98670250da00a6ae1eddb91ffccba473/README.md). Identified the gap between their coefficient-controlled construction and their slit-domain growth obstruction. |
| 07:08–07:09 | Formulated the combined growth constraints as zero on the interval, a constant cap on the unit circle, and logarithmic growth at infinity. For the radial complex derivative $H$, the two squared branches have sum one and product $-\eta^2 z/(1-z)^2$. Derived the normal derivative and the frequency crossing. A first numerical quadrature on the negative radius gave a limit near $0.08459147$. |
| 07:09–07:11 | Checked the principal branches and radial jumps on the circle. Compared with the interval Green function to control the endpoint at one. Derived a weighted Cauchy–Riemann correction of the oscillatory cutoff with strict slack in degree and coefficient norm. Checked the issue records and mathematical background described below. |
| 07:11–07:12 | Direct interval integration of the negative-radius formula with python-flint 0.9.0, 200-bit working precision and bisection gave $\eta\approx0.435744126502623246867268059403$ and $2A(Y)\approx0.084591465926378924554744077319$. Derived an independent positive-series representation for $T$ by the differential equation for $2\sin(\arcsin(s)/2)$. Implemented and ran the rational enclosure in the accompanying script. |
| 07:12–07:14 | Wrote the proof, including the finite positive-spectrum reduction, the growth function, the local obstruction, the weighted approximation and numerical enclosure. |
| 07:16–07:17 | Rechecked the source version and issue searches. Reviewed the uniform estimate on radius-$N^{-2}$ disks, the integrability threshold at infinity and the coefficient bound. Repeated the rational enclosure with Python optimization enabled. |

## Prior work and scope of the comparison

The [pinned proposal](https://github.com/DelicateNorman/collider-moments/tree/78f9b09d98670250da00a6ae1eddb91ffccba473) provides the exact convex duality, the envelope, the rescaled sign obstruction, the exact and high-precision limits, and the finite-order and asymptotic comparisons quoted in the proof. It gives separate bounds at $\log 2$. At 07:16–07:17 UTC the [public repository](https://github.com/DelicateNorman/collider-moments) listed one branch and the same commit as its head. The fetched default-branch proof agreed with the pinned text. The proposal comments contained the acknowledgment and [acceptance](https://github.com/OpenRSI-Foundation/physics-commons/issues/9794#issuecomment-8114469685). Physics Commons searches for `PC-91127`, `9794` with `Wilson`, `primordial` with `N-bit`, and `Wilson` with `oscillation` returned the proposal and, in the last search, an unrelated [Dirac spectral gap submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/6892). No competing solution to this question was identified in the searches.

* [Li and Xianyu, Section 7.1](https://arxiv.org/html/2609.20925v1#S7.SS1) describe reconstruction of a mass spectrum using the rational spectral density and Padé approximants. A specified finite number of poles can be obtained from sufficiently many exact coefficients. The target here allows the support size to grow and the observable itself to change with the order.
* The record of [Calisto et al.](https://arxiv.org/abs/2604.15423) concerns extracting a heavy spectrum from low-energy coefficients. The records of [Fan and Li](https://arxiv.org/abs/2207.13008) and [Gerth et al.](https://arxiv.org/abs/2104.06029) concern sparse mixture recovery in transportation distance and ill-posedness of the Hausdorff moment map in an $L^2$ setting, respectively. These comparisons use the abstracts and the stated recovery targets.
* [Magnússon, Sigurðsson and Snorrason, proof of Theorem 1.2](https://arxiv.org/pdf/2306.02486#page=7) use weighted $\bar\partial$ estimates for polynomial approximation. This is a methodological predecessor. The proof here includes the one-dimensional estimate and verifies the weight, the oscillatory cutoff, the normal-derivative threshold and the budget explicitly. For another use of rescaled entire approximants see [Lubinsky on Bernstein constants](https://lubinsky.math.gatech.edu/Research%20papers/BrnstnDec05CA.pdf).
* Additional searches covered weighted extremal functions on intervals and circles, exponentially small singular values of Hilbert matrices, and best polynomial approximation of oscillatory functions. I found no determination of the requested limit in the material checked. This search does not certify universal priority of the auxiliary complex-variable formulas.

## Reproduction

Run `python -B check.py` with Python 3.10 or newer. The calculation uses only integers and exact fractions. The comparison tests do not depend on Python assertions. The primary test and the optimized run both produced

```text
0.435744126502623246867268 < eta < 0.435744126502623246867269
1.3146292600769106952998 < y < 1.3146292600769106953000
0.08459146592637892455 < limit < 0.08459146592637892456
```

The direct numerical integration used the substitution $r=t^2$ in the negative-radius primitive, with integrand
$$
 \frac{2\eta}{1+t^2}
 \sqrt{\frac{2}{1+\sqrt{1-(2\eta t/(1+t^2))^2}}},\quad 0\le t\le1.
$$
The submitted rational check instead uses the convergent series in Section 5. Its enclosures concern the value of the formula. The lower and upper bounds on the original optimization problems are analytic.

## Source clarification, 28 December 2026

The retained copy of the statement used at the start of the work contains 0.07515 and 0.09546. It does not contain 0.08459. The [solution thread](https://github.com/OpenRSI-Foundation/physics-commons/issues/10525) opened at 08:14:48 UTC on 27 December. The [review comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/9794#issuecomment-8115694972) appeared at 08:17:39 UTC. These timestamps do not determine when the listing changed or when the review calculation was made. The revised text credits the review's lower bound without asserting priority for it.
