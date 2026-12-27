# Pressure-horizon recovery record

Selected times on 2026-12-27 UTC. The result is partial. The unrestricted convergence and exact value of the original supremum are open in this work.

## Sources and milestones

- 07:24–07:25. Read [PC-91125](https://github.com/OpenRSI-Foundation/physics-commons/issues/9764), the local snapshot of [the pinned Zhang–Cui note](https://github.com/DelicateNorman/filtration-horizon/blob/b47449ee5957edd682681c918ec4ab062e681310/proof.md) and the relevant direct-extrapolation result of [Brown and Grabovsky, Theorem 2.1](https://arxiv.org/pdf/2401.15178). The latter concerns discrepancies of completely monotone functions. Its slit exponent motivates a comparison, without directly applying to this nonlinear moving-target problem.
- 07:26–07:28. Distinguished the unshifted continuation from the exponentially tilted recovery. The unshifted coefficient is $2/\pi$, while exponential tilting naturally moves the slit to $[1,2]$. Derived the constant potential on this slit and finite products converging to the flat exponential in the open half-plane.
- 07:29. Obtained the weighted Plancherel estimate for variations of the forcing, and a six-dimensional Fourier-gap characterization enabling Bessel approximation. GitHub searches for the exact PC identifier returned the proposing issue. Searches involving “filtration-horizon”, “temperature-ratio” and pressure, and web queries concerning slit potentials, Blaschke products and Laplace extrapolation gave no other solution located in this check. The [issue comments](https://github.com/OpenRSI-Foundation/physics-commons/issues/9764#issuecomment-8114465517) showed the intake and acceptance. These are limited search observations.
- 07:30–07:32. Wrote [recovery.md](recovery.md). Sections 2 and 6 adapt the pinned inverse and normalization. Sections 3–5 give the product correction, its norm control and density in the variation norm. The new sufficient rate in the locally invertible class is $\kappa_*=1.18641529\ldots$.
- 07:33–07:35. Wrote [sharp-class.md](solution.md). A reciprocal variable preserves the exponential coefficient with the moment weights in the necessary bound. A bounded-variation approximation using measure derivatives extends the conditional recovery to jump discontinuities and gives an exact profile characterization for the stated restricted families.
- 07:36. Ran [check_recovery.py](check.py) on Python 3.14.11 with NumPy 2.4.2 and SciPy 1.17.1. The two analytic arguments do not depend on floating-point error estimates.

## Reproduction and interpretation

Run `python -B check_recovery.py` in this directory. For $\kappa_*$ the script uses rational alternating arctangent bounds in Machin's identity and the positive complete elliptic integral series. The remaining output is numerical consistency testing. It integrates 24 Bessel profiles and five values of the logarithmic potential, then samples a horizontal segment near the slit and five points in the open half-plane for products with $a=1.5$.

```
kappa_star in 1186415292329770217 1186415292329770218 times 1e-18
Laplace / Bessel checks: 24 passed
constant-potential checks: 5 passed
L=  64  nodes= 32  sampled min rate=1.1055164  max point error=0.0346197
L= 128  nodes= 65  sampled min rate=1.1227901  max point error=0.0163067
L= 256  nodes=131  sampled min rate=1.1314270  max point error=0.0072132
L= 512  nodes=263  sampled min rate=1.1357454  max point error=0.00268247
L=1024  nodes=527  sampled min rate=1.1379046  max point error=0.000421148
```

The products' uniform bound on a complex neighborhood is proved by the truncated potential argument. The sampled points alone would not imply it. No numerical Banach inverse has been used to manufacture a finite plasma example. The construction of positive feasible profiles is existential.

## Version identifiers

| File | SHA-256 |
|---|---|
| Pinned local prior.md | `00041B48DF4DA764D76C01F843CAA4C042ED9027D274E5B32BAEC58F8E2D8C20` |
| recovery.md | `F5BD609330E8A288D34A27FCAF0B09CDD1126F39D24D1E438E5836748725F6D2` |
| sharp-class.md | `40029ECCBB4ACBF382BD5A9BD4C7B0717F4602082B7AFC55AD6AD722F3941284` |
| check_recovery.py | `30D9DAEEE2951AF1071D45F7358E63A4439B6C94543AC2C0A542A5AA7C250175` |
