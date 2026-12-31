# Additional record for explicit thermal lengths

Times are approximate, UTC on 2026-12-31. This note supplements the asymptotic research record. No new literature input is needed beyond the spectrum and thermal balance cited in finite.md.

* 08:33–08:36. Exploratory floating-point calculations evaluated two-interval candidates and compared the norm of the orthogonal response with the loss in the direction of a stationary candidate. A crude triangle bound failed at the weak-diffusion end. Separate bounds for small losses near cuts and larger losses by positive-part integrals gave a test with numerical slack in the interior. Sampling was used only to select trial boxes, multipliers and quadrature cell sizes.
* 08:36–08:40. Used the existing python-flint 0.9.0 installation. Implemented the full spectral tail majorants and interval checks in finite.py. The first length-1 attempt could not enclose a balance curve tightly enough. A second attempt enclosed the curve but failed an initially chosen bound of 0.27 for the sum of small-loss coefficients. The analytic comparison in finite.md proves that 0.30 suffices at loss 0.002 and below. The new interval checks verify this sufficient inequality.
* 08:40–08:43. Differentiation of the homogeneous primitive with respect to thermal length and differentiation of the stationary equation along its second width tightened the enclosures. Some trial ranges were too large to certify. The final calculation verifies both reported closed intervals, including every length within them. It uses no interpolation between sampled thermal lengths.
* 08:44–08:47. For candidates with an interior second strip, the four-variable inclusion in detached.md replaced the two-width balance curve. The first direct estimate failed near the unlit clamp because separate first-derivative bounds lost cancellation. Bounding the derivative of the combined switching function before taking absolute values resolved this issue. The radius at center 0.12 was reduced to 0.000005 after the larger box failed inclusion. All three final boxes passed.
* The scripts use integer indices and decimal strings as inputs to Arb. The displayed integral estimates use float conversions for readability only. Assertions are implemented by explicit exceptions. No empirical optimum, approximate zero, or solver convergence flag is used as a proof step.

## Reproduction and limits

With Python 3.10+ and python-flint 0.9.0 in the Python environment, run the following from the directory containing both scripts.

```text
python -I -B finite.py
python -I -B detached.py
```

Both scripts were run with the same sources in this directory, with the existing package path supplied explicitly in the local test environment. The first run checks centers 0.2 and 1 and the second checks 0.08, 0.10 and 0.12. The comparison inequalities and upward-rounded results are given in finite.md and detached.md. Together they certify five concrete closed intervals. The asymptotic result in proof.md is independent of both calculations.

The compact-region analysis remains incomplete. A change in the number of interior cuts can make a clamp derivative vanish, so certificates that assume a simple endpoint require a separate transition argument. The explicit intervals and the two unspecified asymptotic ranges do not constitute a cover of all positive thermal lengths.
