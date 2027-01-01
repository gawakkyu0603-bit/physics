# OSTQD 2 · Sampling uncertainty for F3

Run `python relative_se.py` to obtain first-order relative standard errors for the plug-in cumulants of 100,000 independent paths. The calculation uses the analytic law for the F3 increments. It derives centered moments up to order eight from cumulants and evaluates the variance of the influence polynomial for each order. Divide its square root by the absolute cumulant and the square root of the path count.

| T | K₂ | K₃ | K₄ |
|---|---:|---:|---:|
| 1/12 | 0.45% | 4.34% | 30.69% |
| 1/(24π²) | 0.55% | 2.08% | 6.28% |

These are model-based asymptotic estimates. They do not measure discretization bias or supply empirical confidence bands for correlated time points. The relatively large K₄ uncertainty limits the precision of a single run.
