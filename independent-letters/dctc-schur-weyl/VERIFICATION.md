# Verification scope

Run the commands in the [reproduction guide](materials/README.md) from the materials directory. Verify the distributed files with `sha256sum -c SHA256SUMS` before rerunning a generator in a working copy.

| Evidence | Scope | Boundary |
| --- | --- | --- |
| [Manuscript](materials/paper/main.pdf), Sections 2–5 and Appendix A | Conservation, uniqueness, spectral strata, genericity, restrictions, clock constructions and the fixed-dimension obstruction | The classification outside the specified families is open. |
| [Lean source](materials/lean/DCTCClassL6.lean) and Table 4 | Eight algebraic theorems among 26 audited declarations | The file does not formalize the entire argument. |
| [Python suite](materials/scripts/verify_dctc_class_l6.py) | Exact observability minors modulo 1009 give 982, 387 and 194 for (2,4), (3,9) and (2,8). | The nonzero minors use the specified generators and permutation convention. |
| [Deterministic results](materials/results/verification_report.json) | Seven parts including boundary controls, perturbations and 203 direct solves per clock | Numerical tolerances and sample counts apply to the recorded runs. |
| [Figures](materials/scripts/generate_figures.py) | Reproduce the three plots from the JSON output. | Rendering can depend on fonts and the plotting library. |

The formal scope and analytical steps are distinguished on page 25. The numerical protocol is on page 26. Website validation checks file identity, generated links and rendering.
