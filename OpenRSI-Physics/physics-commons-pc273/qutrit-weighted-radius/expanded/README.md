# Exact qutrit correction within radius 1/75 of two prescribed errors

Yohtaro Soga · Independent researcher · 19 December 2026

[Five-page proof](weighted.pdf) · [LaTeX](weighted.tex) · [Inputs](sites.csv) · [Recorded verification](verification.txt) · [Sources and methods](log.md)

For the two fixed diagonal matrices in Table 1, every independent complex perturbation of each matrix of operator norm at most **1/75** admits an exact three-dimensional correcting code. The code may depend on the two perturbations. This is a partial result on PC-273. The original pair, published scale and the closed boundary are retained. Brouwer's theorem supplies existence. Convergence of an iteration at this radius, optimality and a universal theorem for all pairs in dimension eleven are outside the claim.

## What is new here

- [The rank-three comment on #29](https://github.com/OpenRSI-Foundation/physics-commons/issues/29#issuecomment-7346563396) and [#943](https://github.com/OpenRSI-Foundation/physics-commons/issues/943) give the pair and 1/80000. [The 1/400 supplement](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7697223307) gives trace elimination and structured Gram bounds.
- [Xinglang Zhang and Zhiqing Cui, review #2632](https://github.com/OpenRSI-Foundation/physics-commons/issues/2632) give 1/120 with a new partition and a weighted physical estimate. The present proof keeps their partition and base frame. It weights each entry of the horizontal displacement, assigns six weights to physical columns and combines a rowwise rank-one bound with the mixed and scalar estimates. The radius increases by 60% over 1/120.

## Reproduce the certificate

Use a standard Python 3.9 or later interpreter without optimization. From this directory run

~~~text
python -B verify.py
python -B audit.py
~~~

The two checks are independent implementations. Both use exact fractions and need no network, third-party packages or optimizer. Compare the output with [verification.txt](verification.txt). Sites are numbered 1 through 11. Columns and groups are numbered 0 through 2.

1. [verify.py](verify.py) reads [sites.csv](sites.csv) and uses the block proof in the paper. The last three entries in each data row are 100 times the metric weights. The six physical weights are given in equation (2).
2. [audit.py](audit.py) carries its own copy of Table 1. It eliminates one site per group, builds the full derivative in 48 real horizontal coordinates, and differentiates the physical map in 132 real directions. The two 32-dimensional tests use a nonorthonormal trace-free basis with its metric. The audit checks the quadratic form on all nine Hermitian coordinates before restricting to rank one.

The scripts verify the finite inequalities used by the analytical argument. No Lean verification, external review or acceptance of this stronger bound is claimed. To build the paper run `pdflatex -no-shell-escape weighted.tex` twice with TeX Live, Palatino and Helvetica. PDF metadata may vary.

[SHA256SUMS](SHA256SUMS) covers every other file here. Text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The original Python scripts are licensed under [Apache-2.0](LICENSE-APACHE-2.0.txt).
