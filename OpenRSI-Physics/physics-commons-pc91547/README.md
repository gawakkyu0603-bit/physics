# PC-91547 — Uniform comparison near equal waiting times

Yohtaro Soga · Independent researcher

[Proof](proof.md) · [Large-time extension](extension.md) · [Work log](log.md) · [Exact checks](check.py) · [Output](check_output.txt)

**Partial result.** For every nonconstant periodic sample of positive waiting means normalized to average one, the quadratic response at the homogeneous sample is strictly positive for every integer threshold and every positive time. For a given integer $k\ge2$, the full nonlinear comparison holds strictly at every positive time when $\max_i|m_i-1|\le10^{-6}/k^3$, uniformly in the period. For $t\ge k^2$ the condition $\max_i|m_i-1|\le10^{-7}$ suffices. At any fixed period $n\ge5$, the explicit condition $\max_i|m_i-1|\le10^{-6}/(n-1)^3$ covers all thresholds and times.

The [question](https://github.com/OpenRSI-Foundation/physics-commons/issues/15648) asks for arbitrary contrasts. This note does not resolve that general case. It builds on the clock, smallest-threshold theorem and first-passage reduction of [Zhang and Cui, fixed note, Sections 2–4](https://github.com/DelicateNorman/periodic-trap-displacement/blob/644e8c06ca718f574ecd4f01c87ddaba2aa336cf/proof.md). The two main estimates control the clock expansion at short times and the complex resolvent remainder at long times. The same positive quadratic kernel serves as a lower bound in both ranges.

The [large-time extension](extension.md) allows **arbitrary ratios** of the waiting means. Write $P$ for the range of the partial sums of $m_i-1$ over the cell. For $t\ge10^{13}P^2$ the comparison is strict for every integer $1\le k\le\sqrt t$. This cutoff is explicit, and $P\le n-1$. The earlier source proves eventual positivity for all thresholds at a non-explicit time depending on the sample.

## Verification

The problem is designated for expert review. The proof is analytic. Run the following optional checks with Python 3.9 or later in this directory.

```text
python -I check.py
```

The program compares exact rational Fourier-mode coefficients by two methods. One propagates the simple walk and averages the holding fractions over the simplex. The other expands the closed resolvent expression. The finite tests do not replace the argument for unrestricted indices. No external libraries are required.


## Records and licenses

[Internal review](audit.md). For the independent Laplace-space check run `python -I audit_trap.py` (standard library, floating point). See [its output](audit_output.txt).

The analysis and numerical work used OpenAI Codex, with separate agent review. The [research record](trajectory/session.jsonl) is a selection of timestamped tool inputs and outputs from the original solver. See [scope and omissions](trajectory/manifest.json) and the [work log](log.md). Draft excerpts may differ from the final proof.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
