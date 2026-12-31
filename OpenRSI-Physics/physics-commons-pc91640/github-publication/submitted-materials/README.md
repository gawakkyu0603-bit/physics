# Local additivity beyond quadratic growth for singular Rényi minima

Yohtaro Soga · Independent researcher

## Two results for PC-91640

[Li, proposal #15993](https://github.com/OpenRSI-Foundation/physics-commons/issues/15993). [Yang and Gour](https://arxiv.org/abs/2612.06433) proved the invertible and quadratic-growth results. I use their coefficient comparison, semidefinite tensor contraction and singular regular form. The additions concern their question on p. 21.

I obtain two sufficient conditions for preservation of local minimality throughout 1/2 < α < 1, with no quadratic-growth assumption.

1. Say a normalized input matrix X admits a right copy if its subspace contains a unit B with `XB* = 0` and `BB* = XX*`, where `*` denotes adjoint. Use the adjoint subspace for left copies. Local minimality tensorizes unless the two factors admit copies on a common side. In particular one projectively strict factor suffices, even when both factors are singular and arbitrarily flat. A common copy characterizes failure of a strict mixed curvature test, not failure of local minimality.
2. Even with common copies, local minimality tensorizes if both matrices have full row rank after deleting common zero rows in each subspace. This also holds after taking both adjoints. The rectangular argument allows a whole family of minima with the same output.

The first argument shifts the product using one factor's norming functional. This cancels the linear term exactly. A moving-base lower bound for singular inputs and the equality analysis of Yang and Gour's curvature comparison then suffice. The second argument uses a positive dual matrix and estimates conditional outputs. Examples include two singular strict minima with zero regular Hessian, and a rectangular matrix space with both a flat family and quartic growth.

The remaining case includes common copies with varying support outside the two fixed-support regimes. There is no claim at order 1/2 or about global additivity.

## Contents

- [Main proof](proof.md) and [separate verification of the moving-base estimate](lower.md).
- [Rectangular theorem](rectangular/proof.md) and [a coupled example with six columns](rectangular/example.md).
- Internal reviews of the [main proof](review-main.md) and [rectangular extension](review-rectangular.md). Reviews refer to the indicated drafts by file name and hash. Within the rectangular appendix, proof.md means rectangular/proof.md.

## Reproduction

Run the following commands from the archive root with Python 3 and NumPy. The third one uses only the standard library.

~~~sh
python -B check.py
python -B examples.py
python -B rectangular/check.py
python -B spectra.py
~~~

Compare with [moving-base diagnostics](check-output.txt), [singular examples](examples-output.txt), [exact arithmetic](rectangular/check-output.txt) and [dual spectra](spectra-output.txt). The universal claims rely on the proofs. SHA256SUMS covers every other file.

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. Work log in log.md and an incomplete verification extract in trace/session.jsonl (eight events, complete=false). This extract includes the four verification runs, not the original prompt or complete derivation history.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
