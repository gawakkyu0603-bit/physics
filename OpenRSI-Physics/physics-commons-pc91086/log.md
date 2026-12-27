# PC-91086 research record

27 December 2026, UTC. This is a condensed record of the sources, claims and reproducibility checks. It excludes internal reasoning, private configuration and unrelated activity.

## Scope and sources

- 04:37. The local record latest23/91086.json and [issue #9578](https://github.com/OpenRSI-Foundation/physics-commons/issues/9578) specify separate optima at successive sizes. The two visible comments were an automated acknowledgment and the problem-number assignment. The acknowledgment points to a catalyst-dimension problem, which uses a different resource model.
- 04:37–04:38. Read the full [Zhang–Cui paper source](https://github.com/DelicateNorman/qutrit-marginal-work/blob/6e8347241e69a4d91fcc297cec18645230217b5e/proof.tex), blob 984435648f38021f436f3c0096ce677221a9d3c0, and its [audit](https://github.com/DelicateNorman/qutrit-marginal-work/blob/6e8347241e69a4d91fcc297cec18645230217b5e/audit.md) and [development notes](https://github.com/DelicateNorman/qutrit-marginal-work/blob/6e8347241e69a4d91fcc297cec18645230217b5e/log.md). The earlier results include the Fourier model, the continuous block observable, an orbit reduction with a vanishing error per block, qualitative exclusion of a quadratic-field energy, and repeated positive increments.
- 04:38–04:40. GitHub issue searches in OpenRSI-Foundation/physics-commons used the phrases "PC-91086", "PC-091086", "qutrit-marginal-work" and the pair "cumulative" and "qutrit". The only relevant match was #9578. Public web queries included "cumulative excess marginal work" qutrit battery, "Incremental work from qutrit batteries" Fibonacci, ergotropy qutrit passive states finite-size marginal incremental work, and Fibonacci nonzero digits beta expansions sparse Pisot real numbers. Searches for the arithmetic input used explicit lower bounds linear forms in logarithms algebraic coefficients Baker Waldschmidt degree D height. No solution or matching quantitative lower bound for this specific Gibbs mean was identified in that search. This is a limited overlap check.
- The [Alicki–Fannes abstract](https://arxiv.org/abs/1211.1209) concerns the limiting work per copy. The [Gelfond bibliographic record](https://www.mathnet.ru/eng/im4924) identifies the classical qualitative theorem used in the problem materials. The decisive quantitative source is [Philippon and Waldschmidt, Theorem 2.1](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/Durham1986PW.pdf#page=2). The printed pp. 280–285 were inspected in the authors' scan, particularly the admissible parameters on pp. 282–283. The general theorem permits algebraic coefficients, including the golden ratio. Its integer-coefficient specialization would not suffice.

## Mathematical and computational checks

- 04:38–04:40. The nearest-integer recurrence gives quadratic-integer approximants that stay fixed across a zero run. Quantitative separation follows by constructing a nearby algebraic base with a controlled absolute height and applying the two-logarithm estimate. This bounds the next nonzero index exponentially in the present index. A power-law lower bound for the approximation error would give a stronger result but is not assumed.
- 04:40–04:42. The companion script uses integer arithmetic in the basis $1,\varphi$ and 2048-bit Arb balls. A Newton iterate supplies the center of an entropy bracket. Strict opposite signs at its ends and monotonicity certify the enclosing interval. The four prior mode bounds pass. Among indices 2 through 1152 the code certifies 306 nonzero recurrence errors, with largest spacing 12 between successive nonzero indices in this sample. Six algebraic comparison equations have opposite signs at the tested interval endpoints.
- 04:42–04:45. The paper gives a quantitative version of the block expansion and converts its absolutely summable errors into a bounded cumulative discrepancy. The short-word criterion and zero-dimensional exceptional set follow from the bounded two-sided recurrence. No equidistribution or pattern-frequency result for the particular energy is claimed.

## Reproduction

With Python and python-flint 0.9.0 available, run the following command in this directory with assertions enabled.

    python -B check.py

The recorded output is in check-output.txt. The test uses no network resources. It checks a finite prefix and local comparisons. It provides no certification of an asymptotic density, the analytic estimates or the answer to the full conjecture.

## Final review

The reviewer checked the logarithm estimate against the printed theorem and reproduced the finite counts independently with 480 decimal digits. The release clarifies the role of the summable error. The related [#8850](https://github.com/OpenRSI-Foundation/physics-commons/issues/8850) and [#9542](https://github.com/OpenRSI-Foundation/physics-commons/issues/9542) optimize catalyst dimension. The present unitary optimization uses no catalyst. A repeat search of both formats of the PC number found the original proposal only.
