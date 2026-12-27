# PC-091084 research and reproduction log

**27 December 2026, local date.** The task concerns [Physics Commons issue 9438](https://github.com/OpenRSI-Foundation/physics-commons/issues/9438). The input was the local issue snapshot PC-091084 and the supplied TeX of Zhang and Cui, [Optimal distant transfer in a quantum walk](https://github.com/DelicateNorman/quantum-walk-front-phase/blob/64738310e236064035885241de001e4d04db4173/proof.pdf). Both local sources were read. The web reader could not resolve the issue or pinned TeX URL independently. No upstream action or acceptance is claimed.

## Scope and provenance

The starting point was the reduction and root argument in ZC §§2–7. ZC §§8–9 also give certified examples and a diameter cutoff. Their reported local optima do not imply global optimality. We used their shifted-line quadrature idea on a different grid and proved its bounds for the current box. The global comparison in the accompanying [proof](solution.md) uses new interval estimates relative to this supplied note. The upper bounds include unbounded gap boxes directly. We need no uniqueness result in the two controls remaining once \(b=0\).

A first exploratory calculation looked at root intervals in phase coordinates. The two-radian endpoint bound removed most distant configurations. For the remaining small gaps it helped to retain cancellation inside each interval and rotate the exterior rays separately. Floating-point optimization and the preliminary search were used only for choosing bounds. The initial interval implementation used the ZC finite cutoff and passed. The final implementation covers every nonnegative gap triple, with no cutoff. Both final runs below used the same source. There is no statistical tolerance or random seed.

## Literature checks

Search on the web, 27 December 2026, included the phrases “swallowtail integral global maximum intensity diffraction”, “swallowtail diffraction catastrophe intensity maximum”, “swallowtail oscillatory integrals maxima sharp polynomial degree five”, and “quantum-walk-front-phase”. We also inspected the following material.

- [NIST DLMF §36.2](https://dlmf.nist.gov/36.2) gives the catastrophe conventions, the designation \(K=3\) and the role of contour rotation. The normalization here follows the question.
- The abstracts of H. Bhandari and P. Durganandini, [arXiv:1903.07838](https://arxiv.org/abs/1903.07838) and [arXiv:2101.11240](https://arxiv.org/abs/2101.11240), concern the propagation and scaling of fronts in finite-range walks. These abstracts were used for context only.
- The material returned from [Berry and Howls on Stokes surfaces](https://michaelberryphysics.wordpress.com/wp-content/uploads/2013/07/berry204.pdf) concerns the saddle structure of diffraction catastrophes. Only the relevant search excerpts were examined.

These limited searches did not identify a previous proof of the specific global comparison. They do not establish priority. The mathematics is documented independently of the search.

## Reproduction

The WSL Linux run used Python 3.12.3 and g++ 13.3.0 on x86-64, with binary64 and round-to-nearest. Run the following in this directory.

~~~sh
python3 -B check.py --both
~~~

The Python standard-library driver checks the primitive identities, the tilted-ray coefficients and selected rational error bounds, then builds the C++17 checker in a temporary directory. It uses `-O3 -Wall -Wextra -ffp-contract=off -fno-fast-math`. The second build additionally uses `-DONE_ULP`. Neither build gave a compiler diagnostic. Elapsed run time including the two builds was 22.35 seconds. Both ended in `PASS`. Each run uses the same mathematics and program structure, so this is a check of sensitivity to the rounding implementation.

| Measured enclosure endpoint | Padded binary64 | Outward nextafter |
|---|---:|---:|
| Trial real lower | 3.9052313640266 | 3.9052313640372 |
| Worst excluded amplitude upper | 3.9050219822118 | 3.9050219820988 |
| Smallest lower endpoint of \(D=-2I_{bb}\) | 0.0089034666672045 | 0.008903467384541 |

Decimals here are as printed. The comparisons in the source are made directly to zero and to the exact dyadic threshold \(15995/4096\). Both runs gave 3872 curvature leaves at depth 4 and 1792 at depth 5, satisfying \(3872/8^4+1792/8^5=1\).

| Depth | Reflected | Inside \(K\) | Excluded by amplitude |
|---:|---:|---:|---:|
| 0 | 2 | 0 | 1 |
| 1 | 3 | 0 | 5 |
| 2 | 7 | 0 | 38 |
| 3 | 13 | 0 | 69 |
| 4 | 26 | 0 | 238 |
| 5 | 62 | 0 | 593 |
| 6 | 150 | 0 | 2906 |
| 7 | 280 | 10 | 9880 |
| 8 | 274 | 210 | 8835 |
| 9 | 218 | 1077 | 5140 |
| 10 | 270 | 1815 | 7391 |
| 11 | 200 | 2048 | 6232 |
| **Total** | **1505** | **5160** | **41328** |

The finite calculation is part of a computer-assisted proof under the stated arithmetic assumptions. It has no formal proof-assistant certificate. Reproducing the run checks the numerical comparisons. Review of the inequalities and the cover logic remains a separate task.

## SHA-256 fingerprints

~~~text
C57B36024E99C19C51C3B294814358B9605017394B6D783056759FB99868AD70  input 91084.json
B60C85FE9821AA0D860F67C7105E4A21BB486A76A446D20AAD21B9643B88B7E1  input prior.tex
234AEC32482F747E1C7F0E7586225A53B048E3B56AB1AC692BC17A3E98C65686  check.cpp
7CDABCBDB4B0A0E3259AECF401B47458BEBB24D9D699AE0C3A6E69B9B7F5C0FB  check.py
16301DB6639E9EBE4CC48097A58A04C1C499287F8AE4EDA166C578C07BCF37A7  proof.md
~~~

## Integration on 27 December 2026

I checked the current question and linked proposal, including the official assignment. A GitHub search using both forms of the PC number in titles, bodies and comments found the proposal and no competing solution at the time of the check. This does not establish worldwide priority. See audit.md for the scope of independent review. The development version of the proof appears in the selected trace.

The cubic variation in Section 1 now explains why the possible imaginary part of the quadratic moment does not change the test. Section 2.2 specifies the one-sided invariant of the width bisection. The display delimiters have been converted for publication. Review hashes refer to the earlier proof reproduced in the work record. Both code files are unchanged.
