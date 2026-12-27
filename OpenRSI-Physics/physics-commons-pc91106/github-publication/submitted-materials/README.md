# Two global classes of detunings satisfying the axial polarization bound

Yohtaro Soga · Independent researcher · [Physics Commons PC-91106](https://github.com/OpenRSI-Foundation/physics-commons/issues/9733#issuecomment-8112295247)

The axial bound holds for |f| <= 1/96 with all other coefficients arbitrary. It also holds for |d|+|e| sufficiently small with all other coefficients arbitrary, including f. The axial value is attained in each class. I do not claim the ranges of detunings are optimal. The second class uses a strictly decreasing sum of two perpendicular-ray optima when the linear terms vanish.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9733) is stated at the start. The first estimate uses exact integer and rational checks. For d=e=0 the proof is analytic. Compactness extends it to a uniform positive neighborhood in d,e without an explicit radius. The scalar relaxation alone fails for unrestricted mixed detunings.

## Reproduction

Run the following in this directory with assertions enabled.

    python3 -B check.py
    g++ -std=c++17 -O3 -Wall -Wextra -fsanitize=undefined -fno-sanitize-recover=undefined verify.cpp -o verify
    ./verify

Codex (GPT-6), a research worker and a separate adversarial AI reviewer. Python standard library and a C++17 compiler with 128-bit integer support. NumPy and SciPy were used for exploration. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Both check.py and the C++ verifier are required. The optional rays.py needs NumPy 2 and SciPy and is exploratory only.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
