# Sharp efficiency of a two-harmonic thermal Josephson diode

[Supplemented PDF · 29 December 2026](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261229/PC-91000.pdf) · [Source and verification](supplement-20261229/README.md) · [aiXiv](https://aixiv.science/abs/aixiv.261227.000009) · [aixiv.261227.000009v1.1](https://aixiv.science/abs/aixiv.261227.000009v1.1)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91000](https://github.com/OpenRSI-Foundation/physics-commons/issues/8970#issuecomment-8102035879)

**Answer.** The proposed quarter-period design is globally optimal for the absolute stationary peak-height efficiency. The bound uses the exact candidate in the question, with approximate value 0.3536322364000572.

Read [the proof](solution.md) and [the research record](log.md). The proof uses the candidate certified by [Zhang and Cui](https://github.com/DelicateNorman/thermal-diode/blob/578b13d2a2f5a9f92cadc3ec89aaf0c6361307b0/proof.md). It compares the height of any forward peak with a lower bound for the reverse peak. The proof covers every phase and allows changes in the maximizing biases.

## Reproduction

From this directory, on Linux x86-64 with GCC, FLINT 3 (including Arb), MPFR and GMP development headers, run

    g++ -std=c++17 -Wall -Wextra -O3 -ffp-contract=off -fno-fast-math check.cpp -lflint -lmpfr -lgmp -o check
    ./check

Use ordinary IEEE binary64 round-to-nearest with gradual underflow and assertions enabled. Do not use fast math or fused contraction. The program requires no additional files or network. It confirms the finite comparisons when it exits with status zero and prints `PASS all amplitude ranges and local comparison`. The analytical parts of the proof and the input theorem on the candidate are identified in the [manuscript](solution.md).

The [saved run](check-output.txt) used GCC 13.3.0, FLINT 3.0.1, MPFR 4.2.1 and GMP 6.3.0 in Ubuntu 24.04 under WSL. It took about 70 seconds. A Clang 18.1.3 build also passed. The same mathematical test on another machine may use different subdivisions if a floating-point proposal for a trial bias changes.

Prepared with OpenAI Codex (GPT-6). The verification consists of analysis and interval arithmetic. It does not include a proof assistant formalization.


See [the independent review](audit.md) and [the trace manifest](trace/manifest.json).

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
