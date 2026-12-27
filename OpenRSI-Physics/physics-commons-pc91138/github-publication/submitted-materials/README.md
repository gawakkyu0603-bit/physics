# Uniform prism counts with obtuse angles and curved walls

Yohtaro Soga · Independent researcher · [Physics Commons PC-91138](https://github.com/OpenRSI-Foundation/physics-commons/issues/10064#issuecomment-8117316357)

The same two-term count, with the corner contributions added, holds uniformly for angles in compact subsets of (0,2 pi) under the geometric controls in (A1)-(A2). Multiple separated free segments and holes are allowed. The O(T^(2/3)) remainder persists for C^(1,gamma) walls with gamma > 1/2. The general modulus bound gives an o(T) remainder even with only an angular modulus tending to zero. The proof reduces the strip to one propagating mode and determines an end integral by an auxiliary length average, then compares curved ends to sectors.

Read [the main paper](solution.md) and [the extended theorem and its proof](extension.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10064) is stated at the start. The additional result is a geometric extension. I do not claim priority for the original formula or a smaller exponent. Angles above pi refer to the mathematical mixed boundary problem. The finite diagnostics do not prove the asymptotics.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py
python -B check_extension.py

Codex (GPT-6) with adversarial review of the base proof and extension. Python standard library for finite checks. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Run both scripts for reproduction. See the priority comparison in log.md.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
