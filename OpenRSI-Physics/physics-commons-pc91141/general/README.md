# Counterexamples for every number of stellar points from five onwards

Yohtaro Soga · Independent researcher · [Physics Commons PC-91141](https://github.com/OpenRSI-Foundation/physics-commons/issues/10113#issuecomment-8117897995)

For each n >= 5 two centered positive images have exactly n sites each. Their pair signals agree at all baselines. Under contraction by h their transport distance up to inversion has order h, whereas the supremum difference of real triple signals has order h^(2n+2). Thus d^(2n)/E is unbounded. Two factors of degrees a and b with a+b=n and b-a in {1,2} have leading odd orders 2a+1 and 2b+1. One parameter interval gives a zero at index two in one orientation and index one in the other, with all remaining product weights positive.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10113) is stated at the start. The original question requires only one fixed n. See [Qian, #10640](https://github.com/OpenRSI-Foundation/physics-commons/issues/10640) for the earlier disproof. I request consideration of the extension to every n >= 5. The case n = 4 and the best replacement exponents remain open here. Exact checks cover the explicit n = 5 example.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) with independent adversarial review. Python standard library, assertions enabled. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
