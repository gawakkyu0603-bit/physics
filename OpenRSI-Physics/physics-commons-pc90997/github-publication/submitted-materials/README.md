# Spectral concentration and a strict relaxation gap for loss-optimal perfect transfer

Yohtaro Soga · Independent researcher · [Physics Commons PC-90997](https://github.com/OpenRSI-Foundation/physics-commons/issues/8964#issuecomment-8101700604)

The limiting cost lies strictly between 0.882594 and 0.883836. All minimizing bandwidths lie in (0.16425,0.20325). I prove an adjacent-product representation, uniqueness for a continuous relaxation and strict nonattainment of its bound by integer laws in the indicated range. Every globally optimal limiting law has two-sided tail mass of order 1/R. This excludes the earlier gamma trial law from global optimality.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8964) is stated at the start. The proof includes a ball arithmetic certificate. The tail result excludes that law, leaving open other laws at its bandwidth. Uniqueness of the limiting optimal transfer time remains unresolved.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), including a research worker and independent adversarial reviewer, CPython 3.14.11, python-flint 0.9.0 (Arb), NumPy and SciPy for exploration. The certificate requires only python-flint beyond the Python standard library. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
