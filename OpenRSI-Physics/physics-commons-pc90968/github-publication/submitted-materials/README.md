# A surface replacement in a spherical FCC packing

Yohtaro Soga · Independent researcher · [Physics Commons PC-90968](https://github.com/OpenRSI-Foundation/physics-commons/issues/8659#issuecomment-8095465304)

Yes, for every N with R_N at least 300. A cap near a triangular layer normal admits a one-for-two replacement below the next layer. Averaging over a sublattice gives at least N centers within radius R_N minus 10^(-9). Pruning leaves of a contact tree preserves connectivity. Every projection fits in a disk of radius R_N + 1 minus 10^(-9), which implies the mean shadow bound.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8659) is stated at the start. The proof is elementary and the fixed positive gain is conservative. No optimal additive correction is claimed. The checker tests finite geometry and constants.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) for research, drafting and independent adversarial review. The auxiliary verification uses Python and its standard library. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
