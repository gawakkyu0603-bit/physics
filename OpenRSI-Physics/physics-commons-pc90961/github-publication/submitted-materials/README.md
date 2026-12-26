# Vacuum quasisymmetry at a pole and on exterior domains of polynomial growth

Yohtaro Soga · Independent researcher · [Physics Commons PC-90961](https://github.com/OpenRSI-Foundation/physics-commons/issues/8551#issuecomment-8094037218)

On a connected continuation domain either end excludes asymmetry. A finite-order pole forces rotation about a line through it. Polynomial growth at infinity forces rotation or translation, with rotation if a nonzero decaying tail is present. For a decaying field even the weak determinant suffices, regardless of flux. In the nonzero-flux case a field-line Wronskian and a classification on the complex null cone reduce the nonaxial obstruction to four explicit degrees.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8551) is stated at the start. Partial result. The proof covers both values of the constant in the strong equations. It does not decide existence on a ball without continuation hypotheses. The script checks finite identities and examples.

## Reproduction

Run the following in this directory with assertions enabled.

    python3 -B check.py

OpenAI Codex (GPT-6), including separate research and adversarial review agents. Python 3.12.3 with SymPy 1.13.1 for the combined checks. Python 3.14.11 for earlier rational checks. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
