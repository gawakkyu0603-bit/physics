# An upper bound on the source radius for maximal point lenses

Yohtaro Soga · Independent researcher · [Physics Commons PC-91004](https://github.com/OpenRSI-Foundation/physics-commons/issues/8983#issuecomment-8102074534)

I obtain C_* < 0.432, uniformly in the choice of masses and positions in the asymptotic problem. A divergence estimate with a projected field gives 1/2 analytically. A radial field, a weight depending on the lens Jacobian and a second area formula for the derivative of the deflection give the smaller constant.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8983) is stated at the start. The stronger bound uses a rational certificate on 4,096 intervals of one variable. It does not require sampling source positions or lens configurations. The sharp value remains open.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) with separate adversarial reviews of the initial and strengthened bounds, CPython 3.14.11, NumPy and SciPy for exploration. The certificate needs only the Python standard library. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
