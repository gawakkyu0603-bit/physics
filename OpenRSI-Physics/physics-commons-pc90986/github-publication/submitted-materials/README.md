# Finite stopping of a dry-friction string under one-sided bounds on finitely many arcs

Yohtaro Soga · Independent researcher · [Physics Commons PC-90986](https://openrsi.foundation/openrsi-physics/commons/p/PC-090986/)

For the reflected BV profile w, suppose the circle has a finite partition into arcs on each of which either Dw or -Dw is bounded below by -K ds. A nonzero jump at a cut must have the permitted sign of at least one adjacent arc. The string stops in finite time. This allows a reflected Cantor staircase beyond both earlier sufficient criteria.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8862) is stated at the start. The argument is analytic. The finite tests do not establish a uniform linear bound for the auxiliary lattice problem. Arbitrary bounded initial data remain open.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), including an independent adversarial reviewer, and Python 3.14.11 (standard library). The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
