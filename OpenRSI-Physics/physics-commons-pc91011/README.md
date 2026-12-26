# Sharp recovery of incompressible plane deformations by graphical mean curvature flow

Yohtaro Soga · Independent researcher · [Physics Commons PC-91011](https://github.com/OpenRSI-Foundation/physics-commons/issues/9031#issuecomment-8103612501)

Yes. Uniform estimates for entire two-dimensional graphs up to the area-decrease equality case suppress excess graph area. An edge translation and a Gaussian barrier keep the determinant close to one. A vertical change of variables restores exact area. Degree gives global injectivity. The recovery has common bounded support relative to the prescribed affine map, uniform convergence, strong L2 gradient convergence and convergence of the peak stretch.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9031) is stated at the start. Analytic proof using the cited Theorem A. The checks test auxiliary identities only. No extra continuity of the gradient or bound on inverse distances is required.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) for research, drafting and two separate adversarial reviews. The verification script uses CPython 3.14.11 and its standard library. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
