# Energy threshold and temporal sign changes in a floating sheet

Yohtaro Soga · Independent researcher

[PC-91599](https://github.com/OpenRSI-Foundation/physics-commons/issues/15800) · [Proof](proof.md) · [Internal review](audit.md) · [Work record](log.md)

As viscosity $\mu$ tends to zero, the infimum of initial energy among releases with force coefficient $3/2$ is of order $\mu$. The maximum number of temporal sign changes of the central mode is of order $1/\mu$. For every fixed nonnegative count, both force classes can realize that count at energy of order at most $\mu$ for all sufficiently small viscosities.

This extends a prior answer. How much initial energy does exceptional relaxation require, and how many temporal zeros are possible? A bound on dissipation between successive zeros controls their number. An energy-sensitive estimate applies through the first zero or decay. A rescaled construction yields many oscillation windows and a continuation argument locates both force classes.

## Scope and attribution

[gitchw, #15973](https://github.com/OpenRSI-Foundation/physics-commons/issues/15973) resolved the original threshold question. Its simple-zero result, together with the proposers' existence theorem, already implies occurrence of 3/2. I use the prior pressure and cancellation estimates. The new claims are the energy and zero-count laws and the realization statements.

[Zhang and Cui, #15800](https://github.com/OpenRSI-Foundation/physics-commons/issues/15800) obtained the asymptotic alternatives and the cancellation construction.

- [Zhang and Cui, proposal #15800](https://github.com/OpenRSI-Foundation/physics-commons/issues/15800) and [fixed proof](https://github.com/DelicateNorman/wrinkle-force-relaxation/blob/f67f0819b206e51445d470ae75cdf0c5847b9f56/proof.md).
- [gitchw, solution #15973](https://github.com/OpenRSI-Foundation/physics-commons/issues/15973) and [fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/9734317646d0e34c93fc9709a45b88095133bf95/pc91599/proof.md).

## Reproduction

CPython 3.14.11 with the standard library for the rational tests.

~~~text
python -I -B check.py
~~~

Compare the [output](check_output.txt). Rational tests cover polynomial inequalities on the band, the numerical factor 273375/32 and a test-window bound. Internal review caught an insufficient estimate in the first draft of Section 3. The revised bound and the proof were rechecked.

Limits in time are for each fixed release and viscosity. Data may vary with viscosity in the optimization. No sharp leading constants are claimed.

## Research record

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. [Selected tool events](trace/session.jsonl) and [scope of redactions](trace/manifest.json) accompany the work log. The finite checks support the specific calculations described above. The general conclusions require the proof.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
