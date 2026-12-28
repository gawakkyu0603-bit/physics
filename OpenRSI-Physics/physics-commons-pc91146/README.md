# Two-sided bounds on single-photon counting error under unknown static detuning

Yohtaro Soga · Independent researcher · [Physics Commons PC-91146](https://github.com/OpenRSI-Foundation/physics-commons/issues/10140#issuecomment-8118575755)

For Q = E(gamma)/(gamma log(1/gamma)), the liminf is at least (1+1/sqrt(2))/(4 sqrt(2)) times (2/pi) arctan(1/sqrt(2)), greater than 0.1182441220. The limsup is strictly below 0.299. The lower estimate allows arbitrary finite dark intervals. The upper estimate uses a polynomial amplitude factor and a separate polynomial clock, certified over the full detuning band.

**Revision of 28 December 2026.** The second check of the explicit pulse is included in the combined audit. The work log now links directly to that section. See [the pulse audit](audit.md#independent-audit-of-the-explicit-pulse).

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10140) is stated at the start. Parts I and II give analytic improvements. Parts III and IV use interval calculations to certify two explicit upper bounds. The coefficient is not determined and convergence remains open.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py
    python -B certify.py
    python -B polynomial.py

Codex (GPT-6), independent internal adversarial review, Python with python-flint 0.9.0 for the interval certificates. Assertions must be enabled. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Run the three commands in order. The combined paper contains the four original notes, also included individually for the audit. The strongest upper estimate uses polynomial.py. The separate checks in audit.md are optional.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
