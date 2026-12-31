# Reflection and bifurcation in equilateral five-body configurations

Yohtaro Soga · Independent researcher

Extension of [PC-91573, proposal #15739](https://github.com/OpenRSI-Foundation/physics-commons/issues/15739). [Qingyun Qian, #15862](https://github.com/OpenRSI-Foundation/physics-commons/issues/15862) and the [fixed proof](https://github.com/QingyunQian/OpenProblemHunter/blob/c9b509981f06ab45e2eb730c25ad2125490ca6ea/problems/mathematical-physics/PC-091573-equilateral-five-body-reflection/submission/solution.md) have priority here for the Newtonian reflection result.

## Results and dependencies

The interaction is the displacement vector divided by distance to the exponent k, denoted A in the last two parts. Positive normalized masses vary with the configuration. Isometries, cyclic shifts and reversals are identified.

1. [Uniform reflection theorem](band.md). For every real exponent from 2 through 3.05, a reflection preserves positions and masses, even for crossing cycles.
2. [Three-shape count](census.md). In that interval only the regular pentagon, regular star and one concave configuration occur. This uses the shortest-edge conclusion in part 1. The scalar reduction is derived explicitly here.
3. [Bifurcation](bifurcation.md). An exact equation and rational enclosure determine the bifurcation exponent. Near the regular pentagon all solutions at the transition are classified without assuming symmetry.
4. [Global count in the symmetric convex family](global.md). For all real exponents at least 2 this family has one solution through the transition and three above it. Both nonregular branches are analytic and strictly monotone. These last two parts are independent of parts 1 and 2.

## Verification

Use CPython 3.13 with python-flint 0.9.0 for the first two checks. The last two require only the standard library. Run from this directory with assertions enabled.

~~~text
python -I -B band.py
python -I -B count.py
python -I -B check.py
python -I -B global.py
~~~

Compare with [band](band-output.txt), [count](count-output.txt), [coefficients](check-output.txt), and [global count](global-output.txt). All four programs must exit successfully. An unresolved box is an error. Counts include internal nodes. No root list, network request or random sampling is required.

[Geometry review](geometry-review.md), [independent computations](audit.md), [census audit with code](review.md). The earlier [Newtonian draft](pentagon/proof.md) is included solely to reproduce the baseline review. Run these optional controls with python-flint 0.9.0 from the same directory.

~~~text
python -I -B audit.py pentagon/check.py
python -I -B band_audit.py band.py
python -I -B bifurcation_audit.py
python -I -B global_audit.py
~~~

OpenAI Codex assisted in derivation, programming, drafting and internal adversarial review. The research log is log.md. The redacted tool record in trajectory/session.jsonl covers four final verification runs only, with relative rerun commands and outputs. See trajectory/manifest.json for scope. It is incomplete.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
