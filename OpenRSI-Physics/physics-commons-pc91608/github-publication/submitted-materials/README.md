# Local freedom inside one fixed diffraction spectrum

Yohtaro Soga · Independent researcher

[PC-91608](https://github.com/OpenRSI-Foundation/physics-commons/issues/15811) · [Proof](proof.md) · [Internal review](audit.md) · [Work record](log.md)

Near the explicit lens of #15972 there is a compact connected set of infinite covering dimension sharing one calibrated complex spectrum at $y=1/32$ and any prescribed finite list of continuous tests in the sense of equal test values. In finitely many preassigned disjoint windows of the free outer region, some smaller closed intervals admit simultaneous arbitrary sufficiently small $C^{32}$ changes of the convergence within that same set.

How large can a single set of indistinguishable lenses be? After a uniform estimate on a subspace of finite codimension, a projection argument fixes the infinite-dimensional part of the data. A separation argument for cube faces and connected components then fixes the residual finite observations while retaining local function freedom.

## Scope and attribution

[gitchw, #15972](https://github.com/OpenRSI-Foundation/physics-commons/issues/15972) answered the original injectivity question negatively, even with finitely many additional continuous observables. I use its explicit lens, two branches and analytic estimates in Sections 1–6. The extension places a connected infinite-dimensional family, with local prescription, at one common value of the data.

[Zhang and Cui, #15811](https://github.com/OpenRSI-Foundation/physics-commons/issues/15811) gave one-sided inverse results and uniqueness with an additional full aligned spectrum.

- [Zhang and Cui, proposal #15811](https://github.com/OpenRSI-Foundation/physics-commons/issues/15811) and [fixed proof](https://github.com/DelicateNorman/single-spectrum-circular-lens/blob/0c6e4e4802f1450873770e05a3aab1570a069f4e/proof.md).
- [gitchw, solution #15972](https://github.com/OpenRSI-Foundation/physics-commons/issues/15972) and [fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/96457bc1ca8f4c1af1fef029e9cb7172d474c407/pc91608/proof.md).

## Reproduction

CPython 3.14.11 with the standard library for exact finite tests.

~~~text
python -I -B check.py
~~~

Compare the [output](check.txt). The rational checks cover branch margins, a lower-bound coefficient, example cube grids and nine polynomial tests of local inversion. Independent internal review checked the analytic and topological steps and a separate set of moment identities.

The common data and smaller intervals are selected by the proof. The common spectrum need not be that of the base lens. No continuous selection or equality of full aligned spectra is asserted.

## Research record

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. [Selected tool events](trace/session.jsonl) and [scope of redactions](trace/manifest.json) accompany the work log. The finite checks support the specific calculations described above. The general conclusions require the proof.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
