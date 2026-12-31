# Agreement on more than seven eighths of the stellar belt

Yohtaro Soga · Independent researcher

[PC-91594](https://github.com/OpenRSI-Foundation/physics-commons/issues/15676) · [Proof](proof.md) · [Internal review](audit.md) · [Work record](log.md)

There is a single exceptional set of area less than 0.123171 of the partially visible belt. On the visible part outside that set, all maximizing maps agree almost everywhere with a common binary map. The optimal amplitude satisfies $A_*<0.01945$.

How large can the exceptional set be? A maximizing map with slack forces the dual kernel at the antipode to have a specified magnitude. Comparing the resulting cost with the required first harmonic at each latitude gives a quantitative penalty. This still leaves open whether the exceptional fraction can vanish.

## Scope and attribution

[gitchw, #15995](https://github.com/OpenRSI-Foundation/physics-commons/issues/15995) proved an exceptional fraction below 1/4 and disjointness from the antipode. I use the direct-sum grid lemma from Section 2 of that proof. The new step is a bound on the cost of the forced antipodal values.

[Zhang and Cui, #15676](https://github.com/OpenRSI-Foundation/physics-commons/issues/15676) established cap agreement and the binary extremizer result.

- [Zhang and Cui, proposal #15676](https://github.com/OpenRSI-Foundation/physics-commons/issues/15676) and [fixed proof](https://github.com/DelicateNorman/constant-flux-false-orbit/blob/6eb88a9b6b1d4d89f0e4d6385232bdaa543c460a/proof.md).
- [gitchw, solution #15995](https://github.com/OpenRSI-Foundation/physics-commons/issues/15995) and [fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/d08661c10cdf29fbd98394c285eafb868174854a/pc91594/proof.md).

## Reproduction

CPython 3.14.11 and python-flint 0.9.0 for the certificate. NumPy and SciPy for exploration.

~~~text
python -I -B check.py
~~~

Compare the [output](check_output.txt). The interval certificate with 112-bit arithmetic used 113 boxes and 57 leaves. The independent internal review also checked a second resolution and precision. The 0.01945 and 0.123171 bounds use the original certified run.

Use check.py for the certificate. Early searches in the record used a superseded sign convention. The final penalty includes the longitude shift by pi. No claim of full uniqueness is made.

## Research record

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. [Selected tool events](trace/session.jsonl) and [scope of redactions](trace/manifest.json) accompany the work log. The finite checks support the specific calculations described above. The general conclusions require the proof.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
