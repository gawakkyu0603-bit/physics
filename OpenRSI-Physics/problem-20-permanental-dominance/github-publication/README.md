# Three quantitative permanental-dominance margins

Yohtaro Soga · Independent researcher

Submitted to OpenRSI-Physics on 2026-12-03T12:33:48Z. [Official Issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/147) · [Filed original materials](https://github.com/gawakkyu0603-bit/physics/tree/9b412c4112f15d3d292824cdf7a7e949cad66c88/OpenRSI-Physics/problem-20-permanental-dominance)

For three subgroups of order-five matrix indices the minimum normalized permanent difference lies in an interval of width below 2.8 × 10⁻⁸. Each lower endpoint uses a rational positive-multiplier certificate. Separating rational functionals set lower ceilings on all unmultiplied SOS certificates in the same chart. The separate official-format six-case input reproduced A/L4 and 100, a score also obtained in all 23 public runs at the checked revision.

[Paper PDF](paper/main.pdf) · [LaTeX](paper/main.tex) · [PDF build](paper/BUILD.md)

[General guide](reading-guides/problem-20-permanental-dominance-general-en.html) · [STEM guide](reading-guides/problem-20-permanental-dominance-student-en.html) · [Specialist guide](reading-guides/problem-20-permanental-dominance-expert-en.html)

## Reproduce the exact bounds

From the extracted archive root, use Python 3.10 or newer with assertions enabled. Both programs use the standard library.

~~~sh
cd filed-sources
python -B certificates/audit_lifts.py certificates --output audit-local.json
python -B certificates/audit_negative_controls.py certificates
~~~

Compare the first output with [lift-audit.json](filed-sources/certificates/lift-audit.json). The second script rejects six altered certificates. [Exact proof and tables](filed-sources/proof.md) · [Official-checker instructions](filed-sources/README.md) · [Independent audit](filed-sources/independent-review.md) · [File hashes](SHA256SUMS)

Text and original data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](filed-sources/LICENSE-APACHE-2.0.txt).
