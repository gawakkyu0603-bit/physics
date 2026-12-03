# OpenPhysics-Bench Problem 5 | Square Hubbard encodings

Yohtaro Soga, Independent researcher. Submitted to OpenRSI-Physics on 2026-12-03T10:55:48Z. [Official Issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/135) / [Filed originals](https://github.com/gawakkyu0603-bit/physics/tree/88bf074acf83f8b96dff6194395157f89c77fb5f/OpenRSI-Physics/problem-5-hubbard-encoding)

The sharp maximum number of single-qubit Hamiltonian terms is floor(8L²/3). The two finite benchmark encodings minimize a different objective and have total weights 2108 and 10090. The public Carbon run attained 2108 and 10058.

[English paper](paper/main.pdf) / [LaTeX](paper/main.tex) / [PDF build](paper/BUILD.md) / [Filed proof](filed-sources/paper.md) / [Independent verification](filed-sources/independent-cost-audit.md)

[General reading guide](reading-guides/problem-5-hubbard-general-en.html) / [Student reading guide](reading-guides/problem-5-hubbard-student-en.html) / [Expert reading guide](reading-guides/problem-5-hubbard-expert-en.html)

## Reproduction

Use Python 3.10 or later; the finite-table audit also requires NumPy. Run the following from the extracted archive root.

~~~sh
python -m pip install -r requirements.txt
cd filed-sources
python -B saturate.py 8 16
python -B audit_cost_tables.py submission
~~~

[Rebuild the cost tables](filed-sources/finite-search.md) / [SHA-256 manifest](SHA256SUMS). Text and data licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); code under [Apache-2.0](filed-sources/LICENSE-APACHE-2.0.txt).
