# PC-651 | Weak backgrounds and a four-spin comparison

Yohtaro Soga · Independent researcher

Supplement submitted to OpenRSI-Physics on 2026-12-03T10:40:41Z. [This supplementary comment on Issue #104](https://github.com/OpenRSI-Foundation/physics-commons/issues/104#issuecomment-7375595721) · [Sixteen original research files at their fixed commit](https://github.com/gawakkyu0603-bit/physics/tree/d6fdc38c23da0d1f32d67390e30f41353f57a88e/OpenRSI-Physics/physics-commons-pc651/weak-background-and-four-spins)

For a fixed connected graph with sufficiently weak ferromagnetic background, strengthening a selected bond strictly decreases the heat-bath gap. A separate four-spin theorem covers either diagonal when the four cross bonds share an arbitrary positive strength. The deleted four-cycle at zero opposite coupling is handled using the earlier linear-observable results. The unrestricted finite-graph question remains open. [Earlier Issue #34](https://github.com/OpenRSI-Foundation/physics-commons/issues/34) · [Earlier bridge theorem](https://github.com/OpenRSI-Foundation/physics-commons/issues/104) · [Earlier strong-edge supplement](https://github.com/OpenRSI-Foundation/physics-commons/issues/104#issuecomment-7375124130)

## Documents

[Paper](paper/main.pdf) · [LaTeX](paper/main.tex) · [Rebuild instructions](paper/BUILD.md) · [Filed proof](filed-sources/proof.md) · [Sources](filed-sources/literature.md) · [Independent reviews](filed-sources/independent-review.md) · [SHA-256 checksums](SHA256SUMS)

The three offline guides link to the pages of the included PDF. All formulas are embedded as MathML. [General guide](reading-guides/pc651-weak-background-and-four-spins-general-en.html) · [Student guide](reading-guides/pc651-weak-background-and-four-spins-student-en.html) · [Expert guide](reading-guides/pc651-weak-background-and-four-spins-expert-en.html)

## Reproduce the calculations

~~~sh
python -m pip install -r requirements.txt
python -B filed-sources/verify_weak.py
python -B filed-sources/review_weak.py
python -B filed-sources/two_parameter.py
python -B filed-sources/review_k4.py
python -B filed-sources/verify_k4.py
~~~

The first program runs 700 floating-point examples. The high-precision and exact checks use mpmath and SymPy, respectively. Both independent symbolic routes derive the sign on the full open square of the four-spin parameters. Filed verification used two Python environments as identified in the record. [Recorded outputs](filed-sources/verification.txt) · [Original numerical data](filed-sources/numerical-results.json)

Text, guides and data under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code under [Apache License 2.0](filed-sources/LICENSE-APACHE-2.0.txt).
