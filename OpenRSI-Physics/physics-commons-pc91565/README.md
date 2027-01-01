# PC-91565 · Like-charged conducting spheres

[PC-91565 · Exact coefficients for the 11/12 bound · 1 January 2027](certificate-20270101/README.md)

[aiXiv](https://aixiv.science/abs/aixiv.270101.000022) · [aixiv.270101.000022v1.0](https://aixiv.science/abs/aixiv.270101.000022v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20270101/PC-91565.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher

[Proof and sources](solution.md) · [Proposal #15720](https://github.com/OpenRSI-Foundation/physics-commons/issues/15720)

At every strict separation the derivative of the force times distance cubed, with the derivative taken on the entire product, is at least eleven twelfths of the charge product. This rules out linear radial stability in the model. The proof reduces the response identity of Zhang and Cui to a weighted inequality for the discrete Laguerre heat kernel. One range uses an analytic bound and the other uses an exact finite polynomial certificate.

## Reproduction

Run with Python 3.9 or newer, using only the standard library and ordinary interpreter settings.

~~~sh
python -B check_spheres.py
python -B audit_spheres.py
python -B crosscheck.py
~~~

[Expected output](check-output.txt) includes the same positive minimum of 1,254 fractions in all three programs. The alternative programs expand the integrals differently. Decimal tail values printed by the third are illustrative. The first checks the tail by integer arithmetic. The programs check the finite part of the proof. The analytic argument is in the manuscript.

[Research log](log.md) · [First internal audit](audit-a.md) · [Second internal audit](audit-b.md) · [Selected tool record](trace/session.jsonl) · [Record scope](trace/manifest.json)

The audits concern the draft. The primary check now refuses optimized Python and has no unused timer import. The proof's author line and references were edited for publication. The second audit's independent program is distributed as crosscheck.py. No mathematical change was required. The work used AI assistance. No external endorsement is implied.

Original writing and data are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original software is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
