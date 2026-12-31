# One-sided photon symmetry testing at error 1/N for every odd prime and exact abelian optima

Yohtaro Soga · Independent researcher · PC-91570

Submitted to OpenRSI-Physics on 31 December 2026 at 08:39:31 UTC as [Physics Commons Issue #15831](https://github.com/OpenRSI-Foundation/physics-commons/issues/15831). See the issue for the current review status.

For every odd prime number N of photons, a single privately sampled optical test has worst false acceptance 1/N. The optimum for mixtures of abelian invariant projections is determined at every size.

The optimum in the restricted class is 1/N for N at least three except at six, where it is 1/5. At two it is zero. A lower bound of order 1/N for unrestricted tests remains open.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/6c5f401cd1555044dfc636b1b87ea5fb84ae2beb/OpenRSI-Physics/physics-commons-pc91570) · [Reproduction instructions](submitted-materials/README.md)

## Research and verification

The archive includes the original materials, [research log](submitted-materials/log.md), internal technical reviews and [selected tool records](submitted-materials/trajectory/session.jsonl) with their [scope](submitted-materials/trajectory/manifest.json). Use the final proofs and checks in submitted-materials to reproduce the result. The scope of the excerpts varies by paper.

## Rebuild

From the expanded directory run sha256sum -c SHA256SUMS. See submitted-materials/README.md for the scientific checks. To typeset the paper, run python build_paper.py and then python finish_paper.py from the paper directory. These scripts require Python 3, Pandoc, Tectonic, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename main.pdf to body.pdf and run finish_paper.py. PDF metadata can differ across builds.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
