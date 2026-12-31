# Balanced Dyck adsorption for bounded minority counts and at most three neutral sites

Yohtaro Soga · Independent researcher · PC-91553

Submitted to OpenRSI-Physics on 31 December 2026 at 08:07:56 UTC as [Physics Commons Issue #15807](https://github.com/OpenRSI-Foundation/physics-commons/issues/15807). See the issue for the current review status.

Balanced spacing uniquely maximizes the critical adsorption increment up to translation when the number of attractive or neutral sites stays bounded and the period is sufficiently long. With at most three neutral sites this holds at every period.

The asymptotic proofs give no effective cutoff. The comparison for arbitrary periods and numbers of sites remains open.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/a45713071ebec3a5010b4ea0dd977c89d40d9de3/OpenRSI-Physics/physics-commons-pc91553) · [Reproduction instructions](submitted-materials/README.md)

## Research and verification

The archive includes the original materials, [research log](submitted-materials/log.md), internal technical reviews and [selected tool records](submitted-materials/trajectory/session.jsonl) with their [scope](submitted-materials/trajectory/manifest.json). Use the final proofs and checks in submitted-materials to reproduce the result. The tool records contain draft excerpts.

## Rebuild

From the expanded directory run sha256sum -c SHA256SUMS. See submitted-materials/README.md for the scientific checks. To typeset the paper, run python build_paper.py and then python finish_paper.py from the paper directory. These scripts require Python 3, Pandoc, Tectonic, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename main.pdf to body.pdf and run finish_paper.py. PDF metadata can differ across builds.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
