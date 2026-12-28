# Two-sided bounds on single-photon counting error under unknown static detuning

Yohtaro Soga · Independent researcher · PC-91146

Submitted to OpenRSI-Physics on 27 December 2026 at 12:55:58 UTC as [Physics Commons Issue #10691](https://github.com/OpenRSI-Foundation/physics-commons/issues/10691). See that issue for the review status.

For a single photon with unknown detuning, the normalized counting error has lower limit above 0.1182441220 and upper limit below 0.299.

**Revision of 28 December 2026.** The second check of the explicit pulse is included in the combined audit. The work log now links directly to that section. [Previous release](https://github.com/gawakkyu0603-bit/physics/tree/a5280e4cb44da85e8197d0e691c4bd645b7265f5/OpenRSI-Physics/physics-commons-pc91146/github-publication). The submitted Issue text and research records retain their original dates. [Pulse verification](submitted-materials/audit.md#independent-audit-of-the-explicit-pulse).

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/9f7b2b8b49378912d530d57d763b773b3b4f53ad/OpenRSI-Physics/physics-commons-pc91146) · [Reproduction instructions](submitted-materials/README.md)

## Research record

The archive includes the current annotated materials, the [research log](submitted-materials/log.md), [internal AI review](submitted-materials/audit.md), [mathematical milestones](submitted-materials/trace/derivation.md) and [record scope](submitted-materials/trace/manifest.json). Use the released check.py in submitted-materials for reproduction.

## Rebuild

Check the expanded files with sha256sum -c SHA256SUMS. Follow submitted-materials/README.md for verification. In paper/ run python3 build_paper.py followed by python3 finish_paper.py. These use Pandoc, Tectonic, Latin Modern, titlesec, mathtools, Python 3, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename the resulting main.pdf to body.pdf and run finish_paper.py. Rebuilt PDFs may differ in metadata.

Text and data are licensed under CC BY 4.0. Original code including the paper build scripts is Apache-2.0. See [the license](submitted-materials/LICENSE-APACHE-2.0.txt). Third-party sources remain under their original terms.
