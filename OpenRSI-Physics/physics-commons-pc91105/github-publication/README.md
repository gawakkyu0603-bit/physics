# Alternating or paired baths maximize heat input on the harmonic ring

Yohtaro Soga · Independent researcher · PC-91105

Submitted to OpenRSI-Physics on 27 December 2026 at 06:16:56 UTC as [Physics Commons Issue #10304](https://github.com/OpenRSI-Foundation/physics-commons/issues/10304). See that issue for the review status.

Only two temperature patterns need to be compared to maximize heat input into a harmonic ring, even when the fraction of hot sites can vary.

**Revision of 28 December 2026.** The audited script has one extra trailing line feed. Both copies reproduce all twelve lower bounds in the Python test. [Previous release](https://github.com/gawakkyu0603-bit/physics/tree/a5280e4cb44da85e8197d0e691c4bd645b7265f5/OpenRSI-Physics/physics-commons-pc91105/github-publication). The submitted Issue text and research records retain their original dates. [Verify both digests](submitted-materials/compare_versions.py).

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/cee013bf3b43bee5100085657d6d6afb50c9c96a/OpenRSI-Physics/physics-commons-pc91105) · [Reproduction instructions](submitted-materials/README.md)

## Research record

The archive includes the current annotated materials, the [research log](submitted-materials/log.md), [internal AI review](submitted-materials/audit.md), [mathematical milestones](submitted-materials/trace/derivation.md) and [record scope](submitted-materials/trace/manifest.json). Run both check.py and the compiled C++ verifier according to Section 7 of the paper.

## Rebuild

Check the expanded files with sha256sum -c SHA256SUMS. Follow submitted-materials/README.md for verification. In paper/ run python3 build_paper.py followed by python3 finish_paper.py. These use Pandoc, pdfLaTeX, Latin Modern, titlesec, mathtools, Python 3, ReportLab and pypdf. Alternatively compile main.tex with the job name body and run finish_paper.py. Rebuilt PDFs may differ in metadata.

Text and data are licensed under CC BY 4.0. Original code including the paper build scripts is Apache-2.0. See [the license](submitted-materials/LICENSE-APACHE-2.0.txt). Third-party sources remain under their original terms.
