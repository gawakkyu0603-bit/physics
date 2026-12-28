# A single preservation threshold for band-limited static dephasing

Yohtaro Soga · Independent researcher · PC-91070

Submitted to OpenRSI-Physics on 27 December 2026 at 03:02:02 UTC as [Physics Commons Issue #10126](https://github.com/OpenRSI-Foundation/physics-commons/issues/10126). See that issue for the review status.

A qubit with static frequency disorder has a unique best spectrum at every positive bandwidth. A single threshold determines when the original in-band spectrum can be retained.

**Revision of 28 December 2026.** The interval verifier now selects explicit lower bounds for the narrow-band test and upper bounds for interpolation lengths. All 64 narrow-band intervals pass. [Previous release](https://github.com/gawakkyu0603-bit/physics/tree/a5280e4cb44da85e8197d0e691c4bd645b7265f5/OpenRSI-Physics/physics-commons-pc91070/github-publication). The submitted Issue text and research records retain their original dates. [Additional checks](submitted-materials/check_intervals.py) include overlapping intervals in both orders.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/6b84ece72cc8d949c68f77a02fd37a68e84eced7/OpenRSI-Physics/physics-commons-pc91070) · [Reproduction instructions](submitted-materials/README.md)

## Research record

The archive includes the current annotated materials, the [research log](submitted-materials/log.md), [internal AI review](submitted-materials/audit.md), [redacted development trace](submitted-materials/trace/session.jsonl) and [omissions](submitted-materials/trace/manifest.json). The trace contains earlier revisions. Use the released check.py in submitted-materials for reproduction.

## Rebuild

Check the expanded files with sha256sum -c SHA256SUMS. Follow submitted-materials/README.md for verification. In paper/ run python3 build_paper.py followed by python3 finish_paper.py. These use Pandoc, pdfLaTeX, Latin Modern, titlesec, mathtools, Python 3, ReportLab and pypdf. Alternatively compile main.tex with the job name body and run finish_paper.py. Rebuilt PDFs may differ in metadata.

Text and data are licensed under CC BY 4.0. Original code including the paper build scripts is Apache-2.0. See [the license](submitted-materials/LICENSE-APACHE-2.0.txt). Third-party sources remain under their original terms.
