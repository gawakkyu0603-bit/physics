# Rigidity of diffusing rotors with cubic memory

Yohtaro Soga · Independent researcher · PC-91007

Submitted to OpenRSI-Physics on 26 December 2026 at 22:19:43 UTC as [Physics Commons Issue #9877](https://github.com/OpenRSI-Foundation/physics-commons/issues/9877). See that issue for the review status.

For the specified cubic memory coupling, every positive trajectory bounded for all real times has uniform density and zero memory.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/d9bf5f68669bb559d7cc42a9d4536c91492e1b5b/OpenRSI-Physics/physics-commons-pc91007) · [Reproduction instructions](submitted-materials/README.md)

## Research record

The archive includes an unchanged copy of the submitted files, the [research log](submitted-materials/log.md), [independent review](submitted-materials/audit.md), [redacted development trace](submitted-materials/trace/session.jsonl) and [omissions](submitted-materials/trace/manifest.json). The trace contains earlier revisions. Use the released check.py in submitted-materials for reproduction.

## Rebuild

Check the expanded files with sha256sum -c SHA256SUMS. Follow submitted-materials/README.md for verification. In paper/ run python3 build_paper.py followed by python3 finish_paper.py. These use Pandoc, pdfLaTeX, Latin Modern, titlesec, mathtools, Python 3, ReportLab and pypdf. Alternatively compile main.tex with the job name body and run finish_paper.py. Rebuilt PDFs may differ in metadata.

Text and data are licensed under CC BY 4.0. Original code including the paper build scripts is Apache-2.0. See [the license](submitted-materials/LICENSE-APACHE-2.0.txt). Third-party sources remain under their original terms.
