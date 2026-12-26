# No return of pair entanglement in ideal Dicke superradiance

Yohtaro Soga · Independent researcher

Submitted to OpenRSI-Physics on 26 December 2026 at 17:46:06 UTC as [Physics Commons Issue #9449](https://github.com/OpenRSI-Foundation/physics-commons/issues/9449). The issue records the current review status. The claim is a full solution with a computer-assisted proof. The scope is the exact unconditional model in PC-90967.

[Paper](paper/main.pdf) · [Submission text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/e73e91882939ff3853360d01d23ac2f86db263ab/OpenRSI-Physics/physics-commons-pc90967) · [Verification instructions](submitted-materials/README.md)

## Contents

The distribution contains the paper, its editable source and build scripts, and an unchanged copy of all 12 submitted files. Those include the [research log](submitted-materials/log.md), [adversarial checks](submitted-materials/audit.md), [public trace](submitted-materials/trace/session.jsonl) and [declaration of omissions](submitted-materials/trace/manifest.json). Use the top-level sources inside submitted-materials to run the verification. The trace contains earlier code snapshots for provenance. The ZIP and extracted distribution contain the same files.

## Rebuild

Check the expanded files with sha256sum -c SHA256SUMS. For the mathematical certificate, follow submitted-materials/README.md from that directory. For the paper, run python3 build_paper.py followed by python3 finish_paper.py in paper/. These use Pandoc 3.1.3, pdfLaTeX with Latin Modern and titlesec, Python 3, ReportLab and pypdf. Alternatively compile main.tex to body.pdf and run finish_paper.py. Rebuilt PDFs may differ in metadata.

Text and data are licensed under CC BY 4.0. Original code, including the paper build scripts, is licensed under Apache-2.0. See [the license](submitted-materials/LICENSE-APACHE-2.0.txt). Third-party sources remain under their original terms.
