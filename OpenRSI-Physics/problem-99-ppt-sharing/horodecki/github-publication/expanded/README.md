# Problem 99 · Exact receiver thresholds for the two-qutrit Horodecki family

Yohtaro Soga, Independent researcher. Submitted to OpenRSI-Physics on 15 December 2026 at 09:53:59 UTC as a **partial result** in [Issue #1046](https://github.com/OpenRSI-Foundation/physics-commons/issues/1046). Submission does not imply acceptance.

[Paper with filing date](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Public issue text at filing](public-issue.md) · [Submission record](submission-record.json)

At alpha = 4 the two-qutrit Horodecki state has four receivers and cannot have five. The paper gives the exact criterion for every receiver count. The official feasibility control scored zero at L0. The general two-channel question remains open here.

## Reproduce the checks

The [filed materials](filed-sources/README.md) preserve the files from the [original commit](https://github.com/gawakkyu0603-bit/physics/tree/6ff39731f97200d61dbf6bd6e95daef4b2f83df3/OpenRSI-Physics/problem-99-ppt-sharing/horodecki). The PDF in the paper directory adds the filing reference and date. The original PDF remains in filed-sources. No external checker software is bundled.

Run the following in a fresh extraction with Python 3.10 or later and assertions enabled.

    cd filed-sources
    python -B pc99_horodecki_exact.py
    python -B threshold.py
    python -B audit_horodecki.py
    python -B control.py
    python -B -m unittest -v

Compare the output with the [verification log](filed-sources/verification.txt) allowing for differences in timing. Run `sha256sum -c SHA256SUMS` at the extraction root before rebuilding. Rebuild the dated paper by running pdfLaTeX twice on main.tex in a working copy of the paper directory. Timestamps and PDF metadata may vary.

## Attribution

See the [sources and scope](filed-sources/sources.md), [work log](filed-sources/log.md) and [internal review](filed-sources/review.md). Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original Python code is under [Apache-2.0](filed-sources/LICENSE-APACHE-2.0.txt). Third-party works retain their own terms.
