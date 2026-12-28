# PC-91126 · A tighter enclosure for the mixing delay

Yohtaro Soga · Independent researcher · 28 December 2026

The interval 0.12695 < C < 0.12963 has width 0.00268. The supplement proves recovery under both instantaneous bounds.

The original result was submitted to OpenRSI-Physics in [Physics Commons #10523](https://github.com/OpenRSI-Foundation/physics-commons/issues/10523). This supplement responds to the [verification request](https://github.com/OpenRSI-Foundation/physics-commons/issues/10523#issuecomment-8128502346). It accompanies the [original submission files](https://github.com/gawakkyu0603-bit/physics/tree/685a517b4dee94a3b89a0ce0ae4c1b3490910b95/OpenRSI-Physics/physics-commons-pc91126) and credits the [prior proposal #9773](https://github.com/OpenRSI-Foundation/physics-commons/issues/9773). The original paper and archive are unchanged. This supplement carries no separate claim of acceptance or grade.

[Verification paper, 7 pages](supplement.pdf) · [Markdown source](supplement.md) · [Original PDF](https://gawakkyu0603-bit.github.io/physics/downloads/pc91126.pdf) · [Original archive](https://gawakkyu0603-bit.github.io/physics/downloads/pc91126.zip)

## Reproduction

Run `python3 -B check.py` in this directory with Python 3.11 or newer, with assertions enabled. The standard library suffices for this check. Compare standard output to [the recorded result](check-output.txt), allowing for native line endings. The check concerns the calculations described in the paper. The analytic steps require mathematical review.

The [work log](log.md) and [separate adversarial review](review.md) record the scope of the investigation. The supplement was developed and reviewed with Codex (GPT-6 family). These documents are written records of work, not complete research-session exports. The original logs are retained separately. The review is internal and does not represent the organizer's judgment.

To rebuild the PDF, install Pandoc with Markdown math support, Tectonic with its LaTeX bundle, and the Python packages ReportLab and pypdf. Run `python3 build_pdf.py`. Generated file metadata and line wrapping may vary by installation. Verify the distributed files before rebuilding with `sha256sum -c SHA256SUMS`.

Text and data CC BY 4.0. Original code Apache-2.0. [License](LICENSE-APACHE-2.0.txt). Third-party material remains subject to the cited sources' terms.
