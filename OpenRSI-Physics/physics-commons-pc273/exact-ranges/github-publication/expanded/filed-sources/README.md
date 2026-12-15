# Sharp code gain under right normalization and exact two-error ranges

[Three-page paper](ranges.pdf) · [LaTeX source](ranges.tex) · [Exact data](certificates.json) · [Test output](verification.txt)

Right normalization of a fixed finite family with positive definite Gram sum gains at most a factor of two in maximum exact code dimension. The factor is attained with invertible errors and arbitrarily small trace defect. For k at least two, the worst-case dimension is k for inputs 5k−2 through 5k with two arbitrary errors and 4k−2 through 4k for a trace-preserving pair. The universal guarantee uses Abylkairov's result in #945. We give the upper witnesses and identify which conclusions are direct applications.

## Reproduce

Run in this directory with standard Python 3.10 or later, with assertions enabled.

    python -B pc273_exact_ranges.py
    python -B certify.py
    python -B audit_ranges.py
    python -B -m unittest -v

The first program checks the upper witnesses in six dimensions and the arithmetic hypotheses of the cited lower bound. The second checks the saved JSON byte for byte. Each list in projector_coefficients is one column of the inverse, in the feature order on page 2. Rational entries are strings. The independent audit uses Cramer's rule and complex label numerators. The tests include a collision at zero perturbation. See [check scope](check_output.txt). No arbitrary-input encoder or Lean proof is supplied.

To rebuild the PDF run `pdflatex -no-shell-escape -halt-on-error ranges.tex` twice in a working copy with the TeX packages listed in the preamble. PDF metadata may vary. Verify the original files before rebuilding with `sha256sum -c SHA256SUMS`.

## Credits and licenses

Yohtaro Soga, Independent researcher. The starting cases, proof outline and initial Python examples came from an author-supplied note. OpenAI Codex assisted with the extension, exposition, software, literature comparisons and independent checks. See [research log](log.md), [source comparison](sources.md) and [audit](review.md). The research log is a summary, not a full AI transcript. No claim of worldwide priority is made.

Original text and data are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original Python code is under [Apache-2.0](LICENSE-APACHE-2.0.txt). Third-party works retain their own terms.
