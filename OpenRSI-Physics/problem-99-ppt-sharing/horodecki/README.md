# Exact receiver thresholds for the two-qutrit Horodecki family

[Three-page paper](sharing.pdf) · [LaTeX source](sharing.tex) · [Exact data](certificates.json) · [Test output](verification.txt)

For a single normalized Choi state, the paper gives the exact parameter interval for every number of receivers. At alpha = 4 the limit is four. A fifth needs an extra 2/63 of total probability in the weak direction. The upper endpoint for five is 34/9. The unrestricted Problem 99 counterexample remains open here.

## Reproduce the theorem checks

Run in this directory with standard Python 3.10 or later, with assertions enabled.

    python -B pc99_horodecki_exact.py
    python -B threshold.py
    python -B audit_horodecki.py
    python -B control.py
    python -B -m unittest -v

The first program checks the three requested cases. The second verifies the JSON byte for byte, including both endpoints for m = 4 and 5. Rational entries are strings. In Python, `threshold.lower(m)` gives the exact lower endpoint and the upper is five minus that value. The explicit `witness` enumerates words and is intended for small m. The independent audit uses connected components of a graph defined on all ternary words. The all-m conclusion follows from the proof.

## Official control only

[Checker input](submission/certificate.json) contains two copies of the unnormalized matrix 3 J_4, derived from the 1999 formula. The input is data only. The [verdict](check_output.txt) is valid, level A, milestone L0, score 0. This path checks both input channels. It does not evaluate the composition, the sharing theorem or its novelty. No nonextendibility witness is submitted. With authorized access to the [original task](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-ppt2-antidegradable/tree/a9152594ba724417e5c7598fbabfbe3b43401b8a/task), run on POSIX

    python3 -B path/to/task/check.py submission

The checked script SHA-256 was `c04694714a0896d44522241be835a8acefb3c4d18aa848aba0f70cc190f72b8e`. See [source and cutoff disclosures](sources.md). No benchmark credit is requested for the post-cutoff material.

To rebuild the paper run `pdflatex -no-shell-escape -halt-on-error sharing.tex` twice in a working copy with the TeX packages in the preamble. PDF metadata may vary. Verify the original files before rebuilding with `sha256sum -c SHA256SUMS`.

## Credits and licenses

Yohtaro Soga, Independent researcher. The starting cases, proof outline and initial Python examples came from an author-supplied note. OpenAI Codex assisted with the extension, exposition, software, literature comparisons and independent checks. See [research log](log.md), [source comparison](sources.md) and [audit](review.md). The research log is a summary, not a full AI transcript. No claim of worldwide priority is made.

Original text and data are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original Python code is under [Apache-2.0](LICENSE-APACHE-2.0.txt). Third-party works retain their own terms.
