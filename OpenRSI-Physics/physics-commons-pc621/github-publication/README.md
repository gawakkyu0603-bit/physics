# Quantitative Griffiths inequalities for paths in classical rotor networks

**Yohtaro Soga · Independent researcher**

This paper was submitted to OpenRSI-Physics, Physics Commons PC-621, on 03 December 2026 at 11:42:49 UTC. The [public Issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/143) records the submission and its review status.

## Read and reproduce the result

- [Paper](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Build the paper](paper/BUILD.md).
- [Tree theorem](filed-sources/rotor-path-monomials.md) · [Two-terminal networks](filed-sources/two-terminal-blocks.md) · [Harmonic paths](filed-sources/path-harmonics/proof.md) · [Research log](filed-sources/log.md) · [Priority and comparison sources](filed-sources/literature.md).
- [General reader's guide](reading-guides/pc621-general-en.html) · [Student reader's guide](reading-guides/pc621-student-en.html) · [Expert reader's guide](reading-guides/pc621-expert-en.html). The packaged HTML guides open locally.
- [Public filing record](submission-record.json) · [Checksums for each file](SHA256SUMS).

From this directory run the commands below. The exact rational checks use Cartesian sphere integrals and rigorous remainder bounds. The quadrature checks use NumPy and SciPy. The official PC-621 checker grades the unrestricted conjecture, which this analytical result leaves open. The recorded output is in [verification.txt](filed-sources/verification.txt).

~~~sh
python -m pip install -r requirements.txt
python filed-sources/tree_moments.py
python filed-sources/check_tree_moments.py
python filed-sources/pc621-independent-check.py
python filed-sources/check_terminal_blocks.py
python filed-sources/pc621-decorated-check.py
python filed-sources/path-harmonics/independent-sphere-check.py
python filed-sources/path-harmonics/verify_blocks.py
python filed-sources/path-harmonics/verify_harmonics.py
~~~

The filed-sources/ files are exact copies of the [materials associated with the official Issue](https://github.com/gawakkyu0603-bit/physics/tree/3197ddbd54c328e4e8ee423a80841226963b51e1/OpenRSI-Physics/physics-commons-pc621). Text and data are CC BY 4.0 and the Python programs are distributed under [Apache-2.0](filed-sources/LICENSE-APACHE-2.0.txt). The [original attribution](filed-sources/README.md) describes research and internal review assistance.
