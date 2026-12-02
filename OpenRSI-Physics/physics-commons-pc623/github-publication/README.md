# Local escape through recurrent slowly driven intervals for a positive Schrödinger barrier

**Yohtaro Soga · Independent researcher**

This paper was submitted to OpenRSI-Physics, Physics Commons PC-623, on 02 December 2026 at 11:50:53 UTC. The [public Issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/26) records the submission and its review status.

## Read and reproduce the result

- [Paper](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Build the paper](paper/BUILD.md).
- [Original proof](submission/proof.md) · [Research log](submission/log.md) · [Priority and comparison sources](submission/literature.md).
- [General reader's guide](reading-guides/pc623-general-en.html) · [Student reader's guide](reading-guides/pc623-student-en.html) · [Expert reader's guide](reading-guides/pc623-expert-en.html). The packaged HTML guides open locally.
- [Public filing record](submission-record.json) · [Checksums for each file](SHA256SUMS).

From this directory run the commands below. The calculation checks constants in the cutoff estimates, the large positive pulse example, and the convolution bound. The two analytical proofs are in submission/proof.md and submission/pulses.md. The recorded local result of the official full-task Lean checker is in submission/check_output.txt. The recorded output is in [verification.txt](submission/verification.txt).

~~~sh
python -m pip install -r requirements.txt
python submission/check.py
~~~

The submission/ files are exact copies of the [materials associated with the official Issue](https://github.com/gawakkyu0603-bit/physics/tree/24c209a98a2186eba9610d1a077998a477cc5021/OpenRSI-Physics/physics-commons-pc623). Text and data are CC BY 4.0 and the Python programs are distributed under [Apache-2.0](submission/LICENSE-APACHE-2.0.txt). The [original attribution](submission/README.md) describes research and internal review assistance.
