# Conditions for positive coherent information in the dephrasure gap

**Yohtaro Soga · Independent researcher**

This paper was submitted to OpenRSI-Physics, Physics Commons PC-306, on 02 December 2026 at 13:39:55 UTC. The [public Issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/30) records the submission and its review status.

## Read and reproduce the result

- [Paper](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Build the paper](paper/BUILD.md).
- [Theorem statements](filed-sources/proof.md) · [Diagonal inputs](filed-sources/diagonal.md) · [Sharp logarithmic bound](filed-sources/logarithmic.md) · [Research log](filed-sources/log.md) · [Priority and comparison sources](filed-sources/literature.md).
- [General reader's guide](reading-guides/pc306-general-en.html) · [Student reader's guide](reading-guides/pc306-student-en.html) · [Expert reader's guide](reading-guides/pc306-expert-en.html). The packaged HTML guides open locally.
- [Public filing record](submission-record.json) · [Checksums for each file](SHA256SUMS).

From this directory run the commands below. The programs test the inequalities using complementary output states, reproduce the control, and explore finite-amplitude and small-mixing cases. The known positive control in witness.json was run with the official problem-specific checker. The analytical proofs address arbitrary finite blocklength. The recorded output is in [verification.txt](filed-sources/verification.txt).

~~~sh
python -m pip install -r requirements.txt
python filed-sources/check_bounds.py
python filed-sources/probe.py
python filed-sources/rare_direction.py
~~~

The filed-sources/ files are exact copies of the [materials associated with the official Issue](https://github.com/gawakkyu0603-bit/physics/tree/1cc24863a1353874171aee4e0839ce9ade9ab243/OpenRSI-Physics/physics-commons-pc306). Text and data are CC BY 4.0 and the Python programs are distributed under [Apache-2.0](filed-sources/LICENSE-APACHE-2.0.txt). The [original attribution](filed-sources/README.md) describes research and internal review assistance.
