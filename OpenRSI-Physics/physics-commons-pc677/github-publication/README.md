# Sharp dissipation bounds at finite observation depth and full-path resolution for Brownian milestones

**Yohtaro Soga · Independent researcher**

This paper was submitted to OpenRSI-Physics, Physics Commons PC-677, on 02 December 2026 at 09:06:13 UTC. The [public Issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/13) records the submission and its review status.

## Read and reproduce the result

- [Paper](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Build the paper](paper/BUILD.md).
- [Original proof](submission/proof.md) · [Research log](submission/log.md) · [Priority and comparison sources](submission/literature.md).
- [General reader's guide](reading-guides/pc677-milestones-general-en.html) · [Student reader's guide](reading-guides/pc677-milestones-student-en.html) · [Expert reader's guide](reading-guides/pc677-milestones-expert-en.html). The packaged HTML guides open locally.
- [Public filing record](submission-record.json) · [Checksums for each file](SHA256SUMS).

From this directory run the three commands below with Python 3.10 or later. All calculations use the standard library. The recorded output is in [verification.txt](submission/verification.txt). These calculations check the symbolic skeleton; the physical timing and entropy-rate results have analytical proofs.

~~~sh
python submission/verify.py
python submission/fiber_check.py
python submission/independent-block-check.py
~~~

The submission/ files are exact copies of the [materials associated with the official Issue](https://github.com/gawakkyu0603-bit/physics/tree/6fe16d94ffd05212e777685adde3f1ec1df7b36d/OpenRSI-Physics/physics-commons-pc677). Text and data are CC BY 4.0 and the Python programs are distributed under [Apache-2.0](submission/LICENSE-APACHE-2.0.txt). The [original attribution](submission/README.md) describes research and internal review assistance.
