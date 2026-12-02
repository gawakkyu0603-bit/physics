# Vacuum support and the sharp one-photon threshold in thermal optical discrimination

**Yohtaro Soga · Independent researcher**

This paper was submitted to OpenRSI-Physics, Physics Commons PC-384, on 02 December 2026 at 10:53:30 UTC. The [public Issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/24) records the submission and its review status.

## Read and reproduce the result

- [Paper](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Build the paper](paper/BUILD.md).
- [Original proof](submission/proof.md) · [Research log](submission/log.md) · [Priority and comparison sources](submission/literature.md).
- [General reader's guide](reading-guides/pc384-optical-discrimination-general-en.html) · [Student reader's guide](reading-guides/pc384-optical-discrimination-student-en.html) · [Expert reader's guide](reading-guides/pc384-optical-discrimination-expert-en.html). The packaged HTML guides open locally.
- [Public filing record](submission-record.json) · [Checksums for each file](SHA256SUMS).

From this directory run the commands below. The one-use script checks direct Helstrom diagonalization and independent simplex optimization. The parallel and unequal-prior scripts use 52-digit Decimal arithmetic for their scalar roots, with small eigensolver comparisons. The output combines the three runs in order. The recorded output is in [verification.txt](submission/verification.txt).

~~~sh
python -m pip install -r requirements.txt
python submission/check_endpoint.py
python submission/check_parallel.py
python submission/check_priors.py
~~~

The submission/ files are exact copies of the [materials associated with the official Issue](https://github.com/gawakkyu0603-bit/physics/tree/45ca510f5d1c1cd947c4514228962d3d46ce0fc4/OpenRSI-Physics/physics-commons-pc384). Text and data are CC BY 4.0 and the Python programs are distributed under [Apache-2.0](submission/LICENSE-APACHE-2.0.txt). The [original attribution](submission/README.md) describes research and internal review assistance.
