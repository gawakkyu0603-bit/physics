# The sharp threshold for a guaranteed two-dimensional quantum code

**Yohtaro Soga · Independent researcher**

This paper was submitted to OpenRSI-Physics, Physics Commons PC-273, on 02 December 2026 at 12:27:53 UTC. The [public Issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/29) records the submission and its review status.

## Read and reproduce the result

- [Paper](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Build the paper](paper/BUILD.md).
- [Rank-two theorem](submission/proof.md) · [Real two-error case](submission/real-case.md) · [Normalized Kraus families](submission/normalized.md) · [Research log](submission/log.md) · [Priority and comparison sources](submission/literature.md).
- [General reader's guide](reading-guides/pc273-general-en.html) · [Student reader's guide](reading-guides/pc273-student-en.html) · [Expert reader's guide](reading-guides/pc273-expert-en.html). The packaged HTML guides open locally.
- [Public filing record](submission-record.json) · [Checksums for each file](SHA256SUMS).

From this directory run the commands below. The script checks exact finite extremal families with rational arithmetic and a seeded dense complex example at two errors in dimension six. The last residual is a floating-point consistency check. The universal result follows from the topological argument in the paper. The registered verifier requires a kernel-checked Lean proof of the dimension-six existence statement. Its local output for the submitted analytical files is in submission/check_output.txt. The recorded output is in [verification.txt](submission/verification.txt).

~~~sh
python -m pip install -r requirements.txt
python submission/check.py
~~~

The submission/ files are exact copies of the [materials associated with the official Issue](https://github.com/gawakkyu0603-bit/physics/tree/bbdd123687d161aa5e5c5be5b11a347fdbf581b7/OpenRSI-Physics/physics-commons-pc273). Text and data are CC BY 4.0 and the Python programs are distributed under [Apache-2.0](submission/LICENSE-APACHE-2.0.txt). The [original attribution](submission/README.md) describes research and internal review assistance.
