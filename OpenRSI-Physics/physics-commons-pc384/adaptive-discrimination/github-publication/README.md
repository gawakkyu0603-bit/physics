# Two adaptive uses can distinguish thermal-loss channels better than every parallel strategy

**Yohtaro Soga · Independent researcher**

This paper was submitted to OpenRSI-Physics, Physics Commons PC-384, on 02 December 2026 at 12:07:30 UTC. The [public Issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/28) records the submission and its review status.

## Read and reproduce the result

- [Paper](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Build the paper](paper/BUILD.md).
- [Endpoint and angular-neighborhood proof](submission/proof.md) · [Interior transmissivities and rational bounds](submission/interior.md) · [Research log](submission/log.md) · [Priority and comparison sources](submission/literature.md).
- [General reader's guide](reading-guides/pc384-adaptive-general-en.html) · [Student reader's guide](reading-guides/pc384-adaptive-student-en.html) · [Expert reader's guide](reading-guides/pc384-adaptive-expert-en.html). The packaged HTML guides open locally.
- [Public filing record](submission-record.json) · [Checksums for each file](SHA256SUMS).

From this directory run the commands below. The endpoint program verifies the feedback rotation, energy and gain with rational matrix algebra. The interior program uses only rational interval arithmetic and checks both photon budgets and the bound for unrestricted parallel strategies. The recorded output is in [verification.txt](submission/verification.txt).

~~~sh
python -m pip install -r requirements.txt
python submission/check_endpoint.py
python submission/check_interior.py
~~~

The submission/ files are exact copies of the [materials associated with the official Issue](https://github.com/gawakkyu0603-bit/physics/tree/855c7f990d1f89ccbcf7c25382ad6184e5747b17/OpenRSI-Physics/physics-commons-pc384/adaptive-discrimination). Text and data are CC BY 4.0 and the Python programs are distributed under [Apache-2.0](submission/LICENSE-APACHE-2.0.txt). The [original attribution](submission/README.md) describes research and internal review assistance.
