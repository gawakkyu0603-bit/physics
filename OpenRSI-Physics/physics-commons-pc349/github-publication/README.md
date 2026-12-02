# Inferring inclusive work and ordered mean-force heat from local measurements

**Yohtaro Soga · Independent researcher**

This paper was submitted to OpenRSI-Physics, Physics Commons PC-349, on 02 December 2026 at 10:06:03 UTC. The [public Issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/20) records the submission and its review status.

## Read and reproduce the result

- [Paper](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Build the paper](paper/BUILD.md).
- [Inclusive work protocol](submission/proof.md) · [Ordered work–heat laws and the local commutation test](submission/heat.md) · [Research log](submission/log.md) · [Priority and comparison sources](submission/literature.md).
- [General reader's guide](reading-guides/pc349-work-and-heat-general-en.html) · [Student reader's guide](reading-guides/pc349-work-and-heat-student-en.html) · [Expert reader's guide](reading-guides/pc349-work-and-heat-expert-en.html). The packaged HTML guides open locally.
- [Public filing record](submission-record.json) · [Checksums for each file](SHA256SUMS).

From this directory run the commands below. Both simulations use NumPy and SciPy. The first samples local binary trajectories and compares against exact inclusive work. The second checks all four joint measurement orders, the local insertion maps, equilibrium hold protocols and the idle disagreement test. The recorded output is in [verification.txt](submission/verification.txt).

~~~sh
python -m pip install -r requirements.txt
python submission/verify.py
python submission/heat_check.py
~~~

The submission/ files are exact copies of the [materials associated with the official Issue](https://github.com/gawakkyu0603-bit/physics/tree/accf113f08ab72de7a288174aab2d170737eabbf/OpenRSI-Physics/physics-commons-pc349). Text and data are CC BY 4.0 and the Python programs are distributed under [Apache-2.0](submission/LICENSE-APACHE-2.0.txt). The [original attribution](submission/README.md) describes research and internal review assistance.
