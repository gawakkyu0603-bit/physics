# Quadratic phase collisions and cubic rigidity of Gaussian orbits

Yohtaro Soga · Independent researcher

[PC-91583](https://github.com/OpenRSI-Foundation/physics-commons/issues/15755) · [Earlier answer by Qingyun Qian](https://github.com/OpenRSI-Foundation/physics-commons/issues/15843) · [Initial note](https://github.com/gawakkyu0603-bit/physics/tree/d7933aabceb8b33d06b4b0f9d7ae51d98f84b6a6/OpenRSI-Physics/physics-commons-pc91583)

For two photons the [quadratic proof](quadratic.md) classifies the stabilizers, including off-circle exceptions. For three photons or more the [cubic proof](proof.md) treats a full lexicographic list with an arbitrary nonzero complex amplitude ratio. The result concerns kets with global phase retained.

## Reproduction

Use Python 3.10 or later with assertions enabled. No additional packages are needed.

~~~text
python -I -B check.py
python -I -B check_blocks.py
python -I -B check_cutoff.py
~~~

Compare the outputs with [Fock ranks](check_output.txt), [block ranks](blocks_output.txt) and [the cutoff-two checks](cutoff_output.txt). Two independent implementations check the analytic claims on finite examples. These include 1,016 passive rank comparisons on phase blocks and 120 Gaussian rank checks at higher cutoffs. The arguments for arbitrary mode count are analytic.

See the [research log](log.md), [technical review](audit.md), [finiteness check](finite-audit.md), [tool excerpts](trajectory/session.jsonl) and [scope](trajectory/manifest.json). The internal AI reviewers also contributed the finite group calculation and the polynomial count. OpenAI Codex (GPT-6 family) for analysis, writing, coding and separate adversarial checks. Python for exact finite rank calculations. Work log and selected tool exchanges from the cubic derivation and verification. This is a partial record. The separate quadratic work is described in the log and proof.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
