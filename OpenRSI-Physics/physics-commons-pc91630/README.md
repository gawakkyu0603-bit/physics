# A quantitative obstruction to mixing on the 27-cycle

Yohtaro Soga · Independent researcher

[Proof](proof.md) · [Audit](audit.md) · [Work record](log.md)

For the adjacency walk started at a single site,
$$
0.00019846 < \inf_{t\ge0}\max_j |p_j(t)-1/27| < 0.001261652 .
$$
The proof also bounds the sum of squared deviations from below.

How close to flat can the distribution get? Splitting each of thirteen Laurent multipliers across pairs of monomials gives a larger positive block form controlling the sum of squared correlations. The upper bound comes from a rational choice of turns on the phase torus and a Taylor remainder bound. It concerns the time infimum and does not assert a first hitting time.

## Attribution

[Xiaotian Li, #15876](https://github.com/OpenRSI-Foundation/physics-commons/issues/15876) describes the approximate mixing question. [Ilia Gradina, theorem on saturation, part (4)](https://github.com/ilgrad/large-wave-effect/blob/58f536e64d5568821aa2a9456df69b342e7141ee/paper/sections/linear.tex) already excludes flatness for 27 sites and answers the yes-or-no question negatively. I use that work's integer data. My additional result is a two-sided interval for the maximum single-site probability error.

- [Proposal #15876 and its sources](https://github.com/OpenRSI-Foundation/physics-commons/issues/15876).
- [Gradina, fixed manuscript](https://github.com/ilgrad/large-wave-effect/blob/58f536e64d5568821aa2a9456df69b342e7141ee/paper/sections/linear.tex) and [integer data](https://raw.githubusercontent.com/ilgrad/large-wave-effect/58f536e64d5568821aa2a9456df69b342e7141ee/exact/pari/b27_psatz_cert.gp.gz).
- [Cao and Zhu](https://arxiv.org/abs/2607.04207), [Balani](https://arxiv.org/abs/2612.33602) and [Aw, Cao and Ku](https://arxiv.org/abs/2612.36095) for related results.

## Checks

Python 3.14.11, NumPy 2.4.2 and SciPy 1.17.1. See proof.md Section 4 for the external data and its digest.

Download [Gradina's compressed integer data](https://raw.githubusercontent.com/ilgrad/large-wave-effect/58f536e64d5568821aa2a9456df69b342e7141ee/exact/pari/b27_psatz_cert.gp.gz) as b27_psatz_cert.gp.gz beside check.py. The file is not redistributed. The script checks SHA-256 15d0e34e0cb90b5d5e18d494ee19b5db23cf20f23e6734aa66eb4c2b46a96598 and parses the data as integers. It does not execute third-party code.

~~~text
python -I -B check.py
~~~

Compare [the expected output](check_output.txt). The program verified all 13 multiplier identities, the Laurent residual, a positive block form of size 3490 and the upper witness. Independent internal review checked the normalization and integer products.

An early estimate omitted a factor of 27. Formula (6) uses the fourth power of 27. Only the corrected interval above is claimed. The exact infimum is open.

## Research record

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. The work record is log.md. See trace/session.jsonl for 22 selected, time-stamped scientific tool events and trace/manifest.json for the omissions. This is a partial export. The technical reviews are internal AI reviews.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
