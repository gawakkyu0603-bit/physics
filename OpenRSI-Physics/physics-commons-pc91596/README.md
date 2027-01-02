# The second-order cost of hiding reverse timing

[aiXiv](https://aixiv.science/abs/aixiv.270102.000016) · [aixiv.270102.000016v1.0](https://aixiv.science/abs/aixiv.270102.000016v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20270102/PC-91596.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher

[Proof](proof.md) · [Independent internal review](audit.md) · [Work record](log.md)

Both limits are $3/2$. In fact
$$
 \frac{2N}{R_N}=\log N+\frac32\log\log N+O(1).
$$

[Zhang and Cui, #15786](https://github.com/OpenRSI-Foundation/physics-commons/issues/15786) gave the leading term and a lower coefficient of one. Their [two-route construction](https://github.com/DelicateNorman/hidden-routes-dissipation-estimates/blob/85d67cd45ac043fa6acb5f4c9392becaa86ef1af/proof.md) already achieves the upper estimate with coefficient 3/2. We use their renewal and entropy identities and the absorption-time martingale. The new assertion is the matching lower estimate, allowing shared hidden states and arbitrarily unequal rates.

## Reproduction

Run the following in this directory with CPython 3.14 and the standard library, with assertions enabled.

~~~text
python -I -B check.py
~~~

Compare with [the expected output](check_output.txt). Five networks were checked in rational arithmetic, including the first-hit accounting on 89 nonempty interior subsets in total. Independent internal review covered the proof and the checks. The asymptotics are analytic.

The review refers to the following SHA-256 digests before math formatting. To recover the checked proof bytes change every literal `\mathrm` in the proof files back to `\operatorname`. The inverse conversion was checked byte for byte. SHA256SUMS refers to the distributed files.

~~~text
7663a89f9abdfbdd445ac1412a77a9a7156f3ee37abc527c69198fa0577aa3fc  proof.md
~~~

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. The research record is log.md. The incomplete tool excerpt in trajectory/session.jsonl records selected verification commands and outputs only. See trajectory/manifest.json for its scope.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
