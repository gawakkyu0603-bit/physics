# Length bounds and prime-power transfers for five-party stabilizer entropies

Yohtaro Soga · Independent researcher

## Results for PC-91576

I obtain restrictions on possible witnesses to dimension dependence. Count six labels, including the purifier. Let U_i be subgroups generating a finite abelian p-group, let h(S) be the base-p logarithm of the size of their sum over S, and let L be the sum of the six individual lengths h({i}).

1. If L ≤ 11, the connectivity vector h(S) + h(complement of S) − h(all) lies in every cyclic-qudit cone in the question. In particular a finite-field CSS code state on at most eleven field coordinates cannot separate these cones, with any grouping of its coordinates.
2. For L ≤ 13 and any number of labels the full subgroup rank profile has a representation by subspaces over the residue field. The same holds with no length bound if pG has at most two generators. This step alone gives no change of characteristic.
3. For a code on six cyclic coordinates modulo p², including nonfree codes, every projection length can be reproduced over a finite extension of any prime field. This also holds modulo any prime power for free codes on six coordinates. With at most two generators for the code or its dual the free hypothesis and the coordinate bound are both unnecessary.

The first result combines a digit construction for abelian groups with a six-subspace theorem over fields and duality. I transfer total ranks up to four, and rank five under the length budget. The prime-power arguments separately use valuations of maximal minors and a classification of six-coordinate flags. Transfer to a new dimension may use extra coordinates and an overall positive scaling of the entropy vector.

The numbers eleven and thirteen bound total subgroup length, not qudit dimension. I have neither proved equality of the unrestricted cones nor separated them. I make no claim that the bounds are optimal.

## How the proofs fit together

- [Field transfer in rank four](field/proof.md) includes duality, restriction of scalars and embedding a prime alphabet in a cyclic alphabet. [Rank five and length eleven](field/length11.md) finishes the field argument.
- [Abelian subgroups](groups/digits.md) gives the same-characteristic transfer. For six labels of total length at most eleven, concatenate bases for the representing subspaces as the columns of a generator matrix. The block-projection ranks are its subspace ranks. The length-eleven result and the entropy dictionary now apply.
- [Free modules](groups/free.md) and [all six-coordinate codes at exponent two](groups/square.md) give separate cross-characteristic results. Use the embedding of field/proof.md §4 for any desired cyclic dimension by choosing a prime divisor. Merging coordinate labels only restricts the list of projections.
- Internal checks of [rank four](field/review-rank4.md), [rank five](field/review-length11.md), [subgroup length](groups/review-digits.md), [free modules](groups/review-free.md) and [prime squares](groups/review-square.md).

## Attribution

[Proposal #15743](https://github.com/OpenRSI-Foundation/physics-commons/issues/15743). [Song and Cao](https://arxiv.org/abs/2610.18905v2), Proposition 2 and its proof, provide the subgroup and connectivity formulation. Their separation with six parties uses one more label than this problem. The present results restrict smaller configurations.

Song and Cao as above. [Dougherty](https://doi.org/10.1109/ISIT.2014.6875348) on rank inequalities and [Speyer and Sturmfels](https://arxiv.org/abs/math/0304218) on tropical Grassmannians. The transfer arguments are given in the materials.

## Reproduction

Use Python 3.10 or later and the standard library. Run these from the root.

~~~sh
python -I -B field/check.py
python -I -B groups/check.py
python -I -B groups/check_digits.py
python -I -B groups/check-digits.py
~~~

Compare [field output](field/check-output.txt), [prime powers](groups/check-output.txt), [digit transfer](groups/check_digits-output.txt) and [independent enumeration](groups/check-digits-output.txt). The underscore and hyphen distinguish the two subgroup tests. SHA256SUMS covers every other file. The finite checks supplement the analytic proofs.

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. Work logs and an incomplete verification extract in trace/session.jsonl (eight events, complete=false). Only the four script runs are recorded in that extract. It omits prompts and the full research session.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
