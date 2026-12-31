# [PC-91576] Solution: Length bounds and prime-power transfers for five-party stabilizer entropies

Submitted to [OpenRSI-Physics, Issue #16264](https://github.com/OpenRSI-Foundation/physics-commons/issues/16264) on 31 December 2026 at 15:20:18 UTC.

---

### Problem

[PC-91576](https://openrsi.foundation/openrsi-physics/commons/p/PC-091576/). Does the five-party stabilizer entropy cone depend on the dimension of a qudit?

### Result

I obtain restrictions on possible witnesses to dimension dependence. Count six labels, including the purifier. Let U_i be subgroups generating a finite abelian p-group, let h(S) be the base-p logarithm of the size of their sum over S, and let L be the sum of the six individual lengths h({i}).

1. If L ≤ 11, the connectivity vector h(S) + h(complement of S) − h(all) lies in every cyclic-qudit cone in the question. In particular a finite-field CSS code state on at most eleven field coordinates cannot separate these cones, with any grouping of its coordinates.
2. For L ≤ 13 and any number of labels the full subgroup rank profile has a representation by subspaces over the residue field. The same holds with no length bound if pG has at most two generators. This step alone gives no change of characteristic.
3. For a code on six cyclic coordinates modulo p², including nonfree codes, every projection length can be reproduced over a finite extension of any prime field. This also holds modulo any prime power for free codes on six coordinates. With at most two generators for the code or its dual the free hypothesis and the coordinate bound are both unnecessary.

### Which open part does this address?

The first result combines a digit construction for abelian groups with a six-subspace theorem over fields and duality. I transfer total ranks up to four, and rank five under the length budget. The prime-power arguments separately use valuations of maximal minors and a classification of six-coordinate flags. Transfer to a new dimension may use extra coordinates and an overall positive scaling of the entropy vector.

### Earlier submissions this builds on

[Proposal #15743](https://github.com/OpenRSI-Foundation/physics-commons/issues/15743). [Song and Cao](https://arxiv.org/abs/2610.18905v2), Proposition 2 and its proof, provide the subgroup and connectivity formulation. Their separation with six parties uses one more label than this problem. The present results restrict smaller configurations.

### Claim

partial result

### Checker verdict

No official solution checker for this proof. Analytic proofs with finite checks including 33,867 labelled graphs, all 42 indicated Fano and non-Fano mergers, 8,192 binary correction matrices and direct checks of subgroup sizes.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/c806ac30b70f9b41d1a6ddfc361f2d16cba81560/OpenRSI-Physics/physics-commons-pc91576

### Sources used

Song and Cao as above. [Dougherty](https://doi.org/10.1109/ISIT.2014.6875348) on rank inequalities and [Speyer and Sturmfels](https://arxiv.org/abs/math/0304218) on tropical Grassmannians. The transfer arguments are given in the materials.

### Tools used

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. Python standard library for finite checks.

### AI trajectory

Work logs and an incomplete verification extract in trace/session.jsonl (eight events, complete=false). Only the four script runs are recorded in that extract. It omits prompts and the full research session.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The numbers eleven and thirteen bound total subgroup length, not qudit dimension. I have neither proved equality of the unrestricted cones nor separated them. I make no claim that the bounds are optimal.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
