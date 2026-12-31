# PC-91576 research and verification record

## Scope and sources

On 31 December 2026 UTC the catalogue entry and [proposal #15743](https://github.com/OpenRSI-Foundation/physics-commons/issues/15743) specified a cyclic qudit and five parties plus a purifier, allowing unboundedly many coordinates at each. The issue had two administrative comments. Searches in the public issue repository for 91576, 15743 and the five-party stabilizer phrase did not locate another solution at that check.

[Song and Cao, arXiv:2610.18905v2](https://arxiv.org/abs/2610.18905v2), Proposition 2, gives the dictionary between stabilizer cones and subgroup rank functions via connectivity, and their discussion leaves the five-party dimension question open. Their elimination of qudit-phase details is an input here. The small-rank determinant-valuation method is related to the characteristic independence of the small tropical Grassmannians in [Speyer and Sturmfels](https://arxiv.org/abs/math/0304218). The direct valuation extension in free.md supplies the exact finite-residue version used in these notes.

## Results and checks

- The initial square-exponent construction lifted the reduction matroid of six columns and recorded a first-order correction to each projected rank. This gives an explicit two-column transfer in the residue characteristic.
- The cross-characteristic version in square.md classifies the remaining flags by ranks after duality, distinguishing cases with and without a nonzero correction. At 14:57 UTC the low-rank cases had been separated. The completed draft uses an affine interpolation argument for the plane case. The free-code case invokes free.md.
- The all-exponent construction in free.md uses an extension of the maximal-minor valuations one column at a time. The six-column bound in rank three enters through the three-cross-product determinant identity. The proofs were recorded around 15:00 UTC.
- At 15:01 UTC the standard-library check **python -I -B check.py** passed. The output is in check-output.txt. For two fixed flags of ranks $(2,3)$ and $(2,4)$ over $\mathbb F_2$, the program enumerates every binary correction matrix and computes actual projection cardinalities over $\mathbb Z/4$ by listing the codewords. It checks each against paired-column ranks over $\mathbb F_{101}$. The second test constructs 40 transfers of full-minor valuations for free rank-three codes, verifies every maximal minor and compares all 64 projected lengths with ordinary ranks after expansion of the target truncated polynomials. It uses seed 91576. These finite comparisons do not establish the general theorems.

## Extension to subgroup lengths

After 15:04 UTC the rank-two determinant construction was extended to include arbitrary elementary summands by retaining leading residues of determinants. The resulting argument in digits.md also uses the six-column lifting observation and duality. It treats any number of labels, with the stated restrictions on the group or its total subgroup length. The dual singleton lengths need not be preserved, so the field dual uses padding to the original block sizes.

The independent test **python -I -B check_digits.py** compares direct enumeration of the original subgroups against ranks of digit-expanded columns and their shifts. A first version of the test read obsolete row entries after elimination and failed. Reading coefficients from the current row fixed the checker. All 5,489 subsets of at most three generators in the order-32 test group and 200 more lists passed. The 128 subset identities in a dual with one lost singleton also passed. Output is in check_digits-output.txt.

The notes prove inclusions for the stated subclasses. They do not determine the full five-party cone. No claim of priority beyond the cited comparison is made.
