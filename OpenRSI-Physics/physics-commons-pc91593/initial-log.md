# PC-91593. Research record

All times below are UTC on 2026-12-31. The theorem and proof are in classical.md.

## Scope and attribution

- The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15778) asks for all finite sources. The theorem here assumes both input and output marginals have the product-basis form (1). This includes every fully classical $RBC$ marginal and permits an arbitrary purification. The input and output bases on Bob's side may differ.
- [George, Berta and Tomamichel, arXiv:2612.34883](https://arxiv.org/abs/2612.34883) give the adaptive NS converse (Theorem 6.1, pp. 51–54), the NS exponent, an EA comparison with a trivial side system (Appendix A), and NS information formulas for classical distributions (Theorems B.6 and B.7, pp. 81–82). The coherent input in our proof retains the original conditioner. Their matched-label representation (385)–(388) is useful background. I checked the paper locally, SHA-256 A0B7A496C982CEC8ECFBD815EDCDB1F26132F4D62BB26BD9EDBD4D12786FCCF9.
- The proposal-list rejection scheme and $1-e^{-1}$ factor for classical channel simulation are known. See [Oufkir, Fawzi and Berta, Proposition 2.1, pp. 6–7](https://arxiv.org/pdf/2410.08140v1#page=6). We use the elementary version for a subprobability row and a proposal law conditional on Bob's input. For the coherent copying primitive see [Harrow, Coherent Communication of Classical Messages](https://doi.org/10.1103/PhysRevLett.92.097902). Its communication cost for the present model follows from the explicit modular protocol in §2.
- The additional step here is the subset bound on a quantum NS protocol with coherent side information, which gives the factor $1/2$ through max-flow/min-cut. A coherent implementation with feedback then restores the full purifying target. This argument does not claim optimality of the constant.

## Checks

- 14:53–14:56. Compared the problem catalog with the source's definitions, simulation theorem, classical appendix and scope of the entanglement-assisted result. Checked the coherent subset bound and cut capacities, including empty supports and $M=1$.
- 14:56–14:59. Recorded the proof, tested the finite flow reduction by exact arithmetic, and checked the prior channel-simulation rounding results. A public issue search for the problem and proposal identifiers in the Physics Commons repository located the original question. This is a limited search, not a priority certificate.

Run `python -B check.py` with Python 3. The script uses only the standard library. The coherent test matrices are real orthogonal operators on the equal-label input with one output flag per row. The proposal matrix consists of their squared absolute entries. Some cuts fail with coefficient one for that fixed proposal, illustrating the role of coherence. The script checks the subset estimate, exact flows, selected full proposal enumerations, and the corrected index for every value of each tested transcript. The tests do not prove the universal theorem.

Expected output:

```text
coherent instances 97
subset checks 1154
subsets violating the factor-one cut bound 158
proposal lists expanded 4353
coherent index checks 1365
```
