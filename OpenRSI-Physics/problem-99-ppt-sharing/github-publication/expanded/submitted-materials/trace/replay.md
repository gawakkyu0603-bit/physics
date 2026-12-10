# Verification record

10 December 2026. This record gives the commands and results for the mathematical checks. The paper credits OpenPhysics-Bench's earlier dimension-ten construction and finite-receiver exclusion. No third-party run logs, benchmark matrices or checker source are distributed here.

| Command or comparison | Observed result |
|---|---|
| Search the public Commons issues and comments, including open and closed submissions, for Problem 99, antidegradability, extendibility, product kernels and UPBs. | The retrieved 461-issue, 2,124-comment snapshot and supplementary live searches located related threads on noisy qutrit separability and channel capacity. These are linked in the source comparison. |
| Read the original preprint's product-kernel theorem and the earlier benchmark record. | The original paper identifies the twenty full-spark rays. The benchmark run had already excluded ten receivers using a full-spark frame argument. |
| Compare the real-UPB construction and numerical Table II of Terhal et al. to the two-qutrit classification and the exact kernel argument. | The old real-UPB two-receiver extension supplies the lower bound. The numerical three-receiver report is in tension with the exact criterion under the stated nondegeneracy assumptions. The individual numerical instances were unavailable. |
| python -B check_full_spark_bound.py | Eight rational LDL pivots were positive, with expectation -1/500 on the singlet; the three-receiver Tiles Gram matrix had rank 81/81 modulo 1009. |
| python -B audit_99_tiles.py | The distinct rectangular system had column rank 81/81 modulo 101; both swaps and all 81 target marginal entries of the two-by-two extension were checked exactly. |
| python -B audit_99_input_rank.py | A ten-by-ten input-rank minor from the source pencil had determinant 21 modulo 101. |
| python -B verified_99_reference.py path/to/separately-obtained/baseline-certificate.json | Exact arithmetic verified that the normalized frame expectation is positive and below 10^-102, while the ten-receiver witness threshold exceeds 10^-85. The check was run separately by two agents. |
| python3 path/to/official/check.py submission | The original checker accepted the independent two-qubit dephasing control at A/L0, score 0. |

The separate adversarial review examined the tree of contractions in the proof, the rank-four extension, the known ten-receiver argument, the upper frame bounds and the locally dependent sector examples. It requested a nonunit-vector formulation for the rational frames and clear attribution of the earlier exclusion. The manuscript incorporates both changes.
