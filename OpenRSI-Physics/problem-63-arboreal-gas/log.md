# Research log

**Research scope.** The project concerns the mathematical estimates and their exact verification. The accompanying ordinary forest is a negative control for the official checker.

1. Compared the official entropy spin-alignment and weighted-forest problems. Chose the latter because a wheel admits two-dimensional transfer matrices, positive activities can be independent, and direct graphic-matroid enumeration gives an independent check.
2. Read the public wheel theorem and separated Bado's earlier multivariate transfer formula from his unit-weight sign theorem. Starting from a present-spoke/unoccupied-rim description, refactored normalized matrices into a unipotent shear and an identity plus a fixed rank-one matrix. Coefficient expansion of the trace by the set of missing rim edges independently recovered the partition function.
3. Calculated the two-spoke identity first. The rim–rim case in the original basis did not give a transparent sign. Conjugating the rim derivative to a diagonal projector exposes the required signs of the four block entries. A direct expansion for a mixed pair yields competing positive terms. Two elementary determinant recurrences and arithmetic–geometric mean prove the strict mixed sign.
4. Checked earlier three-terminal interface work. It gives strictness directly for adjacent edges and indirectly for disjoint pairs via two width-two fan replacements and a seven-vertex theorem. Accordingly the qualitative weighted-wheel result does not carry a novelty claim. The quantitative question remained, and minimization over the spoke activities yielded explicit sharp lower endpoints for each pair type, plus a coefficientwise certificate for the same-type excess.
5. Observed that the constant of the transfer trace exactly controls the weight of the full-rim configuration. This gives a sharp universal parameter range. Direct calculation beyond the range found positive covariance within the modified model. It has no effect on the unsolved official counterexample task.
6. At 13:01:13 UTC on 3 December 2026 checked all 149 open and closed official Issues by problem number and subject and all bodies by exact identifier. No hit. Identified QuantumBFS #251; credited the organizer's two frontier runs and their previously published scope. See the live-source snapshot and literature analysis.
7. Exact direct enumeration used rollback-free vertex-component partitions: a subset contributes only if adjoining each selected edge joins two previously disconnected components. Independently, changing each marked transfer variable between zero and one produces a mixed derivative by finite differences on a multiaffine polynomial. The two methods agree with all three arc formulas and their zero-spoke sharp infima on 1,715 edge-pair cases, including five exterior examples. A separate program builds the coefficient polynomials directly from edge subsets and checks the two endpoint mixtures at sizes 3 to 6, totaling 128 polynomial checks. In the ordinary wheel of size 3 the signed mixed polynomial has a coefficient −2, justifying the same-type limitation of the coefficient theorem.
8. The independent reviewer used symbolic matrices and a different graph enumerator. They verified the strict signs and sharp envelopes and contributed a polynomial mixed-pair certificate. Their initial audit applied to the manuscript hash recorded in their report. After this audit we distinguished incident from nonincident mixed pairs. All coefficients are nonnegative for incident pairs. Every nonincident pair specializes to the opposite wheel on three rim vertices and hence has a coefficient $\lambda-2$. The 128-polynomial check now covers this precise classification, and a separate reviewer checked the extension. The negative coefficient in step 7 limits a claim covering every mixed pair.
9. Reproduced both independent programs from the human-readable release layout using Python 3.12.3 with SymPy. Their outputs matched the original review. The independent coefficient check expanded 308 labelled pair/parameter cases and located a negative coefficient in exactly 100 cases. The underlying independent report identifies its original reviewed submission hash and includes a later coefficient-classification addendum.
10. The underlying frontier task package was obtained at revision 84d6102856c51dd7769abd16c7276cad3ce3aaa4. Its mathematical source cutoff is 10 November 2026. It permits original code and independent derivation and forbids third-party witness/certificate files and solution implementations. We used the 26 November Schubr paper, the 29 November Guo preprint and subsequent organizer results only for priority and interpretation. The transfer identities, sharp envelopes, examples and the classification proof are independently checkable without them. The gated source files are excluded from the proposed materials.
11. Constructed a genuine forest negative control on the three-spoke wheel with six unequal rational activities. The unchanged Linux checker (SHA-256 0c20043a4318a50546b16a4739554091521f6a485993aefb872837d3db440960) returned valid, A, L0, score 0, scaled gap −71797547052 at denominator 255255, records version 546368dd7a3e. The independently enumerated covariance is −2564198109/771214792432. This verdict concerns the accompanying graph. The analytical theorem and the modified whirl model have no positive official score.

## Reproduction

Run the following in this directory with Python 3.10 or later and ordinary assertions enabled. The research verification uses no network or nonstandard packages.

~~~console
python -B check_wheels.py
python -B symbolic_checks.py
~~~

The generated files are wheel-verification.json and symbolic-results.json. The separate independent reviewer used SymPy for the generic-matrix checks. To reproduce the independent checks and the genuine forest control, use the following commands. TASK_PACKAGE denotes an authorized local copy of the official frontier task folder.

~~~console
python -B independent-review/verify.py
python -B independent-review/verify_classification.py
python3 -I TASK_PACKAGE/check.py submission
python -B check_control.py
~~~

The full control stdout is in [check_output.txt](check_output.txt). The submission input is [graph.json](submission/graph.json). To refresh public problem and Issue metadata separately, run python -B public_status.py; the timestamp and Issue count may change. The official checker expects a positive-covariance graph construction. The model above the interpolation threshold includes a cycle by definition and is ineligible for that purpose.
