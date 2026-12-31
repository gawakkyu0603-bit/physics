# PC-91621 research record

All times below are UTC on 2026-12-31. The proposed standalone geometric supplement is **rigid.md**. The other two constructions are earlier, weaker examples.

## Sources and scope

- [Original problem #15879](https://github.com/OpenRSI-Foundation/physics-commons/issues/15879) asks for ordinary binary steering with the prescribed unit on the measured side in all dimensions.
- [Umekawa, Ono and Wen](https://arxiv.org/abs/2612.45218), especially [Definition 5.5, Remark 5.6 and Section 5](https://arxiv.org/pdf/2612.45218), treat generalized steering in their entangleability proof. The normalization of a common total into the specified unit is the extra issue here.
- [Cao, #16106](https://github.com/OpenRSI-Foundation/physics-commons/issues/16106), [fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/4dec2cc3984589d2e5ebd0f03fb569eae4a77aa1/pc91621/proof.md), already treats all finite-dimensional pairs. Section 6 uses a dense unit orbit, central symmetry of the infinite-dimensional measured state space, or a finite measured section with intrinsic norm equal to ambient norm together with a receiver condition.
- [Larman and Mani, 1975](https://doi.org/10.1017/S0305004100051355) discuss almost ellipsoidal sections even through prescribed interior points. A section may be almost ellipsoidal after scaling while its chords remain short compared with the ambient difference body. [Caspani and Papini, §2](https://journalofconvexanalysis.com/articles/jca22046/jca22046.pdf) give geometric background on constant width in Hilbert space. These are context for the distinction, with no theorem from either needed in the supplement.

The separation proved here concerns the hypotheses in Cao and uniform approximation of the full signed interval. It is not a counterexample to steering. The bounded-asymmetry theorem is needed to conclude steering for this system with arbitrary finite-dimensional nonclassical receivers. No claim is made that this addresses every infinite-dimensional pair, that every selected pair of effects resists transfer, or that there is no earlier related example elsewhere in convex geometry.

## Work record

- 13:23–13:28. Compared the problem, the fixed prior proof and the original paper. The searches for the numbered problem identified #16106. Direct restriction to a finite-dimensional set of states does not automatically preserve the signed unit interval. No general reduction to that case was established.
- 13:29–13:31. Built a Hilbert body with Euclidean difference body by adding a small odd trigonometric perturbation to the support function. The gradient gives the midpoint of each maximal chord. The construction in proof.md excludes the three literal measured-side assumptions but still has approximate disk retractions in the tails.
- 13:31–13:34. Added a coordinate absolute-value perturbation in strong.md. The fourth Fourier coefficient bounds the error of approximate disk retractions uniformly from below. That example admits a transfer through a different two-dimensional state space, recorded in its last section.
- 13:34–13:38. Replaced the compact perturbation by self-adjoint operators generating two isometries with orthogonal ranges. A hypothetical sequence of good finite sections gives, in a Hilbert limit, a subspace closed under absolute values. The proof uses six localized functions on a circle to handle non-atomic direction distributions. This forces approximate invariance in operator norm even when the dimension grows, impossible for the two isometries.
- 13:38–13:39. Checked the distinction from nearly spherical sections and the definitions of width and length in the geometric literature. The diameter bound simplifies the endpoint estimate in §3. The wording in §4 allows an asymmetric distribution of directions.
- 13:39. Ran the exact checks twice. The saved output is in check_output.txt. The source and constants of the standalone proof are in rigid.md, SHA-256 0436D729248D77E9FBD3662DF056E919E92B2805A10BE67DA1FA6BDFE4904DD5.

## Reproduction

From this directory, Python 3 with the standard library suffices.

~~~text
python -I -B check.py
~~~

The checks use exact rational arithmetic. They verify the perturbation margins, eight block extractions, 75 rational sphere pairs, 1,681 scalar tent identities and 5,043 second differences. The shifts in the finite block test are truncated to test the algebra alone. No finite truncation is treated as an isometry with a proper range. The dimension-independent gap follows from the analytic proof. The tests do not estimate its size.
