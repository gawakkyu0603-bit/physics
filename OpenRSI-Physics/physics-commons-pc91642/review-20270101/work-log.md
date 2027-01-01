# PC-91642 · Supplement work record and limits

1 January 2027 UTC. Targeted mathematical review and drafting with OpenAI Codex (GPT-6 family). This record describes the current review. It cannot reconstruct the original derivation or supply any missing history of the original submission.

## Scope and source comparison

The assessment of [#16394](https://github.com/OpenRSI-Foundation/physics-commons/issues/16394) singles out continuation on a finite cover and the path and sign conventions for simultaneous crossings. I read [the problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/15978) and compared the three archived proofs with [the fixed submission](https://github.com/gawakkyu0603-bit/physics/tree/b6f529f9e854b674e72272f3a519130d3e52bf7f/OpenRSI-Physics/physics-commons-pc91642). Their Git blob identifiers agreed.

| File | Git blob |
| --- | --- |
| proof.md | 2ef79d15cddbd3c73d92798b5b0a44c162c05062 |
| equality.md | 119109d918013c6d97b318e71400e1e4fa0f66f2 |
| all-levels.md | 6d94f8a634aa5d6a26e32413993581245feb4b34 |

The [supplement](supplement.md) gives a standalone account of the same three sufficient conditions. I found no need to weaken them. I checked the hypotheses and dependencies of [Cao, §§1–3 and 7](https://github.com/gitchw/physics-commons-contributions/blob/1c6a0e9c23d0b71ccdef2a7217df2c314dc3e7dc/pc91642/proof.md) and [Titov, §§1 and 4](https://github.com/DTitovAI/physics-commons-research/blob/9fe098e44412a834c921bda1b1c4a1f4fb5c6503/pc-91642/proof.md). Section 7 credits the generic smooth case and identifies the quartic example already in the submission.

I checked [Hmidi, §§4.3–4.4](https://arxiv.org/html/2609.07895v1#Ch4.S3) for the finite Laurent result and conjecture, [Gómez-Serrano, Park, Shi and Yao, Theorem 2.2](https://arxiv.org/pdf/1908.01722#page=9) for the angular interval, and [Pakovich, Roytvarf and Yomdin, §4](https://arxiv.org/pdf/math/0312353#page=24) for the general continuation context. I consulted the indicated passages, without auditing the complete proofs of these external results. A targeted web search used “rotating vortex patches rational lemniscates conformal finite Laurent ellipse Burbea algebraic rigidity”. This is a limited comparison with the cited works and the three Commons contributions, with no literature priority claim.

## Mathematical checks

- Local Cauchy determinations differ by a sheet or agree on each connected overlap. A finite chain of comparisons handles tangencies and arcs lying along the contour. Section 2 uses a change of germs when possible and proves puncture extension of the coefficients themselves otherwise. The latter alternative applies in the equality case.
- The path from a chosen pole sector through a prescribed transverse oval segment is constructed on the punctured normalization. Its projection transports every inverse label together. The proof includes reducible full relations, a real level containing infinity, and initial finite limits on the contour.
- In §5 the jump of a moving current-side determination is separated from the correction needed for two interior germs. The invariant (7) strengthens the earlier nonvanishing argument. The product at a mixed crossing has limit exactly the area divided by $\pi$.
- The example in §7 puts shared poles on the component carrying the physical oval. Two explicit loops move the distinguished sheet on opposite sides. The general slope inequality independently excludes the example.

## Reproduction and limits

Run this command in the supplement directory with Python 3.9 or later, with assertions enabled. Only the standard library is needed.

~~~text
python -I -B check_supplement.py
~~~

I ran [the script](check_supplement.py) using CPython 3.14.11 on Windows and compared the result to [the transcript](check_supplement_output.txt) after newline normalization. It checks all local opposite-side states permitted by the signed invariant under the indicated residue constraints. It also tests 330 label pairs of unit-disk models with finite and infinite images of infinity, in both directions and three processing orders. The known disk integrals give an independent test of the exchange law.

For the example it rotates source and target coordinates to make both rational maps real-coefficient up to a sign. Polynomial greatest common divisors over the rationals check the finite critical fibers for $2\le m\le16$. The branch-count arithmetic assumes the local degrees in §7. The program does not establish analytic continuation, homotopy, irreducibility, the general residue induction, or the rigidity theorem. These require the mathematical arguments in the supplement. This review gives no grade prediction.
