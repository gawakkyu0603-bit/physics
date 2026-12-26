# PC-91002 research and verification record

## Subject and credit

26 December 2026 UTC, 27 December JST. This work addresses [Zhang and Cui's proposal #8977](https://github.com/OpenRSI-Foundation/physics-commons/issues/8977). Their [assignment notice](https://github.com/OpenRSI-Foundation/physics-commons/issues/8977#issuecomment-8102056605) concerns the question. I used the [fixed TeX manuscript](https://github.com/DelicateNorman/rotating-saddle-threshold/blob/054f0e18976f579bed6bcca615f38a10c3eade46/proof.tex), in particular the Floquet condition and centering in Sections 1–2, the known rotating upper bound in Section 3, the statement of the first-harmonic and small-parameter results in Sections 5–10 and the scope in Section 12. Passing to absolute Fourier coefficients in the search for a violating pair is also in the proposers' note. These results are prior work.

The open part was the global lower bound for arbitrary complex drives at every allowed repulsion. The proof establishes a stronger inequality for the variance of a product without any repulsion parameter. The proof of equality applies to the actual Fourier supports and yields a complete description of attaining drives. No assertion about every orbit being bounded at the threshold is needed.

## Search coverage

I searched Physics Commons by PC-91002, PC-091002, rotating saddle and repulsive quadratic. The only direct hit for the number was the proposal. The additional text matches [#5553](https://github.com/OpenRSI-Foundation/physics-commons/issues/5553) and [#2862](https://github.com/OpenRSI-Foundation/physics-commons/issues/2862) concern a different flow problem and a Bose gas, respectively. I checked both comments on the proposal.

The literature search included zero-mean forcing, rotating saddles, periodic Sobolev and Wirtinger inequalities, and sharp product variance bounds involving a magnetic derivative. Abstract-level checks of [Carey et al.](https://arxiv.org/abs/2504.04095), [Kirillov](https://arxiv.org/abs/1012.0892), [Sund and Schell](https://arxiv.org/abs/2406.13467) and [Paraguassú et al.](https://arxiv.org/abs/2605.00724) covered rotating traps, alternative waveforms in cooling and optical traps. I did not find a solution of this mean-square problem in these checks. This search does not establish priority. See also the independent comparison in the review.

## Technical development

Two auxiliary studies considered a geometric vector representation and a decomposition into signed squares. The former led to special cases with zero vector mean or constant length. The latter left positivity of residual matrices to be established. Neither is needed for the final proof.

The direct argument uses the standard deviations of the two distributions of squared Fourier coefficients. The difference of two independent indices provides a second moment with integer weights. The remaining fourth-order terms can be bounded either along a fixed index shift or along a fixed separation. The naive count at separation one costs two units with only one available. Grouping even and odd sums reduces the cost there but adds a term at every even separation. At separation two the full count would then exceed the available four. Grouping two chains modulo four moves this last excess to separations divisible by four, where the quadratic budget suffices. The strict loss for a nonzero sequence and its translate limits the equality cases to very short supports.

The first complete draft was saved at 20:15 UTC, the check program and its output at 20:16 UTC. Review prompted a common notation for the shift counts and a direct rotating solution. The trace contains an earlier geometric approach, search queries, the first draft and the finite calculation. The unproved geometric estimate in that excerpt plays no part in the submitted proof.

## Reproduction

Run `python -B check.py` with assertions enabled. The recorded run used Python 3.14.11. The integer checks compare (2)–(5) on all 58,564 ordered pairs of nonzero five-entry vectors with entries 0, 1 or 2. The program also checks 400 larger cases with random seed 91002 and rational shifts and costs, plus the two orders of equality modes at four prescribed shifts. The nonnegative arrays are unnormalized. The program carries the squared masses in the terms where required. The analytical argument proves the estimates for arbitrary infinite Fourier supports. Finite tests alone cannot certify this step or the Floquet reduction.
