# PC-90988 research and verification record

## Scope and credit

Work date 2026-12-27 JST. The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8880) and [pinned research note](https://github.com/DelicateNorman/reciprocal-hysteron-rings/blob/53fa522efdf3fe9889990e1a6f67d3a1b1ffbd36/proof.pdf) by Xinglang Zhang and Zhiqing Cui supply the problem, the signed paths, winding denominator divisibility and all example parameters. I read the full extracted text of the 11-page note. The [paper source](https://github.com/DelicateNorman/reciprocal-hysteron-rings/blob/53fa522efdf3fe9889990e1a6f67d3a1b1ffbd36/proof.tex) is available for comparison.

GitHub issue searches within OpenRSI-Foundation/physics-commons for "PC-90988" in title/body and "hysteron" in titles returned no corresponding solution at the time checked. The latter query found the proposal. Web searches used "PC-90988 hysteron", "Long magnetic periods reciprocal hysterons Zhang Cui", and "reciprocal antiferromagnetic hysteron ring period limit bound subharmonics arxiv". The [Deutsch and Narayan abstract](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.91.200601) concerns a different spin-glass model. I found no matching sharp bound in the visible results. Search coverage and index freshness are limited.

## Derivation and challenge

I restricted predecessor choice to retain an existing discrepancy whenever possible. This makes every jump an actual creation event. For a one-cycle comparison I counted half-sweep changes between consecutive first visits. Two changes require that the first trajectory did not fire at the earlier visit. This gave the telescoping speed bound. The first version did not exclude a winding numerator above one, so speed alone was insufficient.

To control the numerator I used an inverse shift modulo the winding denominator, as in the note, and counted passages through fixed columns of the lifted line using running maxima. Two passages in one half would require a decrease in the shared trajectory. Equality at two per cycle would impose incompatible event orders on the two copies of the odd ring. These arguments are the proposed analytic improvement.

I also investigated a long alternating section connected by a short inhomogeneous section. A bounded random exploration and a hand-tuned five-site interface did not produce a verified matching family. In particular the interface could reset the driver before the first neighbor had switched. No inference about the optimal lower bound is made from these unsuccessful trials.

## Reproduction and limits

Run `python -X utf8 check.py` with assertions enabled in the directory containing the script. I used CPython 3.14 on Windows, standard library only. The output is recorded in `check-output.txt`. The check independently implements the published integer prescription and common event schedule. Each firing is cross-checked against the current minimum. For eight odd rings it checks the saturated count waveform, repeated trajectory, one-cycle signed path, winding velocity, and the first-passage inequalities on a full path period. During development I removed an unnecessary assertion that the detailed first sweep had to differ from its periodic counterpart, which failed for the smallest ring. The required recurrence and count tests passed.

The finite examples all have winding numerator one. They illustrate the proof and do not test a hypothetical numerator-two orbit. No formal proof assistant verification or independent external review is claimed. The exact limsup remains open in this work.
