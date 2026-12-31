# PC-91553 — Balanced adsorption at fixed minority count

Yohtaro Soga · Independent researcher

**Partial solution.** For the periodic Dyck copolymer of [proposal 15693](https://github.com/OpenRSI-Foundation/physics-commons/issues/15693), the balanced attractive set uniquely maximizes the critical increment up to translation in the following regimes.

- At most three neutral residues, for **every** period.
- For every fixed upper bound on the smaller of the attractive and neutral counts, **all sufficiently large periods**. The cutoff may depend on that upper bound and is not evaluated here.

The results apply to all residue classes of the period. They leave the unrestricted question open.

## Reading order

1. [Attractive count fixed](proof.md) proves Theorem 1. The curvature of the log Perron root in site positions is a strictly positive sum of pairwise squared differences at equal spacing in the limiting problem. This resolves the ordering of integer roundings.
2. [Neutral count fixed](holes.md) proves Theorem 2 by restricting a centered circulant inverse to the neutral sites. The leading position-dependent energy has a strictly convex distance kernel. The two asymptotic results together give the statement for bounded minority count by taking a maximum over finitely many cutoffs.
3. [Two or three neutral sites at every period](few.md) proves Theorem 3 by a complementary determinant and a sign estimate. For three neutral sites and periods through 14 it invokes the finite certificate in §4 of the [fixed note by Zhang and Cui](https://github.com/DelicateNorman/periodic-dyck-adsorption/blob/671e94659a0cc499d4d8e39bc13a0258c06354e3/proof.md). The two-hole proof works directly at all periods. The same fixed note supplies the original threshold reduction and equal-real-gap inequality.

Run the following in this folder using standard Python 3.9 or later.

```text
python -I check.py
```

The [script](check.py) checks the finite polynomial and logarithm bounds in Theorem 3 by rational arithmetic. See [the output](check_output.txt) and [work log](log.md). The first two theorems are analytic. The [prior finite checker](https://github.com/DelicateNorman/periodic-dyck-adsorption/blob/671e94659a0cc499d4d8e39bc13a0258c06354e3/check.py) is separate from this calculation.

## Background

[Rechnitzer and Janse van Rensburg, author copy](https://personal.math.ubc.ca/~andrewr/pubs/dp_er_penult.pdf), pp. 3 and 18, describe coloring on even vertices and illustrate residue-class generating matrices. [Caravenna, Giacomin and Zambotti](https://arxiv.org/pdf/math/0507178), §2 and equation (2.7), use a Perron eigenvalue in a related periodic renewal setting. The directed kernel and normalization used in our argument are those of Zhang and Cui above.


## Review and record

OpenAI Codex assisted the analysis, implementation and writing. A separate agent conducted an [internal review](audit.md).  The [original tool excerpts](trajectory/session.jsonl) and [manifest](trajectory/manifest.json) accompany the [work log](log.md). The record is incomplete. See the current proof files for final statements.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
