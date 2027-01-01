# PC-91549 — strict convexity of every Brownian first-passage quantile under Poisson resetting

[PC-91549 · Compact interval certificate · 1 January 2027](certificate-20270101/README.md)

[aiXiv](https://aixiv.science/abs/aixiv.270101.000020) · [aixiv.270101.000020v1.0](https://aixiv.science/abs/aixiv.270101.000020v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20270101/PC-91549.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher

## Statement and answer

**Yes.** In [Physics Commons PC-91549](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91549), a Brownian searcher starts at one, accumulates variance $2t$ in elapsed time $t$, and returns instantly to one at the times of an independent Poisson process of rate $r$. Write $T_r$ for its first hit of zero, $Q_r(t)=\Pr(T_r>t)$ and $t_r(v)$ for the solution of $Q_r(t)=1-v$.

**Theorem.** For every $0<v<1$ and $r\ge0$ we have $d^2t_r(v)/dr^2>0$, with right derivatives at the endpoint. Consequently, for every finite $1\le k\le N$, the mean of the $k$th smallest of $N$ independent copies of $T_r$ is strictly convex in their common rate. Infinite endpoint values at zero are allowed. Each quantile and each rank mean has a unique minimizing rate.

This is a computer-assisted proof with explicit analytic error bounds. The problem is listed for expert review. The programs here check finite inequalities in the proof.

## Proof and coverage

The renewal equation and the no-reset contribution give local smoothness in rate and time and a strictly positive hitting density at every positive time, as detailed in sections 2–3 of the pinned manuscript below. Thus every finite pair $(r,t)$ with $r\ge0,t>0$ corresponds to a quantile $v=1-Q_r(t)$, and implicit differentiation applies. It suffices to prove the curvature sign at every such pair. Use three overlapping regions.

1. **Short times.** [The analytic proof](short.md) controls the first term of the hitting CDF and the full series remainder when $t\le1/100$ and $rt^2\le4$. The complementary short-time case is treated by separating the pole in section 4 there. This proof also covers all $r\ge40000$, and more generally all $y\ge20$ with $yt\ge1.9$ in the pole coordinate $r=F(y)=y^2/(1-e^{-y})$.
2. **Long times.** [The long-time interval proof](large.md) covers $t\ge4$ and also the region $4\le y\le20$, $y^2t\ge y+20$. The small-rate branch uses a regular kernel after subtracting a term that accounts for the transition near $y\sqrt{t}=1$. The large-rate branch bounds the derivatives of the relative cut term.
3. **Intermediate times.** [The compact interval proof](compact.md) covers $1/100\le t\le4$. It bounds a two-variable Taylor determinant on a finite mesh, with a Cauchy estimate accounting for both discarded Taylor degrees and discarded terms of the hitting CDF. Section 1 there proves that all rates beyond the finite mesh are already covered by the preceding pole estimates.

Together these prove strict quantile curvature. For rank means integrate each strict quantile chord against the positive density $N!v^{k-1}(1-v)^{N-k}/((k-1)!(N-k)!)$ of the corresponding uniform order statistic. This gives strict convexity, including any chord from zero with finite endpoint mean. When that mean is infinite the strict comparison is automatic because all positive-rate means are finite. Existence of minimizers follows by lower semicontinuity at zero and divergence at infinity as in section 9 of the pinned source. Strict convexity gives uniqueness.

[An additional analytic argument](long.md) proves uniform eventual curvature and full-half-line convexity of sufficiently extreme ranks without the two interval programs. This argument is independent of the finite certificate for the remaining region.

## Reproduction

Use Python 3.10 or newer with python-flint 0.9.0. In this directory run

```text
python -m pip install python-flint==0.9.0
python check_short.py
python tail.py
python large.py
python sweep.py 4
```

The integer after the final command sets the number of worker processes. A single worker checks exactly the same inequalities. The Taylor routines are in [middle.py](middle.py), imported by [sweep.py](sweep.py). A successful run requires all four commands to exit normally. No network access is needed after installing the package.

[Recorded output](verification.txt) includes the exact scalar checks, three tail boxes and 273 bounded kernel boxes, then 7,419 small-$x$, 1,433 large-$x$ and 29 pole boxes. The compact program reports 140 time strips, 13,199 initial rectangles, 93,260 accepted rate subintervals and 73,680 retained CDF terms summed across rectangles. Recursive time splits inside each rate subinterval are checked directly. Timings can vary. See [the work log](log.md).

## Prior work and source scope

The main source is the proposers' [pinned proof by Zhang and Cui](https://github.com/DelicateNorman/resetting-quantile-curvature/blob/fd4d6b6c8a69bf05a60193b502c6aa73dc953f40/proof.md), sections 2–6 and 11, read together with the CDF expansion in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15653). Their large-rate result holds for a fixed quantile or compact subinterval of quantiles. Their low-quantile expansion holds for bounded rates. Here the short-time and high-rate conclusions allow both parameters to approach their endpoints simultaneously. The uniform long-time and extreme-rank conclusions also concern curvature. The ordering of optima and equivalence of the original formulations belong to the proposers.

Background records consulted at abstract or bibliographic level include [Evans and Majumdar](https://arxiv.org/abs/1102.2704) on Brownian resetting, [Belan](https://arxiv.org/abs/1906.05619) on quantile response, [Biroli, Majumdar and Schehr](https://arxiv.org/abs/2303.18012) on first arrivals, and [Vatash et al.](https://arxiv.org/abs/2609.23542) on rank-dependent resetting. The mathematical inputs from preceding work used here are specified in the linked proofs. No priority claim beyond the stated comparison is intended.


## Review and records

OpenAI Codex assisted the research, writing and verification. Separate agents reviewed the [first short-time proof](audit-short.md), the [intermediate-time certificate](audit-compact.md) and the [large-time and high-rate estimates](audit-large.md). The first report describes a partial result before the other two regions were covered. These are internal technical reviews. The finite computation assumes valid enclosures from the underlying ball arithmetic.

A [selection of timestamped tool inputs and outputs](trajectory/session.jsonl) records mathematical drafts, implementation and changes to the bounds. See [scope](trajectory/manifest.json) and [work log](log.md). Use the final proofs and scripts above for reproduction.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
