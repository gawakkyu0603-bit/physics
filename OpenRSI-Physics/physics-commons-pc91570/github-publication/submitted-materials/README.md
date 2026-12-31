# Photon symmetry testing with one-sided error

Yohtaro Soga · Independent researcher

A partial result for [Physics Commons proposal #15732](https://github.com/OpenRSI-Foundation/physics-commons/issues/15732), PC-91570.

- [Theorem 1](proof.md) proves the improved unrestricted upper bound $\beta_N\le1/N$ for every odd prime. It applies to every integer $N\ge3$ except six. Apply the full Fourier transform with probability $1/N$ and a pair of nearly equal Fourier blocks otherwise, always with a fresh uniform input relabeling. For even sizes the block parities are also randomized. At five ports the construction achieves $1/5$.
- [Theorem 2](lower.md) gives a necessary vanishing-matching condition for any counterexample. A complete matching for all relevant two-photon completion matrices gives $\beta\ge(N-2)/(N(N-1)-1+(N-1)^2)$ for that family of tests. For flat networks satisfying the same condition the denominator improves to $N(N-1)-1$. We supply an arithmetic sufficient condition allowing nonflat networks.
- The exact optimum for mixtures of abelian-subgroup invariant projectors is $1/N$ for all $N\ge3$ except $N=6$, where [a separate calculation](lower.md) gives $1/5$ using two three-port blocks. This finite exception is outside the prime-number question. For $N=2$ the optimum is zero.

The main question asks for a lower bound of order $1/N$ for **all** one-sided optical tests, or a construction of smaller order. Neither conclusion follows here. A network can have ideal zeros beyond those enforced by a chosen abelian symmetry. The upper construction improves the published $1/(N-2)$ benchmark for odd primes.

## Verification

Run `python check.py` with Python 3.9 or newer and no external packages. [Recorded output](check_output.txt) gives exact rational worst-case acceptance for 17,882 nonsymmetric shapes across $4\le N\le83$ by a direct word-count calculation using the cycle types of both blocks. The column “tail mixed” gives the largest mixture fraction over shapes with at least three boxes below the first row, or zero if none exist. The final six lines give the six-port orbit checks and a rational constant from the [explicit estimates for all $N\ge84$](bounds.md). No numerical extrapolation is used. See the [work record](log.md).

## Sources and scope

- [Zhang and Cui, fixed proof](https://github.com/DelicateNorman/one-sided-photon-symmetry/blob/de01a73a243ed8b0b9c080d7245b10c290588418/proof.md), sections 1–7, including the tag amplitudes, support identity, sector extraction, full Fourier test and five-port mixture. We also checked the [audit](https://github.com/DelicateNorman/one-sided-photon-symmetry/blob/de01a73a243ed8b0b9c080d7245b10c290588418/audit.md).
- [Robbio et al.](https://arxiv.org/abs/2609.37620), Protocols 1 and 2 and equation (24). The cyclic projector is implemented by Fourier counting. The direct symmetric-weight estimator has a signed score. The test here uses only binary acceptance.
- [Stanisic and Turner](https://arxiv.org/abs/1806.01236), singly and completely distinguishable comparisons, and [Sanz et al.](https://arxiv.org/abs/2601.10289), equations (16)–(18) for prime-size partition inputs. These are background, with different input promises.
- [Mason, Representation Theory Notes, Theorem 4.20.1](https://www.maths.dur.ac.uk/users/jamie.j.mason/RepresentationTheoryNotes-michaelmas/Ch4.S20.html), symmetric-group branching.

The scope comparison is with the specified fixed proof and the sources checked. No comprehensive priority claim is made.


## Review and record

OpenAI Codex assisted the analysis, implementation and writing. A separate agent conducted an [internal review](audit.md). The reviewer also contributed to the extension to even sizes and the explicit estimates, and supplied an [independent character check](audit_photon.py). The [original tool excerpts](trajectory/session.jsonl) and [manifest](trajectory/manifest.json) accompany the [work log](log.md). The record is incomplete. See the current proof files for final statements.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
