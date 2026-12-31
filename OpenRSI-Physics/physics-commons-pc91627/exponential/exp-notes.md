# Research record for the exponential upper bound

31 December 2026, UTC. This is a partial record of the additional argument for [PC-91627](https://github.com/OpenRSI-Foundation/physics-commons/issues/15868).

* 12:46. Compared with [submission #16066](https://github.com/OpenRSI-Foundation/physics-commons/issues/16066) and [gitchw's fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/d5ea9c2c3562ea50cbad5199db2ab2ba51c05b67/pc91627/proof.md). That work already proves existence, a constructive multiplicative equivalent, a stretched exponential upper bound and existence of a logarithmic rate. Its §3 stationary predictor estimate is the starting point here. Its §4 identifies the rate but leaves strict positivity open.
* 12:47–12:52. Tested the gate increment for unequal branch inputs. A scalar split at 9/40 gives the sharper one-sided power inequality. Separating the first sample grid from a second conditional prediction gave [the two-scale proof](strength-cuts.md), including the exponent 2/3. The argument uses only the specified diamond gate and independent stationary redraws.
* 12:52–13:00. Introduced weighted exceptions in a conditional tree, with separate treatment of the complement by swapping the order of series and parallel operations. The resulting exponential moment estimate controls deviations unless many exceptional nodes occur. [The iteration proof](iterate.md) uses this estimate with a fixed number of repetitions for each exponent below one.
* 13:00–13:03. Replaced the finite repetition argument by induction on the remaining tree depth. The deterministic gain in the sum of squares after descending a fixed number of levels exceeds the loss from shortening time. This gives [a positive exponential rate](exponential.md) by bounding probabilities for prescribed lists of predictions. The limiting value of the rate is not computed.
* 13:03–13:06. Checked the order of choices and added the numerical constants in §6. In particular the extra descent can always have depth 10000. The minimum admissible prediction lag is chosen sufficiently large after this depth is fixed. The estimates are qualitative at that last choice.

The [finite verifier](check-exponential.py) uses standard Python integer and rational arithmetic. The command `python -I -B check-exponential.py` gave the following output.

```text
Fixed point and gate exponent bounds passed.
Both scalar branches of the one-sided gate inequality passed.
Centered gate, variance, marking and moment estimates passed.
Variable-threshold tail inequalities passed.
Both descendant gains exceed 10 for D = 10000.
The three uniform power margins are positive.
All finite checks passed.
```

The program checks scalar inequalities used by the proof. The claims concerning random trees, induction over all admissible lists and the large-time limit rely on the analytic argument.
