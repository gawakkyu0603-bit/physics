# Technical record for PC-91021

All times are UTC on 2026-12-27.

* 08:42–08:46. Reviewed [the issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/8965), [its review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/8965#issuecomment-8102017506), [the fixed proposal](https://github.com/DelicateNorman/string-damping-band/blob/197e8313c6a1ef9a0762639709bc808eb4655e63/proof.tex), and the [convex cylinder and planar contact results](https://people.brandeis.edu/~kleinboc/Pub/ChalkRogersNew.pdf). Repository issue searches for 91021, PC-91021, 8965 and the phrase shared node found no separate solution. The proposal supplies the string-to-lattice formulation and rules out planar designs at its obstruction example.
* 08:46–08:50. Sampled the real parts of the three eigenvalues at the obstruction design. Two different rescalings of the parabolic comparison domain force a pair of independent vectors. Varying the height functional on a critical lattice reduces the height group to a bounded denominator.
* 08:50–08:53. Developed the resultant enclosure, two forced boxes, primitive basis test and six-coordinate integer subdivision. First pass through all 20 denominators succeeded.
* 08:53–08:55. Checked the cases of active rank one and two in the height argument. Added checks on the vertical enclosures after monotone narrowing and reproduced the subdivision for all denominators. The result applies to the specific counterexample to single-convex-subset tests. No global equality or strict gap follows.

The check output consists of denominator, tested height triples and tree nodes, including internal nodes.

```text
1 1 2943
2 10 34112
3 34 119622
4 79 263403
5 150 469792
6 254 755426
7 396 1112178
8 583 1547401
9 972 2086112
10 1303 2730109
11 1700 3494014
12 2170 4371472
13 2718 5367048
14 3351 6495263
15 4074 7760506
16 4894 9150080
17 5816 10697992
18 7476 12470514
19 8694 14366212
20 10037 16425673
```
