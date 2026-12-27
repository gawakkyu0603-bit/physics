# PC-91129 research log

Selected UTC milestones on 2026-12-27. This record covers the first two layers in Part I of solution.md and the checks in `check.py`.

## Sources and scope

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9965) is by Xinglang Zhang and Zhiqing Cui. At inspection the public comments were the [acknowledgment](https://github.com/OpenRSI-Foundation/physics-commons/issues/9965#issuecomment-8106279079) and [acceptance as a problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/9965#issuecomment-8115271742). The [fixed paper source](https://github.com/DelicateNorman/hopper-arches/blob/5c4e9778f5fb1210fdbd5d240e87065a9a89f9c7/proof.md) has Git blob ID `09d45d0ee0d99c85dcbf83d320db7da1d5e1bba1`. Its stability criterion, envelope, slope estimate, original apex counts, seven-disk example and single-chain example are prior work. It gives the lower bound $3m/4-O(1)$ on the off-chain count.

Physics Commons searches used the PC number, the terms clog and hopper, and strict minimum with disks. They located the proposal and no matching solution at the time checked. The literature search included frictionless hard disks, wide apertures, collective jamming, sparse bridges and Böröczky packings. The cited literature addresses related physical or geometric questions. The scope check included the public records for [arch shape experiments](https://arxiv.org/abs/1005.5246), [soft particles](https://arxiv.org/abs/1512.02500), [tilted hoppers](https://arxiv.org/abs/1206.7052), [stochastic hopper dynamics](https://arxiv.org/abs/2312.01194), [a three-dimensional obstacle geometry](https://arxiv.org/abs/2411.11264), and the related [sparse hard-disk packing literature](https://link.springer.com/article/10.1007/s10955-022-02908-4). No universal bound or unbounded family for the specified strict gravity test was identified. This was a targeted scope search, not a priority certification.

## Work and limitations

- 07:59–08:02. Checked the issue, comments, fixed note and related work. Examined constructions with repeated translated rows, triangles, and rigid strips attached near the walls. Adding disks with only two pre-existing contacts cannot by itself remove a rank deficiency. The required strict curvature also prevents adjacent equilateral apices from touching.
- 08:03–08:05. Replaced the set of occupied apices by the entire first layer. Used the narrow band of available heights, angular transport across paths of rhombi, and the sum of lower-contact spans to derive $7m/6-O(1)$.
- 08:06–08:08. Wrote the rank argument, local angular and contact estimates and the straight-motion proof that any local minimum in this wedge is strict.
- 08:09–08:11. Added a second layer of disks supported on consecutive first-layer pairs. Charging simultaneous contacts to neighboring slots gives $11m/9-O(1)$. Wrote exact rational checks of separation margins and count combinations.
- 08:12–08:14. Independent review identified an additional obstruction to consecutive span-four pairs. Incorporating that observation into §6 gives $5m/4-O(1)$ and the stated coefficient $\operatorname{arsinh}(4/9)$. Clarified that an intervening second-layer disk itself is excluded from the proposed common neighbor in §4.
- 08:12–08:17. Exploratory finite searches considered reflection-symmetric candidates under a temporary lower level in constrained optimization, sequential two-contact additions to wall-supported triangular arms, and deformations of a central edge. None produced a verified example exceeding the supplied seven-disk width. These exploratory runs have no role in the proof and exclude no family of solutions.
- 08:17. Fixed the §5 wording to identify its coefficient as preliminary. The two-layer proof stops at §6. Further rank refinements are treated separately.

## Verification

Run `python check.py` with Python 3 in this folder, with assertions enabled. The program uses the standard library. It checks rational margins for the narrow bands and the two-circle exclusions, the four possible charges per adjacent pair and the coefficient identities behind the two width bounds. It also tests the count of separating blocks for all words through length nine. The unrestricted proof of that count is in §6. The signed combinations returned were $(-11,9,9,9,0,0)$ and $(-10,8,8,-1)$, with upper fractions $9/20$ and $4/9$ for the asymptotic lower edge count per disk.

The result restricts the population at any large opening. It cannot decide whether the opening itself is bounded. No numerical simulation or search result is assumed in the argument.

## Additional rank estimates

In the subsequent independent checks on 27 December 2026, a third rank test using planarity gave the lower coefficient 4/3. Restricting triangular faces in the outer graph increased this to 136/101. The bounds in the original two-layer record above are intermediate values. See Parts II and III of solution.md and the independent audit in audit.md. The final check in check.py verifies the coefficients of the five inequalities and the resulting width factor 101/237.
