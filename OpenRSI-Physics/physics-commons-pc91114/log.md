# Work record for PC-91114

27 December 2026, UTC. Times are approximate to the minute. This is a selected technical record of sources, tests, unsuccessful examples and proof milestones. It is not a full session export. No claim of publication priority or formal proof checking is made.

## Source checks

- **05:33–05:34.** Read the statement and acceptance record for [issue 9754](https://github.com/OpenRSI-Foundation/physics-commons/issues/9754). The only two issue comments returned were intake and [acceptance of the problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/9754#issuecomment-8112618351). Retrieved the proposers' [TeX source](https://github.com/DelicateNorman/string-peak-speed/blob/6888452a514317e0879c50b3eb8cac42ff002de3/proof.tex) and [audit](https://github.com/DelicateNorman/string-peak-speed/blob/6888452a514317e0879c50b3eb8cac42ff002de3/audit.md) at commit 6888452a514317e0879c50b3eb8cac42ff002de3. The proof here uses their frame estimates, switch count and chord criterion. Their published problem materials already include the constant 8, the upper family and the half-period restricted obstruction.
- **05:34–05:35.** Web searches covered Nambu–Goto self-intersection and uniform speed, chord geometry, horizontal chord theorems, Albrecht and York, and the proposed peak speed problem. The [Albrecht–York paper](https://doi.org/10.1103/PhysRevD.38.2958) addresses topological constraints on self-intersections. [Copi and Vachaspati](https://doi.org/10.1103/PhysRevD.83.023529) discuss the shapes of stable loops. Consulted bibliographic search results and abstracts for background. The direct arXiv abstract request for 1010.4030v2 was unavailable in this search. Neither paper is needed as a lemma here.
- **05:47.** The repository issue search for PC-91114 or the phrases “nonintersecting cosmic string” and “string-peak-speed” returned only issue 9754. Additional web searches with the problem number, repository title and proposer surnames produced no pertinent competing solution. The searches have limited coverage.

## Proof development and tests

- **05:35–05:36.** The first useful inequality compares the positive vertical integral of order 1/K near a turn with a possible loss of order m squared on intervals of length O(m). For a fixed right endpoint of the first wave, use the global minimum and maximum of its primitive as two tests for the winding of a planar path. A nested choice of second-wave intervals suffices to control the increments. This became Section 4.
- **05:36–05:38.** Tested a possible evasion with the first wave repeated twice and the second having two parallel translated segments at half period. Naively the limiting horizontal roots can shift along such a segment. But the four level intervals of the latter profile split into complementary pairs relative to the first wave's half period. Cancellation of their vertical integrals motivated an interval partition argument.
- **05:38–05:40.** Explored polygonal balanced words and antipodal decompositions with `search.py`. Early versions mishandled the diagonal and the half-period boundary. The retained exploratory graph counts certain reachable midpoint pairs, including the limiting case of an inward chord at the boundary. No inference about arbitrary tangents is based on this graph.
- **05:40–05:41.** An analogous candidate with a threefold traversal also admitted an obstructing subdivision. A general method to choose joint partitions for many excursions was not obtained.
- **05:42–05:44.** A single dominant extremum supplies both horizontal faces by starting and ending at the same phase. For up to four balanced runs this leaves a four-quarter profile as the exception. For that profile, separating the lengths into ordinary half chords and a quarter-length tie gave the paired three-arc tiling in Section 2. The six-passage exclusion then raises the unconditional lower coefficient from 8 to 12.
- **05:44–05:46.** Wrote the analytical proof using the intermediate scale e. Reviewed sign conventions, choice of orientations, the limit with short runs, loss on eroded intervals, the count of six disjoint windows and the two possible angular lifts.
- **05:46–05:47.** Ran both Python scripts with CPython 3.14.11 and no third-party libraries. The rational checker tests all breakpoints in a finite family of primitive tests, both tilings by exact radii, and the two-root classification by linear interpolation. Both programs exited successfully.

```text
python -B -X utf8 check.py
PASS. Primitive tests 1214, paired tilings 92, two-root tests 1122.

python -B -X utf8 search.py
3 0
4 0
5 0
6 0
7 0
8 0
9 0
```

The second output is the half-word size followed by the number of exceptions to the exploratory graph test among balanced sign words beginning with a plus and ending with a minus. It is not part of the proof. The unrestricted square-root lower bound remains unsettled here.

## Follow-up review

- **05:48–05:51.** Considered extensions using level crossings and orientations of longer sequences of switches. No general nesting argument was established. A separate review reported successful reproduction of both scripts and suggested three clarifications.
- **05:52.** Clarified why a short chord cannot cross all four turns in the two-root test, explicitly checked the inclusion of the cited upper-bound family and specified the selected open sides and added segments of the lifted angle argument. No change to the bounds or testing scripts.

## Final integration

On 27 December 2026 another search for both forms of the problem number and the proposal repository name in GitHub issue titles, bodies and comments found only the original question. This is a limited overlap check. The final commands were rerun and the saved output was checked.
