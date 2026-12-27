# PC-91111 calculation and verification record

**27 December 2026, UTC.** This record covers the unrestricted lower bound and the reduction of the remaining upper bound. It contains no claim that the full conjecture is settled.

| Time | Work completed |
|---|---|
| By 06:21 | Read [Issue 9576](https://github.com/OpenRSI-Foundation/physics-commons/issues/9576), its two intake comments and the [pinned note and companion materials](https://github.com/DelicateNorman/contrarian-heat/tree/57d027aa85b6d32ffb8a067435569fbf1ee8a08d). Compared the nine-state calculation, cluster programs and six-site argument. Tested local drift inequalities with free exterior fields on 12 and 16 spins. On 16 spins the weights $3/2,1/2$ gave the pair value numerically. Solved the nine center equations over the rationals and generated an integer table with those boundary values. |
| 06:21–06:22 | Implemented and ran `check.py`. All 65536 states passed a second computation of the inequality using bad-edge counts. The mixed-ring minimum was 55914 in doubled integer units. Counted 52 possible competing displacements with orientations, allowing for overlap of the blocks. |
| 06:22–06:24 | Wrote the generator proof, random priority selection and bounds in terms of the mixed-ring and remaining active-contrarian probabilities. Checked the example of a single contrarian between oppositely aligned rows. It illustrates why an estimate uniform over all stationary laws for a given isolated defect would be too strong. |
| 06:24–06:25 | A separate reviewer reported reproducing the entire table with a physical grid and reversed spin-bit convention. Adopted the reviewer's three-site majority construction for the upper comparison. Added an exact check of both center identities to `check.py` and reran it. The live issue still showed just the acknowledgment and [problem acceptance](https://github.com/OpenRSI-Foundation/physics-commons/issues/9576#issuecomment-8112612535) at 06:25. |

The independent review also supplied the pair-correlation method in Section 5. At 06:27 a replay exposed a missing $C_{1,2}$ term in the equation for $C_{0,2}$ in an earlier draft. The corrected lower bound for the alternative striped start is $11/17$. The final script checks the reflected drift identities, the gain and the elimination on all binary rows of lengths six and seven. All larger sizes give the same seven-site test. This correction concerns only the example in Section 5.

## Prior work examined

The [Zhang and Cui note, Sections 3, 9 and 12–14](https://github.com/DelicateNorman/contrarian-heat/blob/57d027aa85b6d32ffb8a067435569fbf1ee8a08d/proof.md) contains the coefficient $288/209$ under length or time restrictions, stationary energy balance, and an all-size lower bound $p^3(1-p)^3/3267$. Their fixed-background pair value and global balance are inputs here. The moving-boundary inequality and (1) in `proof.md` address unrestricted sizes. The earlier cluster table and cubic coefficient are not used for the proof.

Issue searches in Physics Commons used `PC-91111`, `PC-091111`, `288/209` and `contrarian` in titles, bodies and comments. The other contrarian hit, [Issue 6880](https://github.com/OpenRSI-Foundation/physics-commons/issues/6880), concerns long-range order with random nonreciprocal bonds at positive temperature. Web searches covered diagonal contrarian pairs, steady payoff gain, quenched majority voting, and the Misiak–Miękisz model. [Misiak and Miękisz, Sections II and IV](https://arxiv.org/html/2612.34395v1) give the game and heuristic phase arguments. [Crochik and Tomé](https://doi.org/10.1103/PhysRevE.72.057103) study entropy production under a different majority-vote rule. I found no earlier unrestricted diagonal-pair lower estimate in the results examined. This limited search cannot establish global priority.

## Reproduction

Run `python -B check.py` with NumPy. Tested with Python 3.14.11 and NumPy 2.4.2. The generator uses fixed integer operations and the replay evaluates the final inequalities with ordinary Python integers. The exploratory floating-point calculations are unnecessary for verification.

```text
uniform ring 32 0 0
mixed ring 65504 55914 474966
table min, max, sum -22920000 7324474 -342658830064
sha256 049f1230366a5d0b2da2b6e606a26e6340d3366043beb75ffd3801ce12d080f1
candidate shifts with both extra sites outside 52
both center identities verified in all 9 rows
stripe identities verified at lengths 6 and 7
```
