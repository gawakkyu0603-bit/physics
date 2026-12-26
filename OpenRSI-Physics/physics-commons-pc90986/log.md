# PC-090986 research and verification record

All times below are JST on 27 December 2026. This is an analytical partial result with finite consistency checks. No submission or external communication was made.

## 03:53–03:55. Scope and sources

Read the PC-090986 entry in the founding problem list, the local copy of Xinglang Zhang and Zhiqing Cui's supporting note *Can a string with bounded data keep moving forever?* linked to [issue 8862](https://github.com/OpenRSI-Foundation/physics-commons/issues/8862), and the preceding conditional lattice reduction. The supporting note supplied the characteristic comparison, the reflection loss, the pursuit argument, and the method of testing characteristic strips against opposite tents. These are prior results. The separate question of a uniform linear bound for the integer lattice remained open in the reduction.

Direct web opens of the issue and [Haraux's paper](https://arxiv.org/abs/2612.22629) failed. A later search at 04:06 for “A sharp lower bound for the stopping time” Haraux 2612.22629 dry friction returned the indexed arXiv abstract confirming the necessary boundedness and lower bound. The precise problem statement and the proof details for the supporting note were checked locally. No exhaustive priority search or claim of priority is intended.

## 03:55–04:02. Integer lattice tests

Explored the alternating pair map \((a,b)\mapsto(b+s,a-s)\), \(s=\operatorname{sgn}(a-b)\), for integers \(X_i\equiv i\bmod2\). Tested small examples with alternating high and low levels, a high isolated value, and a jump separating two plateaus. The cone envelopes and the single left-to-right sweep exposed persistent short violations. The observables did not give a uniform linear bound. A search for “numbers game” reflection shifted interval chip firing bounded sorted alternating nonlinear path root system and “smoothing” parallel adjacent integer pairs swap and transfer balancing compare circular lattice finite friction returned related but distinct update rules. No result from that search was used.

An exact auxiliary representation is included in the checks. For any integer profile \(q\) of the same parity with adjacent differences \(\pm1\), place \((X_i-q_i)/2\) on a label at \(i\). At each matching, direct each bond from the site of lower \(q\) toward that of higher \(q\). Transfer one unit from the donor label to the recipient label exactly when the donor has the larger residual, then exchange the labels unconditionally. Substitution into the pair formula verifies the rule. The directed transfers alone do not imply fast convergence, since differences of one can exchange without squared-norm loss.

## 04:02–04:07. Analytical result and checks

The new conclusion in [solution.md](solution.md) allows the direction of the one-sided derivative bound to vary across finitely many arcs with the stated jump condition. A late violation forces comparison signs on an earlier interval of length bounded from below by the arc scale. Uniform control off finitely many large initial atoms supplies a positive strip width. A mirrored Cantor staircase illustrates simultaneous positive and negative singular continuous variation with touching supports. A direct proof of the earlier density estimate uses differentiability at a single point of the terminal slice and the two subintervals on either side of a reflection label.

Run `python -B check.py` from this directory, with Python's standard library only. The reference output [check-output.txt](check-output.txt) was produced using Python 3.14.11, no randomness, and verified by a second execution. One attempt at output capture via a PowerShell pipe was unavailable, so the reference text was captured in Python. Rational integration checked the tent constants and both orientations for each sign. Four finite Cantor approximations checked mean, reflection symmetry, variation and steepness. A further 2,184 cases of sizes 2, 4 and 6 checked the auxiliary label representation through a full period of \(2n\) rounds and counted the directed meetings. These checks do not certify the BV argument or establish convergence of the integer lattice in linear time.

The general bounded-data question, the uniform lattice bound and the case of unrestricted sign changes on arbitrarily short arcs are unresolved by this result.
