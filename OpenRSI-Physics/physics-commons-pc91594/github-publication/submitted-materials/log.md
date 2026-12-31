# Work record for the PC-91594 extension

Partial record, 31 December 2026 UTC. These are local research materials. The uniqueness question remains open in this work.

* 11:45–11:46. Read [issue 15995](https://github.com/OpenRSI-Foundation/physics-commons/issues/15995) and [the linked fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/d08661c10cdf29fbd98394c285eafb868174854a/pc91594/proof.md). Compared the statement, grid lemma, phase restrictions and area result against the earlier draft. [prior.md](prior.md) records the overlap. The earlier quarter bound is excluded from the claimed contribution.
* 11:46–11:50. Derived the latitude penalty from separate convergence of the flux and sky components on slack sets. Tested low harmonics for an amplitude upper bound and explored the parameter dependence numerically. These exploratory calculations are not inputs to the proof.
* 11:50–11:52. Implemented the certificate in [check.py](check.py). A first exploratory sign convention overlooked the antipodal longitude shift by $\pi$. The lower test was corrected to $\alpha=-\sigma k/100$. The earlier estimate near eight percent was withdrawn. The corrected calculation failed the previous stricter threshold. The final test choices and threshold certified a fraction below $0.123171$.
* 11:52–11:55. Saved [the proof](proof.md), [the comparison](prior.md) and [the output](check_output.txt). The final calculation used python-flint 0.9.0 at 112 bits. Run `python -I -B check.py` with the package installed. It gave an amplitude upper sum below $0.01945$, 57 successful leaves of maximum depth 11 and a uniform lower endpoint greater than $0.01060$.

## Final check

31 December 2026 UTC. The [independent internal review](audit.md) covers the proof in this folder. A further run of the final verification script reproduced the expected output. The [time-stamped tools](trace/session.jsonl) include selected original research and review activity and the final replay. Superseded calculations are retained as historical evidence. Only the attached final proof and program state the current claims.
