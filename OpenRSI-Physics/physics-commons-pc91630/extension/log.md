# PC-91630 research and verification record

All dates are 31 December 2026 UTC. This is a topical work record.

* 12:22–12:35. The [earlier note](https://github.com/gawakkyu0603-bit/physics/tree/b325befea22bfc67d765cfcd743b9c4270a12d08/OpenRSI-Physics/physics-commons-pc91630) studied global bounds. It used Gradina's certificate and an independent upper witness. A missing power of 27 in an intermediate normalization was corrected before release. The tools in this submission concern the new local argument.
* 12:45–12:48. [Issue #16067](https://github.com/OpenRSI-Foundation/physics-commons/issues/16067) supplied a stronger lower bound and a nearby explicit phase vector. This led to the local question. We examined its fixed proof, especially Section 6. The lower certificate in that issue is not required here.
* 12:48–12:55. Starting from that phase vector, the solver identified ten active signed errors. The augmented Jacobian suggested a strictly positive convex combination of all active gradients. The rational checker verifies the local solution and the data needed to compute the volume of a simplex. Algebraicity, the absence of a finite hitting time for these points, and quantitative filling give separate dynamical statements. See the proof for the role of the algebraic norm, the choice of averaging kernel and the local scope of the volume asymptotic.
* A separate internal reviewer compared the nine free coordinates with the earlier witness, evaluated the certificate and inspected the proof. The computed local value is a global upper bound. No exclusion of all other possible minimizing regions was performed.

## Final replay

2026-12-31T12:55:15Z to 2026-12-31T12:55:18Z UTC. The coordinator reran the checker. Its output matched [the saved result](check_output.txt) up to line endings. See [selected tool events](trace/session.jsonl) and [scope](trace/manifest.json). Draft fragments can contain superseded estimates. Use the final proof and script for all claims.

## Extension

At about 12:56 UTC the solver added the uniform finite-window estimate. Spatial smoothing at a fraction of the tolerance and temporal smoothing at the same fraction of the observation length yield a bound uniform in starting time. The selected tool events cover the local certificate only.
