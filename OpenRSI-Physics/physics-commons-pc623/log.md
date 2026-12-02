# Research and verification log

## Derivation and scope

1. The original question allows any smooth bounded nonnegative potential with bounded derivatives and support in one fixed spatial ball. For each static slice, positivity excludes a zero threshold obstruction. The three-dimensional dispersive bound gives an integrable local propagator. We established uniformity on the compact family of slices by perturbation and a finite cover. [Main proof](proof.md)
2. Comparing the time evolution with the frozen potential at the observation time gives a scalar integral inequality. An estimate using only the total change of the drive from its initial profile misses recurrent changes of order one. The final-time comparison uses the change between nearby times and gives a uniform result on arbitrarily long slow intervals. The two future comparison maps are inverses when the condition holds on the whole half-line.
3. A sufficiently high rapid pulse makes the slow-modulus test fail even if it is very short. Comparison with an evolving background and a bound on the duration of the pulses give both an integrated criterion and a two-sided criterion for pointwise decay. An internal adversarial review supplied the midpoint estimate in Eq. (4). [Pulse proof](pulses.md)
4. We compared the hypotheses with previous slow-drive, Floquet, dispersive and time-dependent scattering results. The published slow-drive argument of Fishman and Soffer includes an eventually stationary component and a decaying correction. The present nondecaying quasiperiodic example provides a different test case. No matching theorem was identified in the sources examined. The general problem remains open. [Literature](literature.md)

## Scalar checks

Tested with Python 3.14.7 and SciPy 1.17.1. Run `python check.py` alongside this file. The program compares four independent quadratures with the exact integral of the Lipschitz majorant, checks the crossover in the free unit-ball estimate, verifies the pulse Schur bound as the exact fraction $6/25$, and checks the two-sided factor $0.000339411$ to the displayed precision. It also tests the analytic convolution majorant at six lag values. These finite checks support the calculations. The operator estimates follow from the written proofs. [Code](check.py) · [Captured output](verification.txt)

## Official checker

The Founding Collection labels PC-623 as open with V1 Lean verification. The pinned official package was inspected at revision `d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9`. SHA-256 hashes and byte counts were checked for all 19 files against the local download manifest. The package specifies the two complementary full-problem targets `exists_uniformly_tight_orbit` and `no_uniformly_tight_orbit`. The sufficient temporal conditions proved here do not occur in either target. [Pinned official task](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9/tasks/PC-000623)

The registered `tests/verifier/check.py` was run from a fresh copy against this analytical materials directory. To reproduce it, choose this folder as the current directory and run the command below, replacing the checker path with the local location of the pinned official package.

~~~text
python -I /path/to/PC-000623/tests/verifier/check.py .
~~~

It returns `valid: false`, with no score or milestone, because the required full-problem `Solution.lean` is absent. The check stops at the file-presence test, before starting Lean. On Windows the message uses a backslash path separator. [Complete local output](check_output.txt)
