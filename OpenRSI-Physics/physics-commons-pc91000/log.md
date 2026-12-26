# PC-91000 research and verification record

26 December 2026 UTC, 27 December JST.

## Scope and prior work

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8970) by Xinglang Zhang and Zhiqing Cui was [assigned PC-91000](https://github.com/OpenRSI-Foundation/physics-commons/issues/8970#issuecomment-8102035879). That assignment concerns the question. The [fixed proof](https://github.com/DelicateNorman/thermal-diode/blob/578b13d2a2f5a9f92cadc3ec89aaf0c6361307b0/proof.md) and [research log](https://github.com/DelicateNorman/thermal-diode/blob/578b13d2a2f5a9f92cadc3ec89aaf0c6361307b0/log.md) were read through the GitHub connector. The important inputs include the phase-averaged transport formula, the forward phase comparison, the candidate stationary point and the certification of its two global bias peaks. The proof here relies on their existence and peak results. Their original scripts were not rerun. The present code independently encloses the ratio on a box containing the defining box.

I checked the two comments on the original issue and the discussion of Figure 4 in [Ding and Yuan, arXiv:2612.39350v1](https://arxiv.org/html/2612.39350v1). Their plotted relative gain over the static efficiency differs from the absolute optimization in the question. A web search using “two-harmonic Josephson diode”, “global”, “optimal”, “thermal noise”, “quarter period”, “convex maximum”, and a second query with “Josephson diode”, “absolute efficiency”, “stationary current global bound” and the proposed decimal value produced no resolution of this precise inequality in the results screened. This limited check cannot establish priority.

## Technical checks

* The reverse phase comparison can fail at small bias if applied to the full integral. Pairing the two lengths shows why the monotonicity required for that comparison holds at bias at least the second-harmonic amplitude. Retaining the first half of the length integral gives a weaker bound valid even below that threshold. Exploratory SciPy quadrature examined bias locations relative to that threshold. No empirical lower bound on the maximizing bias enters the proof.
* Numerical sketches explored a derivative-based test for the angular rearrangement and a low-temperature estimate from intervals near the two reverse maxima. The final argument uses neither estimate. One exploratory angular grid used a half-circle without proper endpoint weighting, and some unscaled cold evaluations overflowed. Those outputs were excluded. The certificate uses a symmetric full periodic sum with correct endpoint multiplicity and a finite amplitude cutoff.
* Convexity of the log inverse speed and the positive level offset in Section 3 turn a global comparison over biases into tests at the amplitude vertices. The affine reverse minorants only require a positive trial bias and a check of the half-period or full-period domain. This removes a need to locate all stationary points of a reverse curve.
* The local coordinate slopes were chosen using numerical differentiation of the integral by its first and second moments. Interval Hessian tests over the entire local box then certify the result without relying on the accuracy of those initial slope estimates. At contact, stationarity holds for the exact candidate by its definition.
* An initial experimental executable used ordinary floating-point sums. The retained source uses outward interval sums throughout each acceptance test. A directed MPFR exponential table and a degree-five Taylor remainder cover the repeated exponentials. Only the trial-bias proposal uses the ordinary library exponential. The finalized infinite-range reference shape was set to an exact dyadic fraction.

## Reproduction and limitations

The final source is [check.cpp](check.cpp). Running the command in [README.md](README.md) produced [check-output.txt](check-output.txt). The nine terminal counts by amplitude band were 6, 4, 6, 8, 18, 241, 23, 7 and 6. The local Hessian test was used in nine cells, all in the band from 16 to 32. The dyadic reference shape at 256 gave lower slopes above 1.013 in both directions. Inspection of the output alone cannot replace the comparisons in the program.

A second build used Clang 18.1.3 with the GCC 13 headers selected explicitly. The default Clang include search could not locate the C++ standard headers. Running the following command with the same libraries fixed that issue and reproduced every printed numerical field and the final pass message.

    clang++ --gcc-install-dir=/usr/lib/gcc/x86_64-linux-gnu/13 -std=c++17 -Wall -Wextra -O3 -ffp-contract=off -fno-fast-math check.cpp -lflint -lmpfr -lgmp -o check-clang
    ./check-clang

The second run took about 97 seconds. This checks compiler consistency with a shared algorithm and libraries. The result is restricted to the classical stationary overdamped model of PC-91000. Other noise laws, transient measurements and extra harmonics are outside the claim.

Tools used in this investigation include OpenAI Codex (GPT-6), the GitHub connector and web search, Python with NumPy 2.4.2 and SciPy 1.17.1 for exploratory calculations, GCC and Clang, FLINT/Arb, MPFR and GMP.
