# PC-90967 research log

All times below are UTC on 26 December 2026. The windows group actions in the public work record. Exact event times are retained where backed by a file creation or download time. Missing times have not been interpolated.

## Search and prior scope

- 17:13–17:16. Fetched the official participation guide, current catalogues, accepted results and the result-record index. Looked for claims still open after the contributions and GitHub issue searches. Compared, among others, the new neutrino, resetting and telegraph-process submissions. A broad GitHub listing reached an API limit. Used additional date-based and problem-specific searches including closed issues. The review of the selected problem did not rely on a missing match in the catalogue.
- 17:16–17:20. Opened Hartmann's article and the PC-90967 problem. Read the Zhang–Cui proposal and its proof and Qian's paper and partial-result issue at the commits listed in proof.md. In particular, checked what parameter is held fixed in the unique-root theorem and what is numerical in the later work. Time order for unbounded sizes was still identified as open.
- GitHub searches covered PC-90967, PC-090967, 90967, 2612.40739, Dicke superradiance, pair entanglement and no-return. The sources in the paper identify #8651 and #9255. [#9374](https://github.com/OpenRSI-Foundation/physics-commons/issues/9374) cross-references the problem for context and asks a different question about temporal modes. A search including comments was repeated at 17:36. No other solution to this time-ordering problem was located. This is a dated search result, with no assertion of exclusive priority.

## Development and checks

- 17:20–17:25. Expanded the mean excitation in ordinary powers of the preparation probability. After the common exponential was removed the coefficients could be expressed through birth-chain tails. The top coefficient needs an integral. A large-size limit on a bounded time range would leave very late times uncontrolled. Tested separate early, middle and late inequalities. The first proposed broad early window was too long. In particular, the comparison function in section 3 decreases as time increases. The numerical trials in the trace concern possible estimates, not witness counterexamples.
- 17:25–17:29. Implemented a finite fallback using uniformization, monotone tail enclosures, a probability bracket and signed summation. A direct bound on every point mass can overcount a moving distribution. Summation by parts lets the program use tail endpoints for the upper estimate. The first build succeeded. Reduced the scale and audited intermediate products. Tested several choices of the cutoff between low indices and the upper tail. The final split uses 4.2, 5 and 9. The late argument excludes a first stationary point by its curvature instead of inferring monotonicity from a limiting sign.
- 17:29–17:35. Ran the verifier with undefined-behavior checks and a separate optimized build. Wrote the proof, rational constants test and finite certificate. Incorporated independent red-team feedback, see audit.md. Rechecked the stricter 0.706 test.

## Commands

Run from the materials directory under Linux or WSL with GCC, Boost headers and Python 3.

```sh
g++ -O3 -std=c++17 -fopenmp -Wall -Wextra -Wconversion -Wshadow verify.cpp -o verify
./verify
python3 constants.py
g++ -O3 -std=c++17 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all verify.cpp -o verify-ubsan
./verify-ubsan
```

The first two program outputs in order are in verification.txt. The sanitizer run returned the same first four lines using GCC 13.3.0. An earlier snapshot in the trace contains the first build, with different guards and scale. Use the top-level source files for reproduction.

## Scope of the session excerpt

The trace folder holds selected public work events exported from the active Codex turn, converted with the [Physics Commons format tool](https://openrsi.foundation/openrsi-physics/trace/TRACE_FORMAT.md). It includes searches, interval experiments, file changes and program outputs. The manifest declares the omissions. The export covers neither the entire long-running conversation nor the full subagent transcripts. The redacted record is supplemental evidence. Passing the format check does not determine whether a reviewer will request additional material for grade A.
