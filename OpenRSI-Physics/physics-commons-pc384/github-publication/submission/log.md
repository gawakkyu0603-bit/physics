# Verification and research notes

The theorem rests on the algebra and functional analysis in the proof. Numerical tests exercise specific parameter values. The examples use a single thermal mode per channel use and a fixed bath occupancy under both hypotheses. The signal budget is a mean number of photons, with no charge for retained memory.

## Reproduce the finite examples

Run the following commands from this directory with Python 3, NumPy and SciPy. The parallel and unequal-prior examples use Python's built-in decimal arithmetic at 52-digit working precision for their scalar root construction. The first script is a double-precision demonstration for its listed examples.

~~~text
python check_endpoint.py
python check_parallel.py
python check_priors.py
~~~

1. The one-use check evaluates the critical budget at four thermal ratios, compares numerical Helstrom eigenvalues and finite-simplex optimization at seven noise/budget pairs, then checks the Schmidt-basis formula and its strict Jensen gain for 48 random nondiagonal pure probes. The simplex comparison includes seven photon indices beyond the predicted largest occupied index.
2. The parallel check compares the shell formula to an eigensolver on individual occupation configurations for six parameter sets. These include one-use validation at thermal ratio $10^{-6}$ and joint two- and three-use inputs.
3. The unequal-prior check compares the weighted Helstrom positive eigenvalue to a direct matrix eigensolver and an independent finite-simplex optimizer. For two of the four examples, the vacuum gives a zero positive trace while the finite-energy optimal probe yields a strictly positive one.

The samples deliberately keep the matrices small enough for direct diagonalization. The symbolic proof handles arbitrary positive budget and thermal noise. [Expected output](verification.txt)

## Priority findings

The ANU thesis of Mark Bradshaw derives the single-use support and weight candidates and asks whether the support must start at vacuum. We use a strictly concave objective at the optimal positive eigenvalue to prove the lower support endpoint and global uniqueness mathematically. The sharp equal-prior thresholds and parallel extension follow separately. [Primary comparisons](literature.md)
