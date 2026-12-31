# Reproduction guide for PC-91571

The results address [issue 15733](https://github.com/OpenRSI-Foundation/physics-commons/issues/15733). All three proofs optimize the same quantity $J_\ell=A_c^{-2}$ and include arbitrary measurable masks, with uniqueness up to reflection and changes on null sets.

* [Asymptotic regimes](proof.md) proves the exact two-interval structure for all sufficiently small and all sufficiently large positive thermal lengths. The cutoffs are unspecified. Its first-order correction concerns the maximum of $J_\ell$.
* [Finite comparison](finite.md) gives a separate global test and verifies the two-edge-strip optimum on two closed intervals centered at 0.2 and 1.
* [Three-switch cases](detached.md) applies the same comparison to three further closed intervals centered at 0.08, 0.10 and 0.12. The illuminated regions there are one edge strip and one interior strip.

The five explicit intervals together with the two asymptotic conclusions leave some positive thermal lengths undecided.

## Notation across the proofs

The strong-diffusion argument in proof.md places the longer strip on the left when ordering endpoint moments. The computation in finite.md places the shorter strip on the left. Reflection makes these choices equivalent. The strong-diffusion quantities $a,c$ are limiting widths in the rescaled coordinate $t/\epsilon$ with $\epsilon=\ell^{-2}$. In finite.md the width variables $a,c$ are actual lengths on the unit arch. In detached.md all three $x_i$ are cut positions measured from the left. The balance weight $f$ in finite.md is $f_\epsilon$ in proof.md. The vector $G$ in finite.md collects weighted modal responses, whereas $G_\epsilon$ in proof.md denotes the differential resolvent.

## Commands and expected output

In the directory containing the scripts, use a Python environment with the dependencies below. The final runs used Python 3.14.11 and the existing local installations of the listed packages.

| Command | Extra packages used | Captured output |
|---|---|---|
| `python -I -B finite.py` | python-flint 0.9.0 | [Two certified bands](finite_output.txt) |
| `python -I -B detached.py` | python-flint 0.9.0 and the adjacent finite.py | [Three certified bands](detached_output.txt) |
| `python -I -B check.py` | Standard library only | [Asymptotic checks](check_output.txt) |
| `python -I -B screen.py` | NumPy 2.4.2 and SciPy 1.17.1 | [Exploratory sweep](screen_output.txt) |

The first two commands use Arb interval enclosures and terminate with an error if a required inequality is unverified. Printed radii may be rounded outward and elapsed times vary. The letter A in their diagnostics denotes the small-loss coefficient in condition (4) of finite.md. The drive is labeled threshold.

The last two commands supply floating-point checks only. In particular the edge trial in check_output.txt is the exactly rebalanced shape of a limiting construction evaluated numerically at finite lengths. Its displayed drive can exceed the true optimum at that length. The screen uses a discrete balance equation and reports a grid-based estimate. Its output may reflect the cuts and vary slightly between environments.

The [asymptotic record](log.md) and [finite computation record](finite-log.md) summarize the scope and limitations of these checks.
