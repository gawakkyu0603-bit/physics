# Reproducing the finite-time optimum for a trap with unavailable positions

`solver.py` evaluates the one-dimensional compact-set calibration for any supplied finite union of closed position intervals and isolated actuator positions, within the numerical input limits below. It needs Python 3.11 or later and its standard library. The cost returned is the minimum expected work divided by the trap stiffness, in squared position units. Multiply by the physical stiffness `k` for the work.

```
python solver.py --intervals '[[0,0],[0.14,0.14],[0.68,0.68],[1,1]]' --duration 1.35
python solver.py --intervals '[[0,0.25],[0.75,1]]' --duration 6.294462292742191
python check.py
```

Use single quotes around the JSON argument in PowerShell or Bash. The outermost positions are the initial and final centers, in increasing order. Reflect the coordinate for a decreasing transfer. Nonzero initial centers are supported. The particle starts in equilibrium at the initial center; the final center is imposed after the last displayed phase. The physical duration is `tau`, and `--duration` takes the dimensionless value `T = mobility × k × tau`. Jumps of the center, including at time zero, do not change the mean particle position.

Enter each isolated point as `[q,q]`. Overlapping or touching closed intervals are merged and may be supplied in any order. For instance `[[0,0.25],[0.75,1]]` makes the open interval `(0.25,0.75)` inaccessible to the actuator; the particle itself can move anywhere on the line. The file can also be imported as `from solver import solve`; supply indexable endpoint pairs containing strings, integers or `Decimal` objects. Floats are rejected at this API boundary. JSON numbers are read directly as decimal values by the command-line interface.

## Calculation

Internally the endpoints are mapped to 0 and 1. For a trial positive multiplier `p` let `r = sqrt(p)`. Where `x+r` is allowed, the actuator translates linearly with constant speed `r`. At a gap `(u,w)` the minimizing control holds `u` and then `w`. The switching mean position is `u − 2p/(sqrt((w−u)^2+4p)+w−u)`. The implementation clips these branches to the actual mean-position range `[0,b(p)]` and merges identical consecutive phases. For a clamp to a constant center `q`, advancing the mean from `x0` to `x1` takes `ln((q−x0)/(q−x1))` and contributes `(x1−x0)((q−x0)+(q−x1))/2` to the running work. On a free branch the corresponding expressions are `(x1−x0)/r` and `(x1−x0)r`. The terminal lag adds `(1−b)^2/2`. Thus there is no time discretization or black-box control optimization; the branch integrals are evaluated analytically. A monotone bisection in `ln(P/p)` matches the requested duration.

The output JSON supplies phase durations via their start and end times, the two endpoint means of every phase, and either the constant center or both endpoint centers with the linear ramp slope. Times use `T` units. Positions, slopes, `p`, and work divided by stiffness are converted back to the user's units (the physical-time ramp speed is the reported slope times `mobility × k`). `slow_floor_over_k` is half the sum of squared unavailable gap lengths. Separate fields give both the excess over that floor and the reduction relative to an instantaneous switch. For exactly two isolated endpoint centers, the algorithm holds the initial center until the final jump, an optimal protocol at any duration.

## Numerical scope

The CLI requires a JSON array of two-element arrays. Quoted strings may encode individual decimal endpoints; a two-character string cannot stand in for a pair. The API accepts lists or tuples of endpoint pairs. Each linear phase uses its recorded `center_from` and `center_to` as the defining interpolation endpoints. They are projected onto that phase's original physical interval, and a contact with its boundary is represented by the original input endpoint exactly. Use interpolation between the reported endpoints to implement a phase; the slope is also reported as a rounded derived quantity. This convention keeps the entire linear ramp feasible even after rounding in the normalized calculation.

The supported duration range is `1e-80` through `1000` inclusive. For actuator coordinates, the span from the largest leading digit to the finest supplied nonzero decimal place is limited to 120 digits. Nonzero magnitudes must have base-ten exponents between −200 and 200. Reexpress units or remove gratuitous trailing zeros if needed. The number of input intervals is limited only by memory and runtime. The mathematical proof includes compact sets with infinitely many components; this program handles finite representations only.

The duration stopping threshold is `1e-26` relative. Extra decimal precision depends on geometric scale, time and possible exponential lag. Checks for lost positive branch lengths and unresolved energetic gains retry at higher precision and otherwise raise an exception. Output decimal strings preserve working digits to avoid discarding tiny differences on input/output. These are numerical estimates; the extra printed digits are not certified error bounds. For durations or units outside the stated range the program returns an error. Extremely close phase transitions may have timing sensitivity without materially changing the work.

## Cross-checks

The verification script uses independent formulas. With the four points `0,.14,.68,1`, it directly minimizes the exact three-jump energy over the middle switching time and compares at three durations; it also enumerates every four-step protocol at one duration, including backtracking. For `0,.5,1` the excess above the slow floor is `exp(−T)/4`, which is still resolved at `T=1000`. For the connected interval it checks `1/(T+2)` and the separate saving `T/[2(T+2)]`, including at `T=1e-80`.

For a prescribed `r` small enough that there is an accessible interval of width `r` at both ends, `check.py` calculates the duration and work independently using gap lengths alone. If normalized gap widths are `g` and the accessible length is `A`, the two formulas used are `T = A/r − 2 + 2 sum(asinh(g/(2r)))` and `W/k = A r + (1/2) sum(g sqrt(g^2+4r^2))` in unit-length coordinates. A single centered gap, two different arrangements of two gaps, an affine position rescaling, overlapping components, and the two-endpoint degeneration are tested. `results.txt` gives the observed values. These are analytical cross-checks implemented by the solver's author; the external reviewing platform has not run them.
