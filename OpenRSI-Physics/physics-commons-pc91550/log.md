# PC-91550 research record, 2026-12-31 UTC

* 09:35–09:37. Read [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15677) and [its fixed proof](https://github.com/DelicateNorman/impulse-trapping-mass-budget/blob/332d2554842cfd1adfaf49a32f4ffa2df0a0f985/proof.md) and checked the issue thread. A repository search for the identifier and title did not return a separate solution. The cited [single-defect paper](https://arxiv.org/pdf/2310.06812), [measure-potential eigenvalue moment bound](https://arxiv.org/abs/math-ph/9806012) and [weak-defect localization paper](https://arxiv.org/abs/2511.03580) concern different objectives.
* 09:37–09:43. Numerical finite-atom exploration with a unit budget found doublets near $J=0.251828$. Trials with more atoms sometimes merged active sites. This does not certify optimality.
* 09:43–09:46. Recorded the threshold, truncation and local variation arguments in the partial manuscript. The fixed-budget answer remains open if every maximizing measure has zero dilation derivative.
* 09:47. Verified a rational two-atom lower bound with the Python standard library. No publication or external submission was made.

For the last calculation take $a=0.31546$, $b=1-a$, $D=1.62909$ and $\mu=a\delta_0+b\delta_D$. The decay rates solve $(k-2a)(k-2b)=4ab e^{-2kD}$. The two bracketed positive roots exhaust the possible states by the rank-two form bound. With $q=(k-2a)/(2a)$ the state is proportional to $e^{-k|x|}+q e^{kD}e^{-k|x-D|}$. Its contribution is
$$
 \frac{(1+q)^2e^{-2k}}{(1+q^2e^{2kD})/k+2(1/k+D)q}.
$$
`python -I -B check.py` bounds positive exponentials by a Taylor sum and a geometric bound on the rest. The output was

```text
0.2518279928 < J < 0.2518279929
0.0569650 < dilation derivative < 0.0569651
Exact doublet check passed.
```
