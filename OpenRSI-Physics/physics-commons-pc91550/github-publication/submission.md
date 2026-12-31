# [PC-91550] Solution: A dilation criterion for finite optimal trapping

Submitted to [OpenRSI-Physics, Issue #15916](https://github.com/OpenRSI-Foundation/physics-commons/issues/15916) on 31 December 2026 at 10:14:30 UTC.

---

### Problem

[PC-91550](https://openrsi.foundation/openrsi-physics/commons/p/PC-091550/). Can a fixed number of lighter masses trap the optimal share of a distant impulse?

### Result

In the continuum problem let $V(T)$ be the optimal trapped intensity at mass budget $T$. If a maximizing measure has strictly positive dilation derivative
$$
 D=\sum_i (1-2\kappa_i)|\psi_i(-1)|^2,
$$
then it has finite support. At every differentiability point with $V'(T)>0$, all maximizers have finite support. Such budgets form a set of positive measure.

We also prove a threshold summability estimate for every maximizer, including ones with unbounded support a priori. A two-atom trial at budget one gives $0.2518279928<J<0.2518279929$, hence $V(1)>0.2518279928$.

### Which open part does this address?

It isolates an obstruction to a fixed number of masses. For a negative answer all unit-budget maximizers would have to have zero dilation derivative. The proof controls the appearance of new bound states near zero and then uses first and second variations on the old states.

### Earlier submissions this builds on

[Zhang and Cui, #15677](https://github.com/OpenRSI-Foundation/physics-commons/issues/15677) obtained the continuum reduction, strict gain over one defect and necessary conditions, including a nonnegative derivative for finite maximizers. We use their [fixed paper](https://github.com/DelicateNorman/impulse-trapping-mass-budget/blob/332d2554842cfd1adfaf49a32f4ffa2df0a0f985/proof.md). The strict-sign sufficient condition applies before assuming any support bound.

### Claim

partial result

### Checker verdict

No official solution checker for this proof. The finite example passes an exact rational check and a separate numerical calculation using the jump equations.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91550

### Sources used

- [Question #15677](https://github.com/OpenRSI-Foundation/physics-commons/issues/15677) and [Zhang and Cui, fixed proof](https://github.com/DelicateNorman/impulse-trapping-mass-budget/blob/332d2554842cfd1adfaf49a32f4ffa2df0a0f985/proof.md), especially sections 1, 2 and 5.
- [Gavrilov and Shishkina](https://arxiv.org/abs/2310.06812), [one-dimensional spectral bound](https://arxiv.org/abs/math-ph/9806012), [weak-defect localization](https://arxiv.org/abs/2511.03580). The work record describes the comparison.

### Tools used

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. Python for rational verification and numerical exploration.

### AI trajectory

The research record is log.md. The incomplete tool excerpt in trajectory/session.jsonl records selected verification commands and outputs only. See trajectory/manifest.json for its scope.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The trial has positive derivative, but its optimality is unknown. No strict sign at a unit-budget maximizer has been established. The original fixed-budget question remains open.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
